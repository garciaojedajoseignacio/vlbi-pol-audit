"""Lectura y validación de visibilidades: UVFITS (EHT 2017) y CSV tabulares.

Convenciones (verificadas en los headers de 2024-D02-01 / 2023-D01-01, informe H1'):
  * Eje STOKES: CRVAL=-1, CDELT=-1 -> orden RR, LL, RL, LR.
  * I = (RR+LL)/2 ; V = (RR-LL)/2   (eht-imaging / IAU).
  * sigma_I = sigma_V = 0.5*sqrt(s_RR^2 + s_LL^2); pesos w = 1/sigma^2 por producto.
  * BASELINE = 256*a1 + a2 (AIPS), índices 1-based de la tabla AN (NOSTA).

Registro canónico (una fila por visibilidad y sub-banda), columnas:
  file, source, doy, band ('hi'|'lo'), pipeline, stage, freq_GHz, jd, t_h, scan, st1, st2, bl, u, v, uvdist,
  el1, el2, I_re, I_im, V_re, V_im, sigma_I, sigma_V, snrI, r (=Re V/I), ri (=Im V/I), sr (=sigma_V/|I|).
Las magnitudes de flujo y razones se guardan en float32 (precisión relativa 6e-8 << errores térmicos ~1e-3);
el tiempo (jd) siempre en float64.
"""
from __future__ import annotations

import glob
import hashlib
import logging
import os
import re
from dataclasses import dataclass

import numpy as np
import pandas as pd

from . import fitsio

log = logging.getLogger("vlbi_pol_audit")

INTRA_SITE = frozenset({"AA-AP", "AP-AA", "SM-JC", "JC-SM"})   # ALMA-APEX, SMA-JCMT
SHORT_UV_LAMBDA = 2e9                                           # 'corta' si |uv| < 2 Gλ
SNRI_MIN_DEFAULT = 10.0
SCAN_GAP_S = 60.0
PAIR_GRID_S = 10.0

NAME_RE = re.compile(r"(?P<tag>[A-Z0-9]+)_(?P<source>[A-Z0-9+-]+)_(?P<year>\d{4})_(?P<doy>\d{3})_(?P<band>hi|lo)_"
                     r"(?P<pipeline>casa|hops|aips)_(?P<stage>.+)\.uvfits$", re.IGNORECASE)

CSV_REQUIRED = ("source", "band", "jd", "st1", "st2", "u", "v", "I_re", "I_im", "V_re", "V_im", "sigma_I")
CSV_OPTIONAL_DEFAULTS = {"pipeline": "unknown", "stage": "csv", "doy": -1, "el1": np.nan, "el2": np.nan,
                         "sigma_V": None, "freq_GHz": np.nan}


def sha256(path, chunk=1 << 20):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for b in iter(lambda: fh.read(chunk), b""):
            h.update(b)
    return h.hexdigest()


def parse_name(path):
    """Metadatos desde el nombre de archivo EHT (p.ej. ER6_SGRA_2017_096_hi_casa_netcal_..uvfits)."""
    m = NAME_RE.match(os.path.basename(path))
    if not m:
        raise ValueError(f"nombre UVFITS no reconocido: {os.path.basename(path)}")
    d = m.groupdict()
    return dict(file=os.path.basename(path), source=d["source"].upper(), doy=int(d["doy"]), band=d["band"].lower(),
                pipeline=d["pipeline"].lower(), stage=d["stage"])


@dataclass
class Inventory:
    files: list            # rutas únicas (deduplicadas por nombre + SHA-256)
    duplicates: list       # (ruta descartada, ruta conservada)
    hashes: dict           # ruta -> sha256


def discover_uvfits(roots, sources=None, exclude_stage_regex=None):
    """Busca *.uvfits recursivamente en `roots`, filtra por fuente y deduplica copias idénticas
    (los productos EHT aparecen repetidos en varias carpetas; una copia doble duplicaría pesos)."""
    seen_name, hashes, files, dups = {}, {}, [], []
    for root in roots:
        for p in sorted(glob.glob(os.path.join(os.path.expanduser(root), "**", "*.uvfits"), recursive=True)):
            try:
                meta = parse_name(p)
            except ValueError:
                log.warning("UVFITS descartado (nombre no reconocido): %s", p)
                continue
            if sources and meta["source"] not in sources:
                log.warning("UVFITS descartado (fuente %s fuera de %s): %s", meta["source"], sorted(sources), p)
                continue
            if exclude_stage_regex and re.search(exclude_stage_regex, meta["stage"]):
                log.warning("UVFITS descartado (etapa '%s' excluida por '%s'): %s", meta["stage"], exclude_stage_regex, p)
                continue
            h = sha256(p)
            if meta["file"] in seen_name:
                kept = seen_name[meta["file"]]
                if hashes[kept] != h:
                    raise ValueError(f"mismo nombre, contenido distinto: {p} vs {kept}")
                log.warning("UVFITS descartado (duplicado SHA-256 de %s): %s", kept, p)
                dups.append((p, kept))
                continue
            seen_name[meta["file"]] = p
            hashes[p] = h
            files.append(p)
    return Inventory(files, dups, hashes)


# ---------------------------------------------------------------- geometría
def ecef_to_geodetic(xyz):
    """WGS84 ECEF -> (lat, lon) [rad] (iteración de Bowring)."""
    a, f = 6378137.0, 1 / 298.257223563
    e2 = f * (2 - f)
    x, y, z = map(float, xyz)
    p = np.hypot(x, y)
    if p < 1.0:
        return np.nan, np.nan
    lon = np.arctan2(y, x)
    lat = np.arctan2(z, p * (1 - e2))
    for _ in range(6):
        n = a / np.sqrt(1 - e2 * np.sin(lat) ** 2)
        lat = np.arctan2(z + e2 * n * np.sin(lat), p)
    return lat, lon


def gmst_rad(jd):
    """GMST (IAU 1982; ~0.1 s, suficiente para elevaciones)."""
    T = (jd - 2451545.0) / 36525.0
    g = 280.46061837 + 360.98564736629 * (jd - 2451545.0) + 0.000387933 * T ** 2 - T ** 3 / 38710000.0
    return np.deg2rad(g % 360.0)


def elevation_deg(lat, lon, ra, dec, jd):
    ha = gmst_rad(jd) + lon - ra
    s = np.sin(lat) * np.sin(dec) + np.cos(lat) * np.cos(dec) * np.cos(ha)
    return np.rad2deg(np.arcsin(np.clip(s, -1, 1)))


def parallactic_angle_deg(lat, lon, ra, dec, jd):
    """Ángulo paraláctico psi [grados] para antena alt-az en (lat, lon) [rad] observando (ra, dec) [rad]."""
    ha = gmst_rad(jd) + lon - ra
    return np.rad2deg(np.arctan2(
        np.cos(lat) * np.sin(ha),
        np.sin(lat) * np.cos(dec) - np.cos(lat) * np.sin(dec) * np.cos(ha),
    ))


def define_scans(t_h, gap_s=SCAN_GAP_S):
    """Id de scan: un salto temporal > gap_s inicia un scan nuevo."""
    t = np.asarray(t_h, float)
    o = np.argsort(t, kind="stable")
    new = np.r_[True, np.diff(t[o]) * 3600 > gap_s]
    sid = np.empty(len(t), dtype=np.int32)
    sid[o] = np.cumsum(new) - 1
    return sid


def baseline_class(bl, uvdist, short_uv=SHORT_UV_LAMBDA):
    """'intra' (intra-sitio: fuente no resuelta -> Re(V/I) = v_net), 'corta' (<2 Gλ) o 'larga'."""
    bl = np.asarray(bl)
    return np.where(np.isin(bl, list(INTRA_SITE)), "intra", np.where(np.asarray(uvdist) < short_uv, "corta", "larga"))


# ---------------------------------------------------------------- UVFITS
def _find_axis(hd, name):
    """Devuelve el índice FITS k (2..NAXIS) cuyo CTYPEk coincide con name (o empieza por name-), o None."""
    target = name.upper()
    for k in range(2, hd["NAXIS"] + 1):
        ct = str(hd.get(f"CTYPE{k}", "")).strip().upper()
        if ct == target or ct.startswith(target + "-"):
            return k
    return None


def read_uvfits(path, backend="numpy", include_linear=False):
    """Lee un UVFITS EHT (1 IF, 1 canal, 4 productos) -> DataFrame canónico (sin cortes de S/N).
    backend='numpy' (lector propio, sin astropy) o 'astropy' (contraste).
    Si include_linear=True, añade m_lin = |P|/|I| (con Q=(RL+LR)/2, U=i(LR-RL)/2 -> |P|=sqrt((|RL|^2+|LR|^2)/2))
    y los ángulos paralácticos pa1, pa2 [grados] para el diagnóstico opcional de fuga Q,U -> V."""
    meta = parse_name(path)
    if backend == "astropy":
        from astropy.io import fits  # opcional
        with fits.open(path, memmap=False) as h:
            hd = dict(h[0].header)
            pn = list(h[0].data.parnames)
            params = {}
            for i, name in enumerate(pn):
                params.setdefault(name, []).append(np.asarray(h[0].data.par(i), dtype=np.float64))
            data = np.asarray(h[0].data.data, dtype=np.float32)
            an = h["AIPS AN"].data
            ant = dict(NOSTA=np.asarray(an["NOSTA"]), ANNAME=np.char.strip(np.asarray(an["ANNAME"]).astype(str)),
                       STABXYZ=np.asarray(an["STABXYZ"], dtype=np.float64))
    else:
        hd, params, data, ext = fitsio.read_random_groups(path)
        if "AIPS AN" not in ext:
            raise ValueError(f"{path}: falta tabla AIPS AN")
        ant = fitsio.parse_bintable(*ext["AIPS AN"])
    # validación de ejes por CTYPEk
    stokes_ax = _find_axis(hd, "STOKES")
    if stokes_ax is None or hd.get(f"CRVAL{stokes_ax}") != -1 or hd.get(f"CDELT{stokes_ax}") != -1:
        raise ValueError(f"{path}: eje STOKES distinto de RR,LL,RL,LR")
    freq_ax = _find_axis(hd, "FREQ")
    ra_ax = _find_axis(hd, "RA")
    dec_ax = _find_axis(hd, "DEC")
    if_ax = _find_axis(hd, "IF")
    for ax_name, ax in (("FREQ", freq_ax), ("RA", ra_ax), ("DEC", dec_ax)):
        if ax is None or f"CRVAL{ax}" not in hd:
            raise ValueError(f"{path}: falta eje {ax_name} (CTYPEk/CRVALk) en el header UVFITS")
    n_chan = int(hd.get(f"NAXIS{freq_ax}", 1))
    n_if = int(hd.get(f"NAXIS{if_ax}", 1)) if if_ax is not None else 1
    if n_chan > 1 or n_if > 1:
        msg = (f"{path}: archivo con {n_if} IF x {n_chan} canales (se requiere 1 IF x 1 canal promediado por "
               f"sub-banda para no mezclar calibración de banda/D-terms entre canales)")
        log.warning(msg)
        raise ValueError(msg)
    n = data.shape[0]
    d = data.reshape(n, -1, 3)
    if d.shape[1] != 4:
        msg = f"{path}: se esperaba 1 IF x 1 canal x 4 Stokes, hay {d.shape[1]} productos"
        log.warning(msg)
        raise ValueError(msg)
    freq = float(hd[f"CRVAL{freq_ax}"])
    ra, dec = np.deg2rad(float(hd[f"CRVAL{ra_ax}"])), np.deg2rad(float(hd[f"CRVAL{dec_ax}"]))
    jd = np.sum(params["DATE"], axis=0)              # DATE aparece dos veces (JD entero + fracción)
    bl = params["BASELINE"][0].astype(np.int64)
    uu = params["UU---SIN"][0] * freq if "UU---SIN" in params else params["UU"][0] * freq
    vv = params["VV---SIN"][0] * freq if "VV---SIN" in params else params["VV"][0] * freq
    w = d[..., 2].astype(np.float64)
    with np.errstate(divide="ignore", invalid="ignore"):
        sig = np.where(w > 0, 1 / np.sqrt(np.abs(w)), np.nan)
    RR = d[:, 0, 0] + 1j * d[:, 0, 1]
    LL = d[:, 1, 0] + 1j * d[:, 1, 1]
    I = (RR + LL) / 2
    V = (RR - LL) / 2
    sI = 0.5 * np.sqrt(sig[:, 0] ** 2 + sig[:, 1] ** 2)
    names = {int(k): str(s).strip() for k, s in zip(ant["NOSTA"], ant["ANNAME"])}
    xyz = {int(k): np.asarray(p, float) for k, p in zip(ant["NOSTA"], ant["STABXYZ"])}
    a1, a2 = bl // 256, bl % 256
    st1 = np.array([names.get(int(a), "?") for a in a1])
    st2 = np.array([names.get(int(a), "?") for a in a2])
    geo = {k: ecef_to_geodetic(p) for k, p in xyz.items()}
    lat1 = np.array([geo.get(int(a), (np.nan, np.nan))[0] for a in a1]); lon1 = np.array([geo.get(int(a), (np.nan, np.nan))[1] for a in a1])
    lat2 = np.array([geo.get(int(a), (np.nan, np.nan))[0] for a in a2]); lon2 = np.array([geo.get(int(a), (np.nan, np.nan))[1] for a in a2])
    jd0 = np.floor(jd.min() - 0.5) + 0.5
    df = pd.DataFrame(dict(
        jd=jd, t_h=(jd - jd0) * 24.0, st1=st1, st2=st2,
        u=uu.astype(np.float32), v=vv.astype(np.float32),
        el1=elevation_deg(lat1, lon1, ra, dec, jd).astype(np.float32),
        el2=elevation_deg(lat2, lon2, ra, dec, jd).astype(np.float32),
        I_re=I.real.astype(np.float32), I_im=I.imag.astype(np.float32),
        V_re=V.real.astype(np.float32), V_im=V.imag.astype(np.float32),
        sigma_I=sI.astype(np.float32)))
    df["sigma_V"] = df["sigma_I"]
    if include_linear:
        RL = d[:, 2, 0] + 1j * d[:, 2, 1]
        LR = d[:, 3, 0] + 1j * d[:, 3, 1]
        P_abs = np.sqrt(0.5 * (np.abs(RL) ** 2 + np.abs(LR) ** 2))
        absI = np.abs(I)
        ok_lin = np.isfinite(sig[:, 2]) & np.isfinite(sig[:, 3]) & (sig[:, 2] > 0) & (sig[:, 3] > 0) & (absI > 0)
        with np.errstate(divide="ignore", invalid="ignore"):
            m_lin = np.where(ok_lin, P_abs / absI, np.nan)
        df["m_lin"] = m_lin.astype(np.float32)
        df["pa1"] = parallactic_angle_deg(lat1, lon1, ra, dec, jd).astype(np.float32)
        df["pa2"] = parallactic_angle_deg(lat2, lon2, ra, dec, jd).astype(np.float32)
    for k, val in meta.items():
        df[k] = val
    df["freq_GHz"] = np.float32(freq / 1e9)
    good = np.isfinite(sig[:, 0]) & np.isfinite(sig[:, 1]) & (sig[:, 0] > 0) & (sig[:, 1] > 0)
    df = df[good].reset_index(drop=True)
    return finalize(df)


def finalize(df, snr_min=None):
    """Completa columnas derivadas (bl, uvdist, scan, snrI, r, ri, sr, clase) y valida el registro.
    El corte de calidad se aplica SOLO sobre S/N de I (nunca sobre V: evita sesgo de selección en V)."""
    df = df.copy()
    df["bl"] = df["st1"].astype(str) + "-" + df["st2"].astype(str)
    df["uvdist"] = np.hypot(df["u"].astype(np.float64), df["v"].astype(np.float64)).astype(np.float32)
    if "t_h" not in df:
        jd0 = np.floor(df["jd"].min() - 0.5) + 0.5
        df["t_h"] = (df["jd"] - jd0) * 24.0
    if "scan" not in df:
        df["scan"] = 0
        for _, idx in df.groupby("file" if "file" in df else "source").groups.items():
            df.loc[idx, "scan"] = define_scans(df.loc[idx, "t_h"].to_numpy())
    I = df["I_re"].to_numpy(np.float64) + 1j * df["I_im"].to_numpy(np.float64)
    V = df["V_re"].to_numpy(np.float64) + 1j * df["V_im"].to_numpy(np.float64)
    absI = np.abs(I)
    with np.errstate(divide="ignore", invalid="ignore"):
        ratio = V / I                              # Re(V/I) = Re(V I*)/|I|^2, CON SIGNO
        df["snrI"] = (absI / df["sigma_I"].to_numpy(np.float64)).astype(np.float32)
        df["sr"] = (df["sigma_V"].to_numpy(np.float64) / absI).astype(np.float32)
    df["r"] = ratio.real.astype(np.float32)
    df["ri"] = ratio.imag.astype(np.float32)
    df["clase"] = baseline_class(df["bl"].to_numpy(), df["uvdist"].to_numpy())
    validate(df)
    if snr_min is not None:
        df = df[df["snrI"] > snr_min].reset_index(drop=True)
    return df


def validate(df):
    """Comprobaciones de integridad. Lanza ValueError con el problema concreto."""
    need = ("jd", "band", "st1", "st2", "u", "v", "I_re", "I_im", "V_re", "V_im", "sigma_I", "sigma_V")
    miss = [c for c in need if c not in df]
    if miss:
        raise ValueError(f"faltan columnas: {miss}")
    if not np.all(np.isfinite(df["jd"])):
        raise ValueError("jd no finito")
    bad = set(df["band"].unique()) - {"hi", "lo"}
    if bad:
        raise ValueError(f"sub-banda desconocida: {bad} (se espera 'hi'/'lo')")
    if (df["sigma_I"] <= 0).any() or (df["sigma_V"] <= 0).any():
        raise ValueError("incertidumbres no positivas")
    for c in ("el1", "el2"):
        if c in df and np.nanmax(np.abs(df[c].to_numpy(np.float64)), initial=0) > 90.0001:
            raise ValueError(f"{c} fuera de [-90, 90]")
    return True


def read_csv_visibilities(path, snr_min=None):
    """CSV tabular por visibilidad. Columnas obligatorias: {CSV_REQUIRED}. Opcionales: pipeline, stage, doy,
    el1, el2, sigma_V (por defecto = sigma_I), freq_GHz, scan, file. V debe venir CON SIGNO (V=(RR-LL)/2)."""
    df = pd.read_csv(path)
    miss = [c for c in CSV_REQUIRED if c not in df]
    if miss:
        raise ValueError(f"{path}: faltan columnas obligatorias {miss}")
    if "absV" in df or "abs_v" in df:
        raise ValueError("el CSV trae |V|: este paquete requiere V con signo (ver README)")
    for c, d in CSV_OPTIONAL_DEFAULTS.items():
        if c not in df:
            df[c] = df["sigma_I"] if c == "sigma_V" else d
    if "file" not in df:
        df["file"] = os.path.basename(path) + ":" + df["source"].astype(str) + ":" + df["band"].astype(str)
    df["band"] = df["band"].str.lower()
    return finalize(df, snr_min)


def pair_subbands_legacy(R, grid_s=PAIR_GRID_S, comps=("r", "ri")):
    """Emparejamiento EXACTO del informe H1' (join por round(jd*86400/grid_s)), conservado solo para
    reproducir aquel resultado bit a bit. Tiene el defecto de colisiones descrito en pair_subbands."""
    R = R.copy()
    R["tk"] = np.round(R["jd"].to_numpy() * 86400.0 / grid_s).astype(np.int64)
    key = ["source", "doy", "pipeline", "stage", "bl", "tk"]
    hi = R[R.band == "hi"].set_index(key)
    lo = R[R.band == "lo"].set_index(key)[list(comps) + ["sr", "scan"]].add_suffix("_lo")
    return hi.join(lo, how="inner").reset_index().drop(columns="tk")


def pair_subbands(R, grid_s=PAIR_GRID_S, comps=("r", "ri")):
    """Empareja registros hi/lo de la misma (fuente, día, pipeline, stage, baseline) por tiempo más cercano,
    con tolerancia grid_s/2 y emparejamiento UNO A UNO (cada registro lo se usa como máximo una vez).
    El ruido térmico de las dos sub-bandas (bandas de 2 GHz disjuntas, 227/229 GHz) es independiente:
    base del estimador cruzado.

    Nota (corrección respecto del informe H1'): allí se emparejaba por round(jd*86400/10). Los productos EHT
    2017 tienen marcas de tiempo en x5.000 s (±1 ms), justo en el borde de redondeo, así que registros vecinos
    colisionaban en el mismo 'tick' y el join producía productos cruzados (pares a 10 s de distancia contados
    varias veces) y perdía pares legítimos. El emparejamiento por vecino más cercano evita ambos efectos."""
    R = R.copy()
    R["_ts"] = R["jd"].to_numpy(np.float64) * 86400.0
    key = ["source", "doy", "pipeline", "stage", "bl"]
    out = []
    lo_cols = list(comps) + ["sr", "scan"]
    for k, g in R.groupby(key, observed=True, sort=False):
        hi = g[g.band == "hi"].sort_values("_ts")
        lo = g[g.band == "lo"].sort_values("_ts")
        if hi.empty or lo.empty:
            continue
        lo2 = lo[["_ts"] + lo_cols].rename(columns={c: c + "_lo" for c in lo_cols}).rename(columns={"_ts": "_ts_lo"})
        lo2["_ilo"] = np.arange(len(lo2))
        m = pd.merge_asof(hi, lo2, left_on="_ts", right_on="_ts_lo", direction="nearest", tolerance=grid_s / 2)
        m = m[m["_ilo"].notna()]
        m["_dt"] = (m["_ts"] - m["_ts_lo"]).abs()
        m = m.sort_values("_dt").drop_duplicates("_ilo", keep="first").sort_values("_ts")
        out.append(m)
    if not out:
        return pd.DataFrame()
    M = pd.concat(out, ignore_index=True)
    M["scan_lo"] = M["scan_lo"].astype(int)
    return M.drop(columns=["_ts", "_ts_lo", "_ilo", "_dt"])
