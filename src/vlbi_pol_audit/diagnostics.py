"""Auditoría de calidad de V con signo: elevación, pérdida de estaciones, caídas de S/N de I,
separación intra-sitio (corta) vs larga y diagnóstico opcional de fuga polarimétrica Q, U -> V.

Motivación física: una V espuria aparece típicamente (i) a baja elevación (opacidad, errores de apuntado y
de ángulo paraláctico mal corregido -> fuga I->V vía ganancias R/L y D-terms), (ii) cuando una estación entra o
sale (cambia la mezcla de ganancias R/L en el promedio), (iii) cuando cae |I|/sigma_I (decorrelación de fase;
Re(V/I) deja de ser lineal y aparecen colas), y (iv) por fuga de polarización lineal (Q, U -> V) a través de
D-terms residuales modulados por el ángulo paraláctico psi (Hamaker, Bregman & Sault 1996, A&AS 117:137,
DOI: 10.1051/aas:1996146; Sault, Hamaker & Bregman 1996, A&AS 117:149, DOI: 10.1051/aas:1996100;
EHT Collaboration M87 Paper IX 2023, ApJL 957:L20, DOI: 10.3847/2041-8213/acff70). En baselines intra-sitio
(ALMA–APEX, SMA–JCMT) la fuente no está resuelta y Re(V/I) = v_net; en baselines largas Re(V/I) mezcla
estructura V resuelta y offsets por estación.
"""
from __future__ import annotations

from collections.abc import Sequence

import numpy as np
import pandas as pd
from scipy.stats import f as f_dist
from scipy.stats import spearmanr

from .estimators import bh_fdr, wmean

DATASET_KEY = ["source", "doy", "band", "pipeline", "stage"]


def scan_means(R: pd.DataFrame, comps: Sequence[str] = ("r", "ri")) -> pd.DataFrame:
    """Media ponderada por (archivo, clase, scan) con elevación mínima, nº de estaciones y S/N_I mediano."""
    nst = R.groupby(["file", "scan"]).apply(lambda g: len(set(g.st1) | set(g.st2)), include_groups=False).rename("n_est")
    rows = []
    for (f, c, s), g in R.groupby(["file", "clase", "scan"]):
        m, e, chi2, n = wmean(g.r, g.sr)
        if n < 3:
            continue
        mi, ei, _, _ = wmean(g.ri, g.sr)
        rows.append(dict(file=f, **{k: g[k].iloc[0] for k in DATASET_KEY}, clase=c, scan=int(s), t_h=float(g.t_h.mean()),
                         n=n, n_est=int(nst.loc[(f, s)]), el_min=float(np.minimum(g.el1, g.el2).mean()),
                         snrI_med=float(g.snrI.median()), v_re=m, e_re=e, v_im=mi, e_im=ei, chi2red_in_scan=chi2 / max(n - 1, 1)))
    return pd.DataFrame(rows)


def elevation_correlation(S: pd.DataFrame, clase: str = "intra") -> pd.DataFrame:
    """Spearman de la V con signo por scan vs elevación mínima (por archivo), con BH-FDR."""
    rows = []
    for f, g in S[S.clase == clase].groupby("file"):
        if len(g) < 5 or g.el_min.nunique() < 3:
            continue
        rho, p = spearmanr(g.el_min, g.v_re)
        rows.append(dict(file=f, **{k: g[k].iloc[0] for k in DATASET_KEY}, n_scans=len(g), rho=rho, p=p))
    T = pd.DataFrame(rows)
    if len(T):
        T["q_BH"] = bh_fdr(T.p.to_numpy())
    return T


def station_dropouts(R: pd.DataFrame, S: pd.DataFrame | None = None, clase: str = "intra") -> tuple[pd.DataFrame, pd.DataFrame]:
    """Por archivo y scan: estaciones presentes, faltantes respecto del conjunto del track, y prueba de si
    la V con signo por scan depende del nº de estaciones activas (Spearman)."""
    rows = []
    for f, g in R.groupby("file"):
        all_st = sorted(set(g.st1) | set(g.st2))
        for s, h in g.groupby("scan"):
            present = set(h.st1) | set(h.st2)
            rows.append(dict(file=f, scan=int(s), t_h=float(h.t_h.mean()), n_est=len(present), n_track=len(all_st),
                             faltan=" ".join(x for x in all_st if x not in present)))
    D = pd.DataFrame(rows)
    T = []
    if S is not None:
        for f, g in S[S.clase == clase].groupby("file"):
            if g.n_est.nunique() < 2 or len(g) < 5:
                continue
            rho, p = spearmanr(g.n_est, g.v_re)
            T.append(dict(file=f, n_scans=len(g), rho=rho, p=p))
    T = pd.DataFrame(T)
    if len(T):
        T["q_BH"] = bh_fdr(T.p.to_numpy())
    return D, T


def artefact_flags(
    R: pd.DataFrame,
    el_min_deg: float = 15.0,
    snr_drop_frac: float = 0.5,
    scan_window: int = 7,
) -> pd.DataFrame:
    """Marca registros sospechosos:
      flag_low_el  : min(el1, el2) < el_min_deg.
      flag_snr_drop: caída de S/N_I en dos niveles, por (archivo, baseline):
        * scan: mediana de S/N_I del scan < snr_drop_frac x mediana móvil de las medianas de los `scan_window`
          scans vecinos (sigue la variación lenta con elevación/|uv|; robusta a caídas de hasta ~scan_window/2 scans);
        * registro: S/N_I < snr_drop_frac x mediana de su propio scan (caídas breves, p.ej. pérdida de fase).
    Devuelve copia de R con ambas columnas booleanas."""
    R = R.copy()
    R["flag_low_el"] = (np.minimum(R.el1, R.el2) < el_min_deg).to_numpy()
    key = ["file", "bl", "scan"]
    sm = R.groupby(key, observed=True)["snrI"].median().rename("snr_scan").reset_index().sort_values(["file", "bl", "scan"])
    sm["snr_ref"] = sm.groupby(["file", "bl"], observed=True)["snr_scan"].transform(
        lambda x: x.rolling(scan_window, center=True, min_periods=1).median())
    sm["scan_drop"] = sm.snr_scan < snr_drop_frac * sm.snr_ref
    J = R[key].merge(sm, on=key, how="left")
    rec_drop = R.snrI.to_numpy() < snr_drop_frac * J.snr_scan.to_numpy()
    R["flag_snr_drop"] = J.scan_drop.to_numpy() | rec_drop
    return R


def artefact_association(R: pd.DataFrame, flag: str, clase: str | None = None) -> pd.DataFrame:
    """¿Desplaza el artefacto la V con signo? Diferencia de medias ponderadas (marcados - no marcados) por
    archivo, en unidades de su error, inflado por sqrt(chi2_red) (conservador ante dispersión extra)."""
    rows = []
    X = R if clase is None else R[R.clase == clase]
    for f, g in X.groupby("file"):
        a, b = g[g[flag]], g[~g[flag]]
        if len(a) < 5 or len(b) < 5:
            continue
        ma, ea, ca, na = wmean(a.r, a.sr); mb, eb, cb, nb = wmean(b.r, b.sr)
        ea *= np.sqrt(max(ca / max(na - 1, 1), 1)); eb *= np.sqrt(max(cb / max(nb - 1, 1), 1))
        d, e = ma - mb, np.hypot(ea, eb)
        rows.append(dict(file=f, flag=flag, n_flag=na, n_ok=nb, dv=d, e_dv=e, z=d / e))
    T = pd.DataFrame(rows)
    if len(T):
        from scipy.stats import norm
        T["p"] = 2 * norm.sf(np.abs(T.z))
        T["q_BH"] = bh_fdr(T.p.to_numpy())
    return T


def baseline_class_summary(R: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    """V con signo por archivo y clase (intra / corta / larga) y la diferencia intra - larga.
    Una diferencia significativa indica estructura V resuelta u offsets de estación: no se debe promediar
    clases para estimar v_net."""
    rows = []
    for (f, c), g in R.groupby(["file", "clase"]):
        m, e, chi2, n = wmean(g.r, g.sr); mi, _, chi2i, _ = wmean(g.ri, g.sr)
        rows.append(dict(file=f, **{k: g[k].iloc[0] for k in DATASET_KEY}, clase=c, n=n, v_re=m, e_re=e,
                         chi2red_re=chi2 / max(n - 1, 1), v_im=mi, chi2red_im=chi2i / max(n - 1, 1)))
    A = pd.DataFrame(rows)
    piv = A.pivot_table(index="file", columns="clase", values=["v_re", "e_re", "chi2red_re"])
    out = []
    for f in piv.index:
        try:
            d = piv.loc[f, ("v_re", "intra")] - piv.loc[f, ("v_re", "larga")]
            e = np.hypot(piv.loc[f, ("e_re", "intra")] * np.sqrt(max(piv.loc[f, ("chi2red_re", "intra")], 1)),
                         piv.loc[f, ("e_re", "larga")] * np.sqrt(max(piv.loc[f, ("chi2red_re", "larga")], 1)))
            out.append(dict(file=f, dv_intra_menos_larga=d, e=e, z=d / e))
        except KeyError:
            continue
    return A, pd.DataFrame(out)


def _harmonic_2pa_test(pa_rad: np.ndarray, r: np.ndarray, sr: np.ndarray | None = None) -> tuple[float, float]:
    """Ajusta r = c0 + c1 cos(2*psi) + c2 sin(2*psi) (WLS 1/sr^2 si sr válido, si no OLS) y devuelve
    (amplitud = hypot(c1, c2), p-valor del test F frente al modelo constante). Modulación esperada para
    fuga Q,U -> V de primer orden en D-terms (Hamaker et al. 1996, DOI: 10.1051/aas:1996146)."""
    n = len(r)
    if n < 6:
        return np.nan, np.nan
    X = np.column_stack([np.ones(n), np.cos(2.0 * pa_rad), np.sin(2.0 * pa_rad)])
    if sr is not None and np.all(np.isfinite(sr)) and np.all(sr > 0):
        w = 1.0 / (sr ** 2)
    else:
        w = np.ones(n)
    sw = np.sqrt(w)
    Xw = X * sw[:, None]
    yw = r * sw
    if np.linalg.matrix_rank(Xw) < 3:
        return np.nan, np.nan
    beta, *_ = np.linalg.lstsq(Xw, yw, rcond=None)
    resid = r - X @ beta
    rss1 = float(np.sum(w * resid ** 2))
    mu0 = float(np.sum(w * r) / np.sum(w))
    rss0 = float(np.sum(w * (r - mu0) ** 2))
    if rss1 <= 0 or rss0 <= rss1:
        return float(np.hypot(beta[1], beta[2])), (0.0 if rss0 > rss1 else 1.0)
    f_stat = ((rss0 - rss1) / 2.0) / (rss1 / (n - 3))
    return float(np.hypot(beta[1], beta[2])), float(f_dist.sf(f_stat, 2, n - 3))


def leakage_correlation(R: pd.DataFrame, clase: str | None = "intra") -> pd.DataFrame:
    """Diagnóstico opcional de fuga polarimétrica Q, U -> V (D-terms en alimentadores circulares).

    Base física: en la base circular (RR, LL, RL, LR; Hamaker & Bregman 1996, A&AS 117:161,
    DOI: 10.1051/aas:1996147), Q = (RL+LR)/2, U = i(LR-RL)/2 y |P| = sqrt(|Q|^2+|U|^2) = sqrt((|RL|^2+|LR|^2)/2).
    Los D-terms residuales acoplan Q,U en V a primer orden con modulación exp(±2i*psi) del ángulo paraláctico
    psi (Hamaker, Bregman & Sault 1996, A&AS 117:137, DOI: 10.1051/aas:1996146; Sault, Hamaker & Bregman 1996,
    A&AS 117:149, DOI: 10.1051/aas:1996100; EHT Collaboration M87 Paper VII 2021, ApJL 910:L12,
    DOI: 10.3847/2041-8213/abe71d; M87 Paper IX 2023, ApJL 957:L20, DOI: 10.3847/2041-8213/acff70).

    Requiere las columnas 'm_lin' (= |P|/|I|) y opcionalmente 'pa1', 'pa2' (ángulos paralácticos en grados,
    cargados con read_uvfits(..., include_linear=True)). Por archivo calcula:
      * Spearman de Re(V/I) vs m_lin = |P|/|I| (rho_mlin, p_mlin, q_BH_mlin),
      * Spearman de Re(V/I) vs ángulo paraláctico medio de la baseline (rho_pa, p_pa, q_BH_pa),
      * ajuste armónico en 2*psi (amp_2pa, p_2pa, q_BH_2pa).
    """
    cols = ["file", *DATASET_KEY, "n", "m_lin_med", "rho_mlin", "p_mlin", "q_BH_mlin",
            "rho_pa", "p_pa", "q_BH_pa", "amp_2pa", "p_2pa", "q_BH_2pa"]
    if R is None or len(R) == 0 or "m_lin" not in R.columns:
        return pd.DataFrame(columns=cols)
    X = R if clase is None else R[R.clase == clase]
    rows = []
    for f, g in X.groupby("file"):
        ok_m = np.isfinite(g["r"].to_numpy(float)) & np.isfinite(g["m_lin"].to_numpy(float))
        gm = g.loc[ok_m]
        if len(gm) < 6:
            continue
        r_m = gm["r"].to_numpy(float)
        ml = gm["m_lin"].to_numpy(float)
        if np.unique(ml).size >= 3 and np.unique(r_m).size >= 3:
            rho_m, p_m = spearmanr(ml, r_m)
            rho_m, p_m = float(rho_m), float(p_m)
        else:
            rho_m, p_m = np.nan, np.nan
        rho_pa = p_pa = amp_2pa = p_2pa = np.nan
        if "pa1" in gm.columns and "pa2" in gm.columns:
            pa1 = np.deg2rad(gm["pa1"].to_numpy(float))
            pa2 = np.deg2rad(gm["pa2"].to_numpy(float))
            ok_p = np.isfinite(pa1) & np.isfinite(pa2)
            if ok_p.sum() >= 6:
                pa_rad = np.arctan2(np.sin(pa1[ok_p]) + np.sin(pa2[ok_p]), np.cos(pa1[ok_p]) + np.cos(pa2[ok_p]))
                pa_deg = np.rad2deg(pa_rad)
                r_p = r_m[ok_p]
                sr_p = gm["sr"].to_numpy(float)[ok_p] if "sr" in gm.columns else None
                if np.unique(pa_deg).size >= 3 and np.unique(r_p).size >= 3:
                    rp, pp = spearmanr(pa_deg, r_p)
                    rho_pa, p_pa = float(rp), float(pp)
                amp_2pa, p_2pa = _harmonic_2pa_test(pa_rad, r_p, sr_p)
        meta = {k: (g[k].iloc[0] if k in g.columns else None) for k in DATASET_KEY}
        rows.append(dict(file=f, **meta, n=int(len(gm)), m_lin_med=float(np.median(ml)),
                         rho_mlin=rho_m, p_mlin=p_m, rho_pa=rho_pa, p_pa=p_pa, amp_2pa=amp_2pa, p_2pa=p_2pa))
    T = pd.DataFrame(rows)
    if len(T) == 0:
        return pd.DataFrame(columns=cols)
    for pcol, qcol in (("p_mlin", "q_BH_mlin"), ("p_pa", "q_BH_pa"), ("p_2pa", "q_BH_2pa")):
        ok = T[pcol].notna()
        T[qcol] = np.nan
        if ok.any():
            T.loc[ok, qcol] = bh_fdr(T.loc[ok, pcol].to_numpy(float))
    return T[cols]
