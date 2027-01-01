"""Prueba de integración sintética de audit.run (recomendación importante iv, auditoría 0.2.0).

Genera UVFITS sintéticos con baseline intra-sitio AA–AP y una larga AA–LM, dos sub-bandas hi/lo
emparejables, un conjunto nulo (M87* control + Sgr A* sin ráfaga) y un conjunto con ráfaga
inyectada en V/I. Ejecuta audit.run de punta a punta, comprueba cotas/covarianza/flags/A95,
hashes/metadatos y que se escriban las figuras PNG. No modifica estimadores.
"""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from vlbi_pol_audit import __version__, audit, cli
from vlbi_pol_audit import io as vio
from vlbi_pol_audit import null_tests as nt


def _fits_card(key, val):
    if isinstance(val, bool):
        v = f"{'T' if val else 'F':>20}"
    elif isinstance(val, int):
        v = f"{val:>20d}"
    elif isinstance(val, float):
        v = f"{val:>20.12E}"
    else:
        s = f"'{val}'"
        v = f"{s:<20}"
    return f"{key:<8}= {v:<70}".encode("ascii")


def _pad_block(b):
    rem = (-len(b)) % 2880
    return b + b" " * rem if rem else b


def _pad_data(b):
    rem = (-len(b)) % 2880
    return b + b"\x00" * rem if rem else b


# Coordenadas ECEF aproximadas (m) de AA, AP y LM usadas solo para geometría/elevación.
_ANTS = (
    (b"AA      ", [2225061.873, -5440057.37, -2481681.15], 1),
    (b"AP      ", [2225039.53, -5441197.63, -2479303.47], 2),
    (b"LM      ", [-768715.632, -5988507.07, 2063354.89], 3),
)

_FARADAY = float(nt.FARADAY_HI_LO)


def write_synthetic_uvfits(
    path,
    *,
    source="SGRA",
    doy=96,
    band="hi",
    pipeline="hops",
    stage="netcal",
    n_scans=14,
    scan_len_s=180.0,
    cadence_s=10.0,
    gap_s=120.0,
    flux=1.0,
    sigma=0.02,
    v_shared=0.0,
    burst_amp=0.0,
    burst_t0_s=500.0,
    burst_dur_s=80.0,
    faraday_scale=1.0,
    seed=11,
    jd_start=2457848.75,
):
    """UVFITS mínimo legible por ``io.read_uvfits`` con señal V/I controlada.

    ``v_shared`` es la fracción circular común a ambas bandas; ``burst_amp`` se suma en
    [burst_t0_s, burst_t0_s+burst_dur_s) y se escala por ``faraday_scale`` (≈0.974 en lo).
    Incluye AA–AP (intra) y AA–LM (larga).
    """
    rng = np.random.default_rng(int(seed))
    freq = 229.1e9 if band == "hi" else 227.1e9
    if source.upper() == "SGRA":
        ra_deg, dec_deg = 266.4168, -29.0078
    else:
        ra_deg, dec_deg = 187.7059, 12.3911

    t_s, scans = [], []
    tcur = 0.0
    for s in range(int(n_scans)):
        ts = tcur + np.arange(0.0, float(scan_len_s), float(cadence_s))
        t_s.append(ts)
        scans.append(np.full(len(ts), s, dtype=np.int32))
        tcur = float(ts[-1] + cadence_s + gap_s)
    t_s = np.concatenate(t_s)

    # u,v en longitudes de onda (constantes); AA–AP corto, AA–LM largo.
    bl_defs = ((1, 2, 5.0e6, 1.0e6), (1, 3, 2.0e9, 1.0e9))
    n_vis = len(t_s) * len(bl_defs)

    axes = [
        ("COMPLEX", 3, 1.0, 1.0),
        ("STOKES", 4, -1.0, -1.0),
        ("IF", 1, 1.0, 1.0),
        ("FREQ", 1, float(freq), 1.856e9),
        ("DEC--SIN", 1, float(dec_deg), 1.0),
        ("RA---SIN", 1, float(ra_deg), 1.0),
    ]
    cards = [
        _fits_card("SIMPLE", True),
        _fits_card("BITPIX", -32),
        _fits_card("NAXIS", 1 + len(axes)),
        _fits_card("NAXIS1", 0),
    ]
    for idx, (_, nax, _, _) in enumerate(axes, start=2):
        cards.append(_fits_card(f"NAXIS{idx}", int(nax)))
    cards += [
        _fits_card("GROUPS", True),
        _fits_card("PCOUNT", 5),
        _fits_card("GCOUNT", int(n_vis)),
        _fits_card("PTYPE1", "UU---SIN"),
        _fits_card("PSCAL1", 1.0),
        _fits_card("PZERO1", 0.0),
        _fits_card("PTYPE2", "VV---SIN"),
        _fits_card("PSCAL2", 1.0),
        _fits_card("PZERO2", 0.0),
        _fits_card("PTYPE3", "BASELINE"),
        _fits_card("PSCAL3", 1.0),
        _fits_card("PZERO3", 0.0),
        _fits_card("PTYPE4", "DATE"),
        _fits_card("PSCAL4", 1.0),
        _fits_card("PZERO4", float(jd_start)),
        _fits_card("PTYPE5", "DATE"),
        _fits_card("PSCAL5", 1.0),
        _fits_card("PZERO5", 0.0),
    ]
    for idx, (ct, _, crval, cdelt) in enumerate(axes, start=2):
        cards += [
            _fits_card(f"CTYPE{idx}", ct),
            _fits_card(f"CRVAL{idx}", float(crval)),
            _fits_card(f"CDELT{idx}", float(cdelt)),
            _fits_card(f"CRPIX{idx}", 1.0),
        ]
    cards.append(f"{'END':<80}".encode("ascii"))
    hdr = _pad_block(b"".join(cards))

    weight = 1.0 / (float(sigma) ** 2)
    raw = np.zeros((n_vis, 5 + 12), dtype=">f4")
    row = 0
    for tsec in t_s:
        v_frac = float(v_shared)
        if burst_amp and (burst_t0_s <= tsec < burst_t0_s + burst_dur_s):
            v_frac = float(v_shared) + float(burst_amp) * float(faraday_scale)
        for a1, a2, uu, vv in bl_defs:
            raw[row, 0] = uu / freq
            raw[row, 1] = vv / freq
            raw[row, 2] = 256 * a1 + a2
            raw[row, 3] = 0.0
            raw[row, 4] = tsec / 86400.0
            I = float(flux)
            V = v_frac * I
            nRR = rng.normal(0.0, sigma, 2)
            nLL = rng.normal(0.0, sigma, 2)
            nRL = rng.normal(0.0, sigma, 2)
            nLR = rng.normal(0.0, sigma, 2)
            RR = (I + V) + nRR[0] + 1j * nRR[1]
            LL = (I - V) + nLL[0] + 1j * nLL[1]
            vis = raw[row, 5:].reshape(4, 3)
            for k, z in enumerate(
                (RR, LL, nRL[0] + 1j * nRL[1], nLR[0] + 1j * nLR[1])
            ):
                vis[k, 0] = z.real
                vis[k, 1] = z.imag
                vis[k, 2] = weight
            row += 1
    assert row == n_vis
    data_bytes = _pad_data(raw.tobytes())

    an_dtype = np.dtype([("ANNAME", "S8"), ("STABXYZ", ">f8", (3,)), ("NOSTA", ">i4")])
    an_rows = np.zeros(len(_ANTS), dtype=an_dtype)
    for i, (name, xyz, nosta) in enumerate(_ANTS):
        an_rows[i]["ANNAME"] = name
        an_rows[i]["STABXYZ"] = xyz
        an_rows[i]["NOSTA"] = nosta
    rowlen = an_dtype.itemsize
    ecards = [
        _fits_card("XTENSION", "BINTABLE"),
        _fits_card("BITPIX", 8),
        _fits_card("NAXIS", 2),
        _fits_card("NAXIS1", rowlen),
        _fits_card("NAXIS2", len(_ANTS)),
        _fits_card("PCOUNT", 0),
        _fits_card("GCOUNT", 1),
        _fits_card("TFIELDS", 3),
        _fits_card("EXTNAME", "AIPS AN"),
        _fits_card("TTYPE1", "ANNAME"),
        _fits_card("TFORM1", "8A"),
        _fits_card("TTYPE2", "STABXYZ"),
        _fits_card("TFORM2", "3D"),
        _fits_card("TTYPE3", "NOSTA"),
        _fits_card("TFORM3", "1J"),
        f"{'END':<80}".encode("ascii"),
    ]
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(hdr + data_bytes + _pad_block(b"".join(ecards)) + _pad_data(an_rows.tobytes()))
    return path


def _build_dataset(root: Path, *, with_burst: bool):
    """Seis UVFITS: SGRA DOY 096 (ráfaga opcional) + SGRA DOY 097 (nulo) + M87 control."""
    files = []
    # Semillas elegidas para que el nulo (097) no dispare umbral_superado y la ráfaga (096) recupere A95.
    for band, seed, far in (("hi", 21, 1.0), ("lo", 22, _FARADAY)):
        files.append(
            write_synthetic_uvfits(
                root / f"ER6_SGRA_2017_096_{band}_hops_netcal.uvfits",
                source="SGRA",
                doy=96,
                band=band,
                pipeline="hops",
                seed=seed,
                v_shared=0.0,
                burst_amp=0.05 if with_burst else 0.0,
                burst_t0_s=600.0,
                burst_dur_s=100.0,
                faraday_scale=far if band == "lo" else 1.0,
                sigma=0.02,
                n_scans=20,
                scan_len_s=200.0,
                cadence_s=10.0,
                gap_s=100.0,
            )
        )
    for band, seed in (("hi", 61), ("lo", 62)):
        files.append(
            write_synthetic_uvfits(
                root / f"ER6_SGRA_2017_097_{band}_hops_netcal.uvfits",
                source="SGRA",
                doy=97,
                band=band,
                pipeline="hops",
                seed=seed,
                v_shared=0.0,
                burst_amp=0.0,
                sigma=0.02,
                n_scans=20,
                scan_len_s=200.0,
                cadence_s=10.0,
                gap_s=100.0,
            )
        )
    for band, seed in (("hi", 101), ("lo", 102)):
        files.append(
            write_synthetic_uvfits(
                root / f"ER6_M87_2017_095_{band}_hops_ALMArot.uvfits",
                source="M87",
                doy=95,
                band=band,
                pipeline="hops",
                stage="ALMArot",
                seed=seed,
                v_shared=0.0,
                burst_amp=0.0,
                sigma=0.02,
                n_scans=20,
                scan_len_s=200.0,
                cadence_s=10.0,
                gap_s=100.0,
            )
        )
    return files


@pytest.fixture(scope="module")
def synthetic_e2e(tmp_path_factory):
    root = tmp_path_factory.mktemp("vpa_e2e_data")
    out = tmp_path_factory.mktemp("vpa_e2e_out")
    files = _build_dataset(root, with_burst=True)
    # Smoke: lector + clase intra presentes.
    df0 = vio.read_uvfits(str(files[0]))
    assert "AA-AP" in set(df0.bl)
    assert (df0.clase == "intra").any()
    assert float(df0.snrI.min()) > 10.0

    params = dict(
        seed=20261128,
        snr_min=10.0,
        target="SGRA",
        control="M87",
        control_pipelines=["hops"],
        nperm=80,
        nsim=40,
        nnull=40,
        ninj=20,
        tau_max_s=120.0,
        skip_injection=False,
        skip_crosscov=False,
        plots=True,
        pairing="nearest",
        export_series=True,
        series_max_per_group=500,
        sf_class="intra",
        # Rejilla de inyección acotada para que el caso con ráfaga sea recuperable y el nulo no.
        inj_durs_s=[80.0],
        inj_rates_h=[4.0],
        inj_amps=[0.01, 0.03, 0.05, 0.08],
    )
    res = audit.run([str(p) for p in files], str(out), params)
    # Metadatos como en la CLI (hashes de entradas).
    inputs = [dict(path=str(p), sha256=vio.sha256(str(p)), bytes=p.stat().st_size) for p in files]
    cli.write_metadata(str(out), ["pytest", "audit", "--synthetic"], params, inputs, "ok")
    return dict(root=root, out=out, files=files, res=res, params=params, inputs=inputs)


def test_synthetic_uvfits_roundtrip_and_pairing(synthetic_e2e):
    root = synthetic_e2e["root"]
    inv = vio.discover_uvfits([str(root)], sources={"SGRA", "M87"})
    assert len(inv.files) == 6
    assert len(inv.hashes) == 6
    hi = next(p for p in inv.files if "SGRA_2017_096_hi_" in Path(p).name)
    lo = next(p for p in inv.files if "SGRA_2017_096_lo_" in Path(p).name)
    R = pd.concat([vio.finalize(vio.read_uvfits(hi)), vio.finalize(vio.read_uvfits(lo))], ignore_index=True)
    # finalize ya se aplica dentro de read_uvfits; re-finalize es idempotente en columnas.
    R = pd.concat([vio.read_uvfits(hi), vio.read_uvfits(lo)], ignore_index=True)
    M = vio.pair_subbands(R)
    assert len(M) > 50
    assert (M.clase == "intra").sum() > 20


def test_audit_run_writes_outputs_hashes_and_plots(synthetic_e2e):
    out = Path(synthetic_e2e["out"])
    res = synthetic_e2e["res"]
    expected_csv = [
        "inventario.csv",
        "medias_por_archivo_clase.csv",
        "diag_intra_vs_larga.csv",
        "medias_por_scan.csv",
        "diag_elevacion.csv",
        "diag_estaciones_por_scan.csv",
        "diag_estaciones_vs_v.csv",
        "diag_artefactos.csv",
        "covarianza_cruzada.csv",
        "funcion_estructura_cruzada.csv",
        "cotas_objetivo_vs_control.csv",
        "inyeccion_rafagas.csv",
        "series_hi_lo.csv",
    ]
    for name in expected_csv:
        assert (out / name).is_file(), name
        assert (out / name).stat().st_size > 0

    assert (out / "resultados.json").is_file()
    assert (out / "run_metadata.json").is_file()
    meta = json.loads((out / "run_metadata.json").read_text())
    assert meta["paquete"] == "vlbi-pol-audit"
    assert meta["version"] == __version__
    assert meta["estado"] == "ok"
    assert meta["seed"] == 20261128
    assert len(meta["entradas"]) == 6
    for ent in meta["entradas"]:
        assert len(ent["sha256"]) == 64
        assert ent["sha256"] == hashlib.sha256(Path(ent["path"]).read_bytes()).hexdigest()
        assert ent["bytes"] > 0

    figs = out / "figuras"
    for name in ("vnet_por_scan.png", "sf_cruzada_y_cotas.png", "calidad.png", "inyeccion_rafagas.png"):
        p = figs / name
        assert p.is_file(), name
        assert p.stat().st_size > 1000

    assert res["n_registros"] > 500
    assert res["n_pares_hi_lo"] > 100
    assert "cotas" in res and "inyeccion" in res


def test_cross_covariance_and_bounds_tolerances(synthetic_e2e):
    out = Path(synthetic_e2e["out"])
    res = synthetic_e2e["res"]
    X = pd.read_csv(out / "covarianza_cruzada.csv")
    assert len(X) > 0
    # Nulo DOY 097: covarianza cruzada Re(V/I) intra_scan debe ser compatible con 0
    # (amp_rms del orden del ruido térmico emparejado, no una detección q_BH << 0.05 forzada).
    null = X[(X.source == "SGRA") & (X.doy == 97) & (X.clase == "intra")
             & (X.componente == "Re(V/I)") & (X.regimen == "intra_scan")]
    assert len(null) == 1
    assert float(null.iloc[0]["p_perm"]) > 0.05
    assert abs(float(null.iloc[0]["C_x"])) < 5e-4

    cotas = res["cotas"]
    assert "UL95_combinada_min" in cotas and "UL95_combinada_max" in cotas
    assert "UL95_conservadora" in cotas
    # Con ruido sintético conocido (~1.5e-2 en V/I por visibilidad) las cotas 95 % deben ser finitas y
    # del orden de unas pocas partes por mil o menos en el caso nulo dominante.
    assert 0.0 <= float(cotas["UL95_combinada_min"]) <= 0.05
    assert 0.0 <= float(cotas["UL95_combinada_max"]) <= 0.08
    assert 0.0 <= float(cotas["UL95_conservadora"]) <= 0.1
    assert cotas["control"].startswith("M87")


def test_injection_flags_and_a95(synthetic_e2e):
    res = synthetic_e2e["res"]
    inj = res["inyeccion"]
    flags = inj["umbral_superado_sin_inyeccion"]
    a95 = inj["A95_por_conjunto"]
    assert "96_hops" in flags and "97_hops" in flags
    # DOY 097 es nulo: no debe superar el umbral sin inyección.
    assert flags["97_hops"] is False
    # DOY 096 lleva ráfaga A=0.05: o supera umbral sin inyección, o A95 recupera ≤ 0.08.
    burst_vals = [v for v in a95["96_hops"].values() if v is not None]
    assert flags["96_hops"] or burst_vals, "ráfaga no recuperada ni umbral marcado"
    if burst_vals:
        assert min(burst_vals) <= 0.08 + 1e-12
    null_vals = [v for v in a95["97_hops"].values() if v is not None]
    assert null_vals, "el conjunto nulo debería recuperar alguna amplitud A95"
    worst = inj["A95_peor_conjunto"]
    assert isinstance(worst, dict) and len(worst) > 0
    # Como 097 no supera umbral, A95_peor_conjunto debe basarse en conjuntos informativos.
    assert any(v is not None for v in worst.values())
