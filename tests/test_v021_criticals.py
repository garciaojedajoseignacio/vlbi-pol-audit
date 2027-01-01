"""Tests unitarios para las 3 correcciones críticas de la versión 0.2.1 (pin de versión actualizado a 0.2.3)."""
import json
import logging

import numpy as np
import pandas as pd
import pytest

from vlbi_pol_audit import __version__, audit, cli
from vlbi_pol_audit import estimators as est
from vlbi_pol_audit import io as vio
from vlbi_pol_audit import null_tests as nt
from vlbi_pol_audit import synthetic as syn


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


def _write_synthetic_uvfits(path, n_vis=6, n_chan=1, n_if=1, permuted_axes=True):
    """Genera un UVFITS mínimo (random groups + tabla AIPS AN) para probar CTYPEk y multi-canal/IF."""
    # Ejes permutados: 2=COMPLEX, 3=STOKES, 4=IF, 5=FREQ, 6=DEC--SIN, 7=RA---SIN
    if permuted_axes:
        axes = [
            ("COMPLEX", 3, 1.0, 1.0),
            ("STOKES", 4, -1.0, -1.0),
            ("IF", n_if, 1.0, 1.0),
            ("FREQ", n_chan, 229.1e9, 1.856e9),
            ("DEC--SIN", 1, -29.2417, 1.0),
            ("RA---SIN", 1, 291.2127, 1.0),
        ]
    else:
        axes = [
            ("COMPLEX", 3, 1.0, 1.0),
            ("STOKES", 4, -1.0, -1.0),
            ("FREQ", n_chan, 229.1e9, 1.856e9),
            ("IF", n_if, 1.0, 1.0),
            ("RA", 1, 291.2127, 1.0),
            ("DEC", 1, -29.2417, 1.0),
        ]
    cards = [
        _fits_card("SIMPLE", True),
        _fits_card("BITPIX", -32),
        _fits_card("NAXIS", 1 + len(axes)),
        _fits_card("NAXIS1", 0),
    ]
    for idx, (_, nax, _, _) in enumerate(axes, start=2):
        cards.append(_fits_card(f"NAXIS{idx}", nax))
    cards += [
        _fits_card("GROUPS", True),
        _fits_card("PCOUNT", 5),
        _fits_card("GCOUNT", n_vis),
        _fits_card("PTYPE1", "UU---SIN"), _fits_card("PSCAL1", 1.0), _fits_card("PZERO1", 0.0),
        _fits_card("PTYPE2", "VV---SIN"), _fits_card("PSCAL2", 1.0), _fits_card("PZERO2", 0.0),
        _fits_card("PTYPE3", "BASELINE"), _fits_card("PSCAL3", 1.0), _fits_card("PZERO3", 0.0),
        _fits_card("PTYPE4", "DATE"), _fits_card("PSCAL4", 1.0), _fits_card("PZERO4", 2457850.0),
        _fits_card("PTYPE5", "DATE"), _fits_card("PSCAL5", 1.0), _fits_card("PZERO5", 0.0),
    ]
    for idx, (ct, _, crval, cdelt) in enumerate(axes, start=2):
        cards += [
            _fits_card(f"CTYPE{idx}", ct),
            _fits_card(f"CRVAL{idx}", crval),
            _fits_card(f"CDELT{idx}", cdelt),
            _fits_card(f"CRPIX{idx}", 1.0),
        ]
    cards.append(f"{'END':<80}".encode("ascii"))
    hdr = _pad_block(b"".join(cards))

    n_data_vals = 3 * 4 * n_chan * n_if
    raw = np.zeros((n_vis, 5 + n_data_vals), dtype=">f4")
    raw[:, 0] = 1e-3
    raw[:, 1] = 2e-3
    raw[:, 2] = 256 * 1 + 2
    raw[:, 3] = 0.0
    raw[:, 4] = np.linspace(0.1, 0.2, n_vis)
    vis = raw[:, 5:].reshape(n_vis, n_if * n_chan * 4, 3)
    vis[:, :, 0] = 1.0      # Re(RR/LL/RL/LR)
    vis[:, :, 1] = 0.0      # Im
    vis[:, :, 2] = 100.0    # peso = 1/sigma^2 -> sigma = 0.1
    data_bytes = _pad_data(raw.tobytes())

    # Extensión BINTABLE AIPS AN (2 estaciones: AA y LM)
    an_dtype = np.dtype([("ANNAME", "S8"), ("STABXYZ", ">f8", (3,)), ("NOSTA", ">i4")])
    an_rows = np.zeros(2, dtype=an_dtype)
    an_rows["ANNAME"] = [b"AA      ", b"LM      "]
    an_rows["STABXYZ"] = [[2225061.0, -5440057.0, -2481681.0], [-768715.0, -5988507.0, 2063354.0]]
    an_rows["NOSTA"] = [1, 2]
    rowlen = an_dtype.itemsize
    ecards = [
        _fits_card("XTENSION", "BINTABLE"),
        _fits_card("BITPIX", 8),
        _fits_card("NAXIS", 2),
        _fits_card("NAXIS1", rowlen),
        _fits_card("NAXIS2", 2),
        _fits_card("PCOUNT", 0),
        _fits_card("GCOUNT", 1),
        _fits_card("TFIELDS", 3),
        _fits_card("EXTNAME", "AIPS AN"),
        _fits_card("TTYPE1", "ANNAME"), _fits_card("TFORM1", "8A"),
        _fits_card("TTYPE2", "STABXYZ"), _fits_card("TFORM2", "3D"),
        _fits_card("TTYPE3", "NOSTA"), _fits_card("TFORM3", "1J"),
        f"{'END':<80}".encode("ascii"),
    ]
    ehdr = _pad_block(b"".join(ecards))
    ebuf = _pad_data(an_rows.tobytes())
    path.write_bytes(hdr + data_bytes + ehdr + ebuf)


# --- Versión ---
def test_version_is_0_2_2():
    assert __version__ == "0.2.3"


# --- Crítica 1: grupos vacíos / sin baselines intra-sitio / --sf-class ---
def test_summarize_bounds_and_reference_control_empty():
    C, summ = est.summarize_bounds(pd.DataFrame(), None, 20.0)
    assert len(C) == 0 and "tau_lo_s" in C.columns
    assert summ["UL95_combinada_min"] is None and summ["UL95_conservadora"] is None

    C2, summ2 = nt.reference_control(pd.DataFrame(), "J1924-2914", "M87")
    assert len(C2) == 0 and summ2["tau_rango_s"] is None


def test_audit_run_without_intra_site_and_with_sf_class(tmp_path, caplog):
    # Crear registros sintéticos SOLO con baselines largas (sin AA-AP)
    df = syn.make_records(seed=42, n_scans=6)
    df["source"] = "J1924-2914"
    df["st1"] = "AA"
    df["st2"] = "LM"
    df["u"] = 4.0e9
    df["v"] = 3.0e9
    csv_path = tmp_path / "calibrador.csv"
    df.to_csv(csv_path, index=False)

    # 1) sf_class='intra' (por defecto): no debe lanzar AttributeError ni StopIteration
    out_empty = tmp_path / "out_intra"
    with caplog.at_level(logging.WARNING, logger="vlbi_pol_audit"):
        res = audit.run([], str(out_empty), dict(
            target="J1924-2914", control="M87", sf_class="intra", plots=False,
            nperm=20, nsim=10, nnull=20, ninj=5,
        ), csvs=[str(csv_path)])
    assert res["cotas"]["UL95_combinada_min"] is None
    assert res["cotas"]["tabla_rg_c"] == []
    assert res["inyeccion"]["A95_peor_conjunto"] == {}
    assert any("sin pares hi/lo en clase 'intra'" in r.message for r in caplog.records)

    # 2) sf_class='larga' vía CLI: debe calcular cotas e inyección y registrar sf_class
    out_larga = tmp_path / "out_larga"
    cli.main([
        "audit", "--csv", str(csv_path), "--out", str(out_larga),
        "--target", "J1924-2914", "--control", "M87", "--sf-class", "larga",
        "--no-plots", "--nperm", "20", "--nsim", "10", "--nnull", "20", "--ninj", "5",
    ])
    meta = json.loads((out_larga / "run_metadata.json").read_text())
    res_l = json.loads((out_larga / "resultados.json").read_text())
    assert meta["estado"] == "ok" and meta["parametros"]["sf_class"] == "larga"
    assert res_l["cotas"]["UL95_combinada_min"] is not None
    assert len(res_l["inyeccion"]["A95_por_conjunto"]) == 1


# --- Crítica 2: NAME_RE con - / +, discover_uvfits warnings, CTYPEk y multi-canal ---
@pytest.mark.parametrize("fname,expected_source", [
    ("ER6_J1924-2914_2017_096_hi_hops_netcal.uvfits", "J1924-2914"),
    ("ER6_0851+202_2017_097_lo_casa_dtermcal.uvfits", "0851+202"),
    ("ER6_3C279_2017_096_hi_hops_ALMArot.uvfits", "3C279"),
    ("ER6_OJ287_2017_100_lo_aips_cal.uvfits", "OJ287"),
])
def test_parse_name_calibrators(fname, expected_source):
    m = vio.parse_name(f"/tmp/{fname}")
    assert m["source"] == expected_source


def test_discover_uvfits_warns_for_discarded_files(tmp_path, caplog):
    d1 = tmp_path / "a"; d2 = tmp_path / "b"
    d1.mkdir(); d2.mkdir()
    good = d1 / "ER6_J1924-2914_2017_096_hi_hops_netcal.uvfits"
    dup = d2 / "ER6_J1924-2914_2017_096_hi_hops_netcal.uvfits"
    bad_name = d1 / "archivo_raro.uvfits"
    other_src = d1 / "ER6_0851+202_2017_096_hi_hops_netcal.uvfits"
    excl_stage = d1 / "ER6_J1924-2914_2017_096_lo_hops_zbl.uvfits"
    for p in (good, dup, bad_name, other_src, excl_stage):
        p.write_bytes(b"dummy-uvfits-content")

    with caplog.at_level(logging.WARNING, logger="vlbi_pol_audit"):
        inv = vio.discover_uvfits([str(tmp_path)], sources={"J1924-2914"}, exclude_stage_regex="zbl")
    assert len(inv.files) == 1 and inv.files[0] == str(good)
    assert len(inv.duplicates) == 1
    msgs = [r.message for r in caplog.records]
    assert any("nombre no reconocido" in m for m in msgs)
    assert any("fuente 0851+202" in m for m in msgs)
    assert any("excluida" in m for m in msgs)
    assert any("duplicado SHA-256" in m for m in msgs)


def test_read_uvfits_ctype_axes_and_multichan_rejection(tmp_path, caplog):
    # Ejes permutados: FREQ en eje 5, DEC--SIN en 6, RA---SIN en 7
    p_ok = tmp_path / "ER6_J1924-2914_2017_096_hi_hops_netcal.uvfits"
    _write_synthetic_uvfits(p_ok, n_vis=6, n_chan=1, n_if=1, permuted_axes=True)
    df = vio.read_uvfits(str(p_ok))
    assert len(df) == 6
    assert df["source"].iloc[0] == "J1924-2914"
    assert np.isclose(df["freq_GHz"].iloc[0], 229.1, rtol=1e-5)
    assert df["el1"].between(-90, 90).all()

    # Archivo multi-canal (2 canales): advierte y lanza ValueError explícito
    p_mc = tmp_path / "ER6_0851+202_2017_096_hi_hops_netcal.uvfits"
    _write_synthetic_uvfits(p_mc, n_vis=4, n_chan=2, n_if=1, permuted_axes=True)
    with caplog.at_level(logging.WARNING, logger="vlbi_pol_audit"):
        with pytest.raises(ValueError, match="1 IF x 2 canales"):
            vio.read_uvfits(str(p_mc))
    assert any("1 IF x 2 canales" in r.message for r in caplog.records)


# --- Crítica 3: grados de libertad en intra_scan y nulo exacto con pocos scans ---
def test_cross_covariance_intra_scan_dof_guard():
    rng = np.random.default_rng(7)
    # 1 muestra por scan (10 scans -> dof = 0 < 5): debe devolver None, nunca amp_UL95 = 0.0
    n = 10
    a = rng.normal(0, 1e-3, n); b = rng.normal(0, 1e-3, n)
    s = np.full(n, 1e-3); sc = np.arange(n)
    assert est.cross_covariance(a, b, s, s, sc, "intra_scan", nperm=50, rng=1) is None

    # 1 scan con 5 muestras -> dof = 4 < 5: None
    assert est.cross_covariance(a[:5], b[:5], s[:5], s[:5], np.zeros(5, int), "intra_scan", nperm=50, rng=1) is None

    # 1 scan con 6 muestras -> dof = 5: válido
    out = est.cross_covariance(a[:6], b[:6], s[:6], s[:6], np.zeros(6, int), "intra_scan", nperm=50, rng=1)
    assert out is not None and out["amp_UL95"] > 0


def test_exact_sign_flips_and_burst_detection_few_scans(caplog):
    flips = nt.exact_sign_flips(4)
    assert flips.shape == (16, 4)
    assert set(np.unique(flips)) == {-1.0, 1.0}
    assert len(np.unique(flips, axis=0)) == 16
    with pytest.raises(ValueError):
        nt.exact_sign_flips(10)

    # N_scan = 5 (<= 9): enumeración exacta de 2^5 = 32 combinaciones y advertencia
    d5 = syn.make_track(seed=11, n_scans=5)
    with caplog.at_level(logging.WARNING, logger="vlbi_pol_audit"):
        D5, info5 = nt.burst_detection(d5.t, d5.a, d5.b, d5.scan, np.random.default_rng(1),
                                       durs=(20.0,), rates=(2.0,), amps=(0.002,), nnull=300, ninj=5)
    assert info5["nulo_exacto"] is True and info5["n_scans"] == 5
    # p_obs exacto debe ser múltiplo de 1/32
    assert np.isclose(info5["p_obs"] * 32, round(info5["p_obs"] * 32))
    assert any("enumeran exactamente las 32 combinaciones" in r.message for r in caplog.records)

    # N_scan = 10 (> 9): usa Monte Carlo
    d10 = syn.make_track(seed=12, n_scans=10)
    _, info10 = nt.burst_detection(d10.t, d10.a, d10.b, d10.scan, np.random.default_rng(1),
                                   durs=(20.0,), rates=(2.0,), amps=(0.002,), nnull=50, ninj=5)
    assert info10["nulo_exacto"] is False and info10["n_scans"] == 10


def test_estimators_warn_on_few_scans(caplog):
    d5 = syn.make_track(seed=21, n_scans=5)
    with caplog.at_level(logging.WARNING, logger="vlbi_pol_audit"):
        est.cross_covariance(d5.a, d5.b, d5.sa, d5.sb, d5.scan, "intra_scan", nperm=30, rng=1)
        est.cross_structure_function(d5.t, d5.a, d5.b, d5.scan, nsim=20, rng=1)
    msgs = [r.message for r in caplog.records]
    assert any("cross_covariance" in m and "degenerado" in m for m in msgs)
    assert any("cross_structure_function" in m and "degenerado" in m for m in msgs)
