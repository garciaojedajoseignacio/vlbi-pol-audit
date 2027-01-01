"""Tests unitarios y de integración para las 5 mejoras científicas de la versión 0.2.3."""
from __future__ import annotations

import json
import typing
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from vlbi_pol_audit import __version__, audit, cli
from vlbi_pol_audit import diagnostics as dg
from vlbi_pol_audit import estimators as est
from vlbi_pol_audit import io as vio
from vlbi_pol_audit import null_tests as nt
from vlbi_pol_audit import synthetic as syn


# ------------------------------------------------------------------ 1. Agrupación por (bl, stage)
def _make_dual_bl_csv(tmp_path: Path, offset_a: float = 0.05, offset_b: float = -0.05, seed: int = 123) -> list[str]:
    """Crea un CSV sintético con dos baselines intra-sitio (AA-AP y SM-JC) con distintos offsets R/L
    en el mismo (source, doy, pipeline, stage) y dos sub-bandas hi/lo independientes."""
    rng = np.random.default_rng(seed)
    n_scans, per_scan = 12, 15
    rows = []
    jd0 = 2457850.5
    for st1, st2, off in (("AA", "AP", offset_a), ("SM", "JC", offset_b)):
        t_list, scan_list = [], []
        t = 0.0
        for sc in range(n_scans):
            for _ in range(per_scan):
                t_list.append(t)
                scan_list.append(sc)
                t += 10.0
            t += 300.0
        t_arr = np.array(t_list)
        jd_arr = jd0 + t_arr / 86400.0
        for band in ("hi", "lo"):
            n = len(t_arr)
            v_re = off + rng.normal(0.0, 0.001, n)
            v_im = rng.normal(0.0, 0.001, n)
            for k in range(n):
                rows.append(dict(
                    source="SGRA", band=band, doy=96, pipeline="hops", stage="netcal",
                    jd=jd_arr[k], st1=st1, st2=st2, u=100.0, v=50.0,
                    I_re=2.0, I_im=0.0, V_re=2.0 * v_re[k], V_im=2.0 * v_im[k],
                    sigma_I=0.002, sigma_V=0.002, el1=45.0, el2=45.0,
                    file=f"SYN_SGRA_2017_096_{band}_hops_netcal.csv",
                ))
    p = tmp_path / "dual_bl.csv"
    pd.DataFrame(rows).to_csv(p, index=False)
    return [str(p)]


def test_sf_and_injection_group_by_baseline_no_offset_mixing(tmp_path):
    """Dos baselines intra-sitio (AA-AP y SM-JC) con offsets R/L opuestos (+5 % y -5 %) NO deben
    mezclarse dentro de lag_pairs: Dx debe permanecer ~0 (no inflado por (0.10)^2/2 = 0.005)."""
    csvs = _make_dual_bl_csv(tmp_path)
    out = tmp_path / "out_dual"
    res = audit.run(
        [], str(out),
        dict(seed=42, target="SGRA", control="M87", nperm=40, nsim=40, nnull=40, ninj=15,
             inj_durs_s=[20.0], inj_rates_h=[10.0], inj_amps=[0.002, 0.008],
             plots=False, skip_crosscov=True),
        csvs=csvs,
    )
    sf = pd.read_csv(out / "funcion_estructura_cruzada.csv")
    assert "bl" in sf.columns and "stage" in sf.columns
    assert set(sf["bl"].unique()) == {"AA-AP", "SM-JC"}
    sf_re = sf[sf.componente == "Re(V/I)"]
    assert (sf_re["Dx"].abs() < 1e-4).all(), f"Dx inflado por mezcla de baselines: {sf_re['Dx'].tolist()}"

    inj = pd.read_csv(out / "inyeccion_rafagas.csv")
    assert "bl" in inj.columns and "stage" in inj.columns
    assert set(inj["bl"].unique()) == {"AA-AP", "SM-JC"}
    assert set(res["inyeccion"]["A95_por_conjunto"].keys()) == {
        "96_hops_netcal_AA-AP", "96_hops_netcal_SM-JC",
    }
    assert set(res["cotas"]["por_conjunto"].keys()) == {
        "96_hops_netcal_AA-AP", "96_hops_netcal_SM-JC",
    }


def test_sf_single_baseline_keeps_legacy_schema(tmp_path):
    """Cuando cada (source, doy, pipeline) tiene un único (stage, bl), se conserva el esquema sin columnas bl/stage."""
    csvs = _make_dual_bl_csv(tmp_path)
    df = pd.read_csv(csvs[0])
    p_one = tmp_path / "single_bl.csv"
    df[df.st1 == "AA"].to_csv(p_one, index=False)
    out = tmp_path / "out_single"
    res = audit.run(
        [], str(out),
        dict(seed=42, target="SGRA", control="M87", nperm=40, nsim=40, nnull=40, ninj=15,
             inj_durs_s=[20.0], inj_rates_h=[10.0], inj_amps=[0.002],
             plots=False, skip_crosscov=True),
        csvs=[str(p_one)],
    )
    sf = pd.read_csv(out / "funcion_estructura_cruzada.csv")
    assert "bl" not in sf.columns and "stage" not in sf.columns
    assert list(res["inyeccion"]["A95_por_conjunto"].keys()) == ["96_hops"]


# ------------------------------------------------------------------ 2. BH-FDR sobre (p_perm, p_flip)
def test_bh_fdr_dual_methods_and_anti_conservativeness():
    """Verifica bonferroni_min, separate, min_uncorrected y demuestra el sesgo anti-conservador de min(p1,p2)."""
    p_perm = np.array([0.001, 0.02, 0.40, 0.80])
    p_flip = np.array([0.500, 0.03, 0.02, 0.90])

    d_bonf = est.bh_fdr_dual(p_perm, p_flip, "bonferroni_min")
    d_sep = est.bh_fdr_dual(p_perm, p_flip, "separate")
    d_leg = est.bh_fdr_dual(p_perm, p_flip, "min_uncorrected")

    assert set(d_bonf.keys()) == {"q_BH"}
    assert set(d_sep.keys()) == {"q_BH_perm", "q_BH_flip", "q_BH"}
    assert set(d_leg.keys()) == {"q_BH"}
    assert np.all(d_bonf["q_BH"] >= d_leg["q_BH"] - 1e-12)
    assert d_sep["q_BH"][0] >= d_sep["q_BH_flip"][0] - 1e-12
    assert d_sep["q_BH"][0] > 0.5

    with pytest.raises(ValueError, match="bh_method"):
        est.bh_fdr_dual(p_perm, p_flip, "invalido")

    rng = np.random.default_rng(20270101)
    n_trials, m, alpha = 2000, 20, 0.05
    fp_leg = fp_bonf = fp_sep = 0
    for _ in range(n_trials):
        p1 = rng.uniform(0, 1, m)
        p2 = rng.uniform(0, 1, m)
        fp_leg += int(np.any(est.bh_fdr_dual(p1, p2, "min_uncorrected")["q_BH"] < alpha))
        fp_bonf += int(np.any(est.bh_fdr_dual(p1, p2, "bonferroni_min")["q_BH"] < alpha))
        fp_sep += int(np.any(est.bh_fdr_dual(p1, p2, "separate")["q_BH"] < alpha))
    assert fp_leg / n_trials > 0.075
    assert fp_bonf / n_trials <= 0.065
    assert fp_sep / n_trials <= 0.02


# ------------------------------------------------------------------ 3. --tau-max y T = t.max() - t.min()
def test_burst_detection_invariant_to_t_origin():
    """burst_detection debe producir resultados idénticos cuando t se desplaza por una constante t0 != 0."""
    d = syn.make_track(seed=77, n_scans=12)
    t0 = d.t.to_numpy()
    t_shifted = t0 + 86400.0 * 3.5

    D1, info1 = nt.burst_detection(t0, d.a, d.b, d.scan, nt.substream(77, "inv"),
                                   durs=(20.0,), rates=(10.0,), amps=(0.001, 0.004), nnull=50, ninj=20)
    D2, info2 = nt.burst_detection(t_shifted, d.a, d.b, d.scan, nt.substream(77, "inv"),
                                   durs=(20.0,), rates=(10.0,), amps=(0.001, 0.004), nnull=50, ninj=20)
    pd.testing.assert_frame_equal(D1, D2)
    assert info1 == info2


def test_tau_max_propagated_to_burst_detection(tmp_path):
    """audit.run debe propagar tau_max_s a burst_detection (cambia obs/thr95) y validar tau_max_s > tau_edges[0]."""
    csvs = _make_dual_bl_csv(tmp_path)
    df = pd.read_csv(csvs[0])
    p_one = tmp_path / "one.csv"
    df[df.st1 == "AA"].to_csv(p_one, index=False)

    base = dict(seed=99, target="SGRA", control="M87", nperm=20, nsim=20, nnull=40, ninj=10,
                inj_durs_s=[20.0], inj_rates_h=[10.0], inj_amps=[0.002],
                plots=False, skip_crosscov=True)
    audit.run([], str(tmp_path / "t60"), {**base, "tau_max_s": 60.0}, csvs=[str(p_one)])
    audit.run([], str(tmp_path / "t300"), {**base, "tau_max_s": 300.0}, csvs=[str(p_one)])
    d60 = pd.read_csv(tmp_path / "t60/inyeccion_rafagas.csv")
    d300 = pd.read_csv(tmp_path / "t300/inyeccion_rafagas.csv")
    assert d60["obs"].iloc[0] != d300["obs"].iloc[0]

    with pytest.raises(ValueError, match="tau_max_s"):
        audit.run([], str(tmp_path / "tbad"), {**base, "tau_max_s": 5.0}, csvs=[str(p_one)])


# ------------------------------------------------------------------ 4. Type hints en API pública
@pytest.mark.parametrize("mod,funcs", [
    (est, ("signed_ratio", "wmean", "wcov", "cross_covariance", "lag_pairs", "cross_structure_function",
           "upper_limit", "excess_upper_limit", "combine_inverse_variance", "bh_fdr", "bh_fdr_dual",
           "summarize_bounds")),
    (nt, ("substream", "exact_sign_flips", "reference_control", "boxcar_signal", "burst_detection",
          "recover_burst", "faraday_ratio")),
    (dg, ("scan_means", "elevation_correlation", "station_dropouts", "artefact_flags",
          "artefact_association", "baseline_class_summary", "leakage_correlation")),
    (audit, ("export_series", "load_records", "run")),
])
def test_public_functions_have_type_hints(mod, funcs):
    """Las funciones públicas principales deben declarar anotaciones de parámetros y retorno."""
    for name in funcs:
        fn = getattr(mod, name)
        hints = typing.get_type_hints(fn)
        assert "return" in hints, f"{mod.__name__}.{name} sin tipo de retorno"
        assert len(hints) >= 2, f"{mod.__name__}.{name} sin anotaciones de argumentos"


# ------------------------------------------------------------------ 5. Diagnóstico de fuga Q,U -> V
def test_parallactic_angle_geometry():
    """Al cruzar el meridiano (HA=0), psi=0 si lat>dec y +/-180 si lat<dec; es antisimétrico en HA."""
    jd = np.array([2457850.5])
    gmst = vio.gmst_rad(jd)[0]
    lat = np.deg2rad(-23.0)
    lon = 0.0
    ra = gmst  # HA = 0
    pa_north = vio.parallactic_angle_deg(lat, lon, ra, np.deg2rad(12.0), jd)[0]
    assert np.isclose(abs(pa_north), 180.0, atol=1e-6)
    pa_south = vio.parallactic_angle_deg(lat, lon, ra, np.deg2rad(-40.0), jd)[0]
    assert np.isclose(pa_south, 0.0, atol=1e-6)
    pa_pos = vio.parallactic_angle_deg(lat, lon, ra - 0.3, np.deg2rad(-40.0), jd)[0]
    pa_neg = vio.parallactic_angle_deg(lat, lon, ra + 0.3, np.deg2rad(-40.0), jd)[0]
    assert np.isclose(pa_pos, -pa_neg, atol=1e-6)


def test_leakage_correlation_recovers_injected_and_null():
    """leakage_correlation detecta fuga inyectada V/I ~ m_lin y cos(2*psi), y es nulo con ruido puro."""
    rng = np.random.default_rng(20270101)
    n = 120
    pa = np.linspace(-80.0, 80.0, n)
    m_lin = rng.uniform(0.02, 0.15, n)
    base = dict(source="SGRA", doy=96, band="hi", pipeline="hops", stage="netcal", clase="intra",
                sr=np.full(n, 0.0005), pa1=pa, pa2=pa + 0.05)

    r_leak = 0.05 * m_lin + 0.004 * np.cos(2.0 * np.deg2rad(pa)) + rng.normal(0.0, 0.0005, n)
    df_leak = pd.DataFrame({**base, "file": "f_leak.uvfits", "m_lin": m_lin, "r": r_leak})

    r_null = rng.normal(0.0, 0.0005, n)
    df_null = pd.DataFrame({**base, "file": "f_null.uvfits", "m_lin": rng.uniform(0.02, 0.15, n), "r": r_null})

    T = dg.leakage_correlation(pd.concat([df_leak, df_null], ignore_index=True), clase="intra")
    assert len(T) == 2
    row_leak = T[T.file == "f_leak.uvfits"].iloc[0]
    row_null = T[T.file == "f_null.uvfits"].iloc[0]
    assert row_leak["q_BH_mlin"] < 0.01 and row_leak["rho_mlin"] > 0.5
    assert row_leak["q_BH_2pa"] < 0.01 and row_leak["amp_2pa"] > 0.002
    assert row_null["q_BH_mlin"] > 0.05 and row_null["q_BH_2pa"] > 0.05

    assert len(dg.leakage_correlation(df_null.drop(columns=["m_lin"]))) == 0


def test_cli_bh_method_and_diag_leakage(tmp_path):
    """Verifica las opciones CLI --bh-method y --diag-leakage (diag_fuga_pol.csv solo se crea si se activa)."""
    import sys
    sys.path.insert(0, str(Path(__file__).parent))
    from test_audit_synthetic_e2e import write_synthetic_uvfits

    data_dir = tmp_path / "data"
    data_dir.mkdir()
    for band in ("hi", "lo"):
        write_synthetic_uvfits(
            data_dir / f"SYN_SGRA_2017_096_{band}_hops_netcal.uvfits",
            source="SGRA", band=band, seed=10 if band == "hi" else 11,
        )
        write_synthetic_uvfits(
            data_dir / f"SYN_M87_2017_096_{band}_hops_netcal.uvfits",
            source="M87", band=band, seed=20 if band == "hi" else 21,
        )

    out_off = tmp_path / "out_off"
    cli.main([
        "audit", "--data", str(data_dir), "--out", str(out_off),
        "--nperm", "40", "--nsim", "40", "--skip-injection", "--no-plots",
        "--bh-method", "separate",
    ])
    assert not (out_off / "diag_fuga_pol.csv").exists()
    cov = pd.read_csv(out_off / "covarianza_cruzada.csv")
    assert {"q_BH", "q_BH_perm", "q_BH_flip"}.issubset(cov.columns)
    meta = json.loads((out_off / "run_metadata.json").read_text())
    assert meta["version"] == __version__ == "0.2.4"
    assert meta["parametros"]["bh_method"] == "separate"
    assert meta["parametros"]["diag_leakage"] is False

    out_on = tmp_path / "out_on"
    cli.main([
        "audit", "--data", str(data_dir), "--out", str(out_on),
        "--nperm", "40", "--nsim", "40", "--skip-injection", "--no-plots",
        "--diag-leakage",
    ])
    assert (out_on / "diag_fuga_pol.csv").exists()
    lk = pd.read_csv(out_on / "diag_fuga_pol.csv")
    assert len(lk) == 4
    res = json.loads((out_on / "resultados.json").read_text())
    assert "fuga_pol_mlin_q_lt_0p05" in res["diagnosticos"]
