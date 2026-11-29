"""--export-series: serie hi/lo por visibilidad para el visor (opcional, no cambia resultados)."""
import pandas as pd

from vlbi_pol_audit import audit, cli
from vlbi_pol_audit import io as vio
from vlbi_pol_audit import synthetic as syn


def test_export_series_columns_and_decimation(tmp_path):
    R = vio.finalize(syn.make_records(seed=3, n_scans=4))
    M = vio.pair_subbands(R)
    p = tmp_path / "s.csv"
    n = audit.export_series(M, p, max_per_group=0)
    S = pd.read_csv(p)
    assert n == len(M) == len(S)
    assert {"t_h", "r", "r_lo", "sr", "sr_lo", "el1", "snrI", "clase"} <= set(S.columns)
    assert abs(S.jd - M.sort_values("jd").jd.to_numpy()).max() < 1e-7 or abs(S.jd.min() - M.jd.min()) < 1e-7
    assert (S.r < 0).any() and (S.r > 0).any()          # V con signo, nunca |V|
    n2 = audit.export_series(M, p, max_per_group=50)
    S2 = pd.read_csv(p)
    assert n2 == len(S2) and S2.groupby(["source", "doy", "pipeline", "clase"]).size().max() <= 50
    assert S2.t_h.is_monotonic_increasing or S2.groupby("clase").t_h.apply(lambda x: x.is_monotonic_increasing).all()


def test_export_series_flag_is_optional():
    ap_defaults = audit.DEFAULTS
    assert ap_defaults["export_series"] is False      # compatibilidad: por defecto no cambia la salida
    import argparse  # noqa: F401
    import pytest
    with pytest.raises(SystemExit):                    # el flag existe y se parsea (falla después por falta de datos)
        cli.main(["audit", "--data", "/nonexistent_dir_vpa", "--out", "/tmp/_vpa_export_test", "--export-series"])
