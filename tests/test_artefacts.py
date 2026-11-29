"""Detección de artefactos de baja elevación y de caída de S/N_I."""
import numpy as np

from vlbi_pol_audit import diagnostics as dg
from vlbi_pol_audit import io as vio
from vlbi_pol_audit import synthetic as syn


def _R(**kw):
    return vio.finalize(syn.make_records(**kw), snr_min=None)


def test_low_elevation_flag_and_association():
    R = dg.artefact_flags(_R(seed=1, el_bias=0.02), el_min_deg=15.0)
    assert R.flag_low_el.any() and not R.flag_low_el.all()
    assert np.all(np.minimum(R.el1, R.el2)[R.flag_low_el] < 15)
    T = dg.artefact_association(R, "flag_low_el")
    assert (T.z > 5).all() and (T.q_BH < 1e-3).all()          # V espuria positiva a baja elevación
    S = dg.scan_means(R)
    E = dg.elevation_correlation(S, clase="intra")
    assert (E.rho < -0.3).all() and (E.q_BH < 0.05).all()


def test_no_false_artefact_without_bias():
    R = dg.artefact_flags(_R(seed=2), el_min_deg=15.0)
    T = dg.artefact_association(R, "flag_low_el")
    assert (T.q_BH > 0.01).all()


def test_snr_drop_detected_and_shift_found():
    drop = (10, 11)
    R = dg.artefact_flags(_R(seed=3, snr_drop_scans=drop, drop_bias=0.03), snr_drop_frac=0.5)
    in_drop = R.scan.isin(drop)
    assert R.flag_snr_drop[in_drop].mean() > 0.9           # sensibilidad
    assert R.flag_snr_drop[~in_drop].mean() < 0.02         # especificidad
    T = dg.artefact_association(R, "flag_snr_drop")
    assert (T.dv > 0).all() and (T.z > 3).all()


def test_snr_cut_never_uses_V():
    df = syn.make_records(seed=4)
    df.loc[::7, "V_re"] *= 1e3                              # V absurda no debe afectar la selección
    a = vio.finalize(df, snr_min=10)
    b = vio.finalize(syn.make_records(seed=4), snr_min=10)
    assert len(a) == len(b)


def test_station_dropouts_and_classes():
    df = syn.make_records(seed=5)
    df = df[~((df.scan == 3) & (df.st2 == "LM"))]
    R = vio.finalize(df)
    D, _ = dg.station_dropouts(R)
    row = D[(D.scan == 3)].iloc[0]
    assert "LM" in row.faltan and row.n_est == row.n_track - 1
    assert set(R.clase) == {"intra", "larga"}
