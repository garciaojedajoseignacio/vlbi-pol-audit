import numpy as np
import pandas as pd
import pytest

from vlbi_pol_audit import io as vio
from vlbi_pol_audit import synthetic as syn


def test_parse_name():
    m = vio.parse_name("/x/ER6_SGRA_2017_096_hi_hops_netcal_LMTcal_10s_ALMArot_dtermcal.uvfits")
    assert m == dict(file="ER6_SGRA_2017_096_hi_hops_netcal_LMTcal_10s_ALMArot_dtermcal.uvfits", source="SGRA", doy=96,
                     band="hi", pipeline="hops", stage="netcal_LMTcal_10s_ALMArot_dtermcal")


def test_csv_roundtrip_and_validation(tmp_path):
    df = syn.make_records(seed=1, n_scans=3)
    p = tmp_path / "v.csv"; df.to_csv(p, index=False)
    R = vio.read_csv_visibilities(p, snr_min=10)
    assert {"r", "ri", "sr", "clase", "snrI"} <= set(R.columns)
    bad = df.drop(columns=["V_re"]); bad.to_csv(p, index=False)
    with pytest.raises(ValueError):
        vio.read_csv_visibilities(p)
    bad = df.copy(); bad["band"] = "mid"; bad.to_csv(p, index=False)
    with pytest.raises(ValueError):
        vio.read_csv_visibilities(p)


def test_pairing_hi_lo():
    R = vio.finalize(syn.make_records(seed=2, n_scans=2))
    M = vio.pair_subbands(R)
    assert len(M) == (R.band == "hi").sum() and {"r_lo", "sr_lo"} <= set(M.columns)


def test_real_uvfits_reader(real_uvfits):
    df = vio.read_uvfits(real_uvfits)
    assert len(df) > 1000 and set(df.band) == {"hi"}
    assert df.el1.between(-90, 90).all() and (df.sigma_I > 0).all()
    assert {"AA-AP"} <= set(df.bl)
    try:
        import astropy  # noqa: F401
    except ImportError:
        pytest.skip("astropy no instalado: se omite el contraste de lectores")
    ref = vio.read_uvfits(real_uvfits, backend="astropy")
    assert len(ref) == len(df)
    for c in ("jd", "u", "v", "I_re", "V_re", "V_im", "sigma_I", "el1"):
        np.testing.assert_allclose(df[c].to_numpy(np.float64), ref[c].to_numpy(np.float64), rtol=1e-6, atol=1e-9)
    assert (df.bl.to_numpy() == ref.bl.to_numpy()).all()
