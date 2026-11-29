"""Inyección de ráfagas conocidas: recuperación de amplitud y duración; determinismo con semilla."""
import numpy as np
import pytest

from vlbi_pol_audit import null_tests as nt
from vlbi_pol_audit import synthetic as syn


@pytest.mark.parametrize("amp,dur,seed", [(0.01, 120.0, 1), (0.006, 60.0, 2), (-0.008, 200.0, 3)])
def test_single_burst_amplitude_and_duration(amp, dur, seed):
    d = syn.make_track(seed, n_scans=6, sigma=2e-3)
    t = d.t.to_numpy()
    t0 = t[32]          # 20 s dentro del scan 2: la ráfaga (<=280 s) queda entera dentro del scan observado
    s = nt.boxcar_signal(t, [t0], dur, amp)
    r = nt.recover_burst(t, d.a + s, d.b + nt.FARADAY_HI_LO * s, d.sa, d.sb)
    assert abs(r["dur"] - dur) <= 20.0                     # ±2 muestras de 10 s
    assert abs(r["t0"] - t0) <= 20.0
    assert abs(r["A_mean"] - amp) <= 0.2 * abs(amp)        # ±20 %
    assert abs(r["A_cross"] - amp) <= 0.25 * abs(amp)
    assert np.sign(r["A_cross"]) == np.sign(amp)


def test_detection_fraction_increases_with_amplitude_and_is_seeded():
    d = syn.make_track(7, n_scans=20, sigma=2e-3)
    args = (d.t.to_numpy(), d.a.to_numpy(), d.b.to_numpy(), d.scan.to_numpy())
    kw = dict(durs=(60.0,), rates=(10.0,), amps=(0.0005, 0.004, 0.02), nnull=100, ninj=30)
    D1, info1 = nt.burst_detection(*args, nt.substream(123, "x"), **kw)
    D2, info2 = nt.burst_detection(*args, nt.substream(123, "x"), **kw)
    assert D1.equals(D2) and info1 == info2                 # determinista
    f = D1.frac_detect.to_numpy()
    assert f[0] <= 0.3 and f[-1] >= 0.95 and np.all(np.diff(f) >= -0.1)
    assert info1["A95"]["dur60s_rate10h"] in (0.004, 0.02)


def test_substream_independent_of_order():
    a = nt.substream(1, "sf", "SGRA", 96).normal(size=3)
    _ = nt.substream(1, "otro").normal(size=10)
    b = nt.substream(1, "sf", "SGRA", 96).normal(size=3)
    assert np.array_equal(a, b)
    assert not np.array_equal(a, nt.substream(2, "sf", "SGRA", 96).normal(size=3))
