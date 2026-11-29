"""Ruido puro (V = 0): el estimador cruzado converge a cero sin sesgo positivo."""
import numpy as np

from vlbi_pol_audit import estimators as est
from vlbi_pol_audit import synthetic as syn

N_SEEDS = 300


def _many(fn):
    return np.array([fn(syn.make_track(1000 + k), k) for k in range(N_SEEDS)])


def test_cross_covariance_unbiased_under_pure_noise():
    sigma = 2e-3
    cx = _many(lambda d, k: est.cross_covariance(d.a, d.b, d.sa, d.sb, d.scan, "intra_scan", nperm=20, rng=k)["C_x"])
    sem = cx.std(ddof=1) / np.sqrt(len(cx))
    # (1) media compatible con 0 a 3 sigma
    assert abs(cx.mean()) < 3 * sem
    # (2) sin sesgo positivo sistemático: fracción positiva compatible con 1/2 (binomial, 3 sigma)
    frac = np.mean(cx > 0)
    assert abs(frac - 0.5) < 3 * np.sqrt(0.25 / len(cx))
    # (3) contraste: el estimador auto-banda (varianza) SÍ está sesgado por sigma^2; el cruzado no
    assert cx.mean() < 0.01 * sigma ** 2
    auto = np.array([np.var(syn.make_track(1000 + k).a) for k in range(30)])
    assert auto.mean() > 0.9 * sigma ** 2


def test_cross_covariance_converges_with_n():
    # la dispersión del estimador baja ~ 1/sqrt(N)
    sd = []
    for n_scans in (5, 80):
        v = [est.cross_covariance(*(lambda d: (d.a, d.b, d.sa, d.sb, d.scan))(syn.make_track(50 + k, n_scans=n_scans)),
                                  "intra_scan", nperm=5, rng=k)["C_x"] for k in range(60)]
        sd.append(np.std(v))
    assert sd[1] < 0.4 * sd[0]


def test_cross_structure_function_unbiased_under_pure_noise():
    dx = []
    for k in range(80):
        d = syn.make_track(5000 + k, n_scans=10)
        T = est.cross_structure_function(d.t, d.a, d.b, d.scan, nsim=10, rng=k)
        dx.append(T.set_index("tau_lo_s").Dx)
    D = np.vstack([x.reindex(dx[0].index).to_numpy() for x in dx])
    m, sem = D.mean(0), D.std(0, ddof=1) / np.sqrt(len(D))
    assert np.all(np.abs(m) < 3.5 * sem)          # cada bin compatible con 0
    assert np.mean(m > 0) <= 0.85                 # no todos los bins positivos


def test_signed_ratio_has_no_rice_bias_while_abs_does():
    rng = np.random.default_rng(1)
    n = 200000
    I = 1.0 + rng.normal(0, 0.05, n) + 1j * rng.normal(0, 0.05, n)
    V = rng.normal(0, 0.05, n) + 1j * rng.normal(0, 0.05, n)        # V verdadero = 0
    r, ri, sr = est.signed_ratio(I, V, np.full(n, 0.05))
    assert abs(r.mean()) < 4 * r.std() / np.sqrt(n)
    assert np.abs(V / I).mean() > 0.05                               # |V/I| sesgado (Rice): ~0.063


def test_signal_recovered_when_present():
    # una señal común s(t) con rms 1e-3 aparece en C_x; el ruido (2e-3) no
    vals = []
    for k in range(40):
        d = syn.make_track(900 + k, n_scans=20)
        rng = np.random.default_rng(k)
        s = np.repeat(rng.normal(0, 1e-3, d.scan.nunique() * 3), 10)[: len(d)]   # bloques de 100 s
        vals.append(est.cross_covariance(d.a + s, d.b + s, d.sa, d.sb, d.scan, "intra_scan", nperm=5, rng=k)["C_x"])
    assert 0.5e-6 < np.mean(vals) < 1.2e-6


def test_upper_limits_are_real_and_monotonic():
    assert est.upper_limit(-1e-6, 1e-7) == np.sqrt(1.645e-7)
    assert est.upper_limit(1e-6, 1e-7) > est.upper_limit(0.0, 1e-7)
    assert est.excess_upper_limit(1e-6, 1e-7, 2e-6, 1e-7) == est.upper_limit(-1e-6, np.hypot(1e-7, 1e-7))
