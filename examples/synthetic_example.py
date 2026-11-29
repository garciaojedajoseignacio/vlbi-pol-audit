#!/usr/bin/env python3
"""Ejemplo mínimo con datos sintéticos (no requiere UVFITS).

1. Ruido puro (V = 0): la covarianza cruzada hi×lo es compatible con cero (sin sesgo positivo),
   mientras que la varianza de una sola banda queda sesgada por sigma^2.
2. Función de estructura cruzada y cota 95 % a la amplitud rms de delta v_net.
3. Inyección de una ráfaga cuadrada conocida y su recuperación (t0, duración, amplitud).

Uso:  python examples/synthetic_example.py
"""
import numpy as np

from vlbi_pol_audit import estimators as est
from vlbi_pol_audit import null_tests as nt
from vlbi_pol_audit import synthetic as syn

SEED = 20261128
SIGMA = 2e-3   # ruido térmico de Re(V/I) por registro de 10 s

# 1) nulo V = 0
cx = [est.cross_covariance(d.a, d.b, d.sa, d.sb, d.scan, "intra_scan", nperm=20, rng=k)["C_x"]
      for k, d in ((k, syn.make_track(SEED + k, sigma=SIGMA)) for k in range(100))]
cx = np.array(cx)
auto = np.mean([np.var(syn.make_track(SEED + k, sigma=SIGMA).a) for k in range(100)])
print(f"[1] <C_x> = {cx.mean():+.2e} ± {cx.std(ddof=1)/np.sqrt(len(cx)):.1e}   (sigma^2 = {SIGMA**2:.1e}; "
      f"varianza auto-banda = {auto:.2e}, sesgada)")

# 2) SF cruzada y cotas
d = syn.make_track(SEED, n_scans=20, sigma=SIGMA)
sf = est.cross_structure_function(d.t, d.a, d.b, d.scan, nsim=200, rng=nt.substream(SEED, "ejemplo-sf"))
print("[2] SF cruzada (ruido puro):")
for _, r in sf.iterrows():
    print(f"    tau {r.tau_lo_s:6.0f}-{r.tau_hi_s:<6.0f} s  n={int(r.n_pares):5d}  D_x={r.Dx:+.2e} (z={r.Dx/r.sd_nulo:+.1f}; bins correlacionados entre sí)  cota95 rms={100*r.amp_UL95:.3f} %")

# 3) ráfaga conocida
t = d.t.to_numpy()
t0, dur, amp = t[32], 120.0, 0.01
s = nt.boxcar_signal(t, [t0], dur, amp)
rec = nt.recover_burst(t, d.a + s, d.b + nt.FARADAY_HI_LO * s, d.sa, d.sb)
print(f"[3] inyectada: t0={t0:.0f} s dur={dur:.0f} s A={100*amp:.2f} %  ->  recuperada: t0={rec['t0']:.0f} s "
      f"dur={rec['dur']:.0f} s A={100*rec['A_mean']:.2f} % (cruzada {100*rec['A_cross']:.2f} %)")
