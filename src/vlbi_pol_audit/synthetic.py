"""Datos sintéticos deterministas (semilla explícita) para pruebas y autoverificación."""
from __future__ import annotations

import numpy as np
import pandas as pd


def make_track(seed, n_scans=20, scan_len_s=300.0, cadence_s=10.0, gap_s=240.0, sigma=2e-3, v0=0.0):
    """Serie emparejada hi/lo de una baseline intra-sitio: t [s], a, b (=Re V/I por banda), sa, sb, scan.
    V = v0 constante (por defecto 0) + ruido gaussiano independiente por banda."""
    rng = np.random.default_rng(seed)
    t, scan = [], []
    t0 = 0.0
    for s in range(n_scans):
        ts = t0 + np.arange(0, scan_len_s, cadence_s)
        t.append(ts); scan.append(np.full(len(ts), s))
        t0 = ts[-1] + cadence_s + gap_s
    t = np.concatenate(t); scan = np.concatenate(scan)
    n = len(t)
    return pd.DataFrame(dict(t=t, scan=scan, a=v0 + rng.normal(0, sigma, n), b=v0 + rng.normal(0, sigma, n),
                             sa=np.full(n, sigma), sb=np.full(n, sigma)))


def make_records(seed, n_scans=30, sigma_I=0.01, flux=1.0, v_true=0.0, el_bias=0.0, el_scale_deg=10.0,
                 snr_drop_scans=(), snr_drop_factor=0.2, drop_bias=0.0, file="SYN_X_2017_000"):
    """Registros canónicos (hi y lo) de 3 baselines (AA-AP intra, AA-LM larga, AP-SM larga) con elevación
    variable. Artefactos opcionales:
      el_bias: V espuria = el_bias * I * exp(-(el-5)/el_scale) (crece a baja elevación),
      snr_drop_scans: scans donde |I| cae por snr_drop_factor (decorrelación) y se suma drop_bias a V/I."""
    rng = np.random.default_rng(seed)
    rows = []
    jd0 = 2457849.5
    bls = [("AA", "AP", 1e7), ("AA", "LM", 6e9), ("AP", "SM", 7e9)]
    for band in ("hi", "lo"):
        for s in range(n_scans):
            for k in range(30):
                tsec = s * 600 + k * 10
                el = 5 + 70 * np.sin(np.pi * (s + k / 30) / n_scans)       # 5° -> 75° -> 5°
                for st1, st2, uv in bls:
                    I = flux * (0.6 if st2 != "AP" else 1.0)
                    v = v_true + el_bias * np.exp(-(el - 5) / el_scale_deg)
                    if s in snr_drop_scans:
                        I *= snr_drop_factor; v += drop_bias
                    nI = rng.normal(0, sigma_I, 2); nV = rng.normal(0, sigma_I, 2)
                    rows.append(dict(file=f"{file}_{band}", source="SYN", doy=0, band=band, pipeline="syn", stage="t",
                                     jd=jd0 + tsec / 86400, st1=st1, st2=st2, u=uv, v=0.0, el1=el, el2=el,
                                     I_re=I + nI[0], I_im=nI[1], V_re=v * I + nV[0], V_im=nV[1],
                                     sigma_I=sigma_I, sigma_V=sigma_I, freq_GHz=229.1 if band == "hi" else 227.1, scan=s))
    return pd.DataFrame(rows)
