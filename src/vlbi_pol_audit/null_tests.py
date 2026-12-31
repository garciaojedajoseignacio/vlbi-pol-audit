"""Controles nulos: fuente de referencia (M87*) e inyección/recuperación de ráfagas con semilla fija.

M87* como control instrumental: r_g/c(M87*) ≈ 9 h, así que para tau << 9 h H1' no predice variabilidad
intrínseca de v_net; su D_x(tau) mide el piso instrumental compartido entre bandas (ganancias R/L, D-terms,
calibración común). Solo HOPS por defecto: en CASA de M87* la calibración R/L fuerza V≈0 y subestimaría el piso.

Inyección: ráfagas cuadradas (modelo de 'gap' que se abre ~1–3 r_g/c), de amplitud A en v_net, idénticas en
ambas bandas salvo el factor de conversión de Faraday (229/227)^-3 ≈ 0.974, como proceso de Poisson de tasa
`rate`. Se suman a los residuos REALES (que llevan ruido y sistemáticos reales).
"""
from __future__ import annotations

import logging
import zlib

import numpy as np
import pandas as pd

from .estimators import EXACT_FLIP_MAX_SCANS, lag_pairs, summarize_bounds

log = logging.getLogger("vlbi_pol_audit")

FARADAY_HI_LO = 0.974   # (229/227)^-3, conversión de Faraday en régimen delgado (informe H1')


def substream(seed, *key):
    """Generador determinista e independiente del orden de ejecución: semilla = (seed, crc32(clave))."""
    k = zlib.crc32("|".join(map(str, key)).encode())
    return np.random.default_rng(np.random.SeedSequence([int(seed), k]))


def exact_sign_flips(n_scans):
    """Enumera exactamente las 2^n_scans combinaciones de signos {-1, +1} (para n_scans <= 9)."""
    n_scans = int(n_scans)
    if n_scans < 1 or n_scans > EXACT_FLIP_MAX_SCANS:
        raise ValueError(f"n_scans debe estar entre 1 y {EXACT_FLIP_MAX_SCANS} (recibido {n_scans})")
    idx = np.arange(1 << n_scans, dtype=np.uint32)[:, None]
    bits = (idx >> np.arange(n_scans, dtype=np.uint32)) & 1
    return np.where(bits, 1.0, -1.0)


def reference_control(sf, target="SGRA", control="M87", control_pipelines=("hops",), component="Re(V/I)",
                      rg_c_s=None, tau_max_s=120.0):
    """Compara D_x(tau) de la fuente objetivo con el control (combinación 1/sd^2 entre conjuntos) y produce
    las cotas: combinada, conservadora (máximo por conjunto) y en exceso del control."""
    from .estimators import RG_C_S
    if sf is None or len(sf) == 0 or "componente" not in sf.columns:
        return summarize_bounds(pd.DataFrame(), pd.DataFrame(), rg_c_s or RG_C_S.get(target, np.nan), tau_max_s)
    s = sf[sf.componente == component]
    tgt = s[s.source == target]
    ctl = s[(s.source == control) & (s.pipeline.isin(control_pipelines))]
    return summarize_bounds(tgt, ctl, rg_c_s or RG_C_S.get(target, np.nan), tau_max_s)


def boxcar_signal(t, t0s, dur, amp):
    """Suma de ráfagas cuadradas [t0, t0+dur) de amplitud amp."""
    s = np.zeros_like(t, dtype=float)
    for x in np.atleast_1d(t0s):
        s[(t >= x) & (t < x + dur)] += amp
    return s


def _stat(a, b, pairs):
    i, j = pairs
    return float(np.mean((a[j] - a[i]) * (b[j] - b[i])) / 2)


def burst_detection(t, a, b, scan, rng, durs=(20.0, 60.0), rates=(2.0, 10.0),
                    amps=(0.0005, 0.001, 0.002, 0.004, 0.008), nnull=300, ninj=60, tau_window=(10.0, 120.0),
                    faraday=FARADAY_HI_LO):
    """Fracción de detección de ráfagas inyectadas. Estadístico: D_x en tau_window (≈1–6 r_g/c de Sgr A*).
    Umbral: percentil 95 del nulo por inversión de signo por scan de los datos SIN inyección.
    Devuelve (tabla, info) con A_95 = mínima amplitud detectada en ≥95 % de las inyecciones."""
    t = np.asarray(t, float); a0 = np.asarray(a, float) - np.mean(a); b0 = np.asarray(b, float) - np.mean(b)
    i, j, _ = lag_pairs(t, np.array(tau_window))
    pairs = (i, j)
    usc, inv = np.unique(np.asarray(scan), return_inverse=True)
    n_scans = len(usc)
    if n_scans <= EXACT_FLIP_MAX_SCANS:
        signs = exact_sign_flips(n_scans)
        log.warning("burst_detection: N_scan=%d <= %d; se enumeran exactamente las %d combinaciones de signo",
                    n_scans, EXACT_FLIP_MAX_SCANS, len(signs))
        null = np.array([_stat(a0 * s[inv], b0, pairs) for s in signs])
        exact_null = True
    else:
        null = np.array([_stat(a0 * rng.choice([-1., 1.], n_scans)[inv], b0, pairs) for _ in range(nnull)])
        exact_null = False
    thr = float(np.percentile(null, 95)); obs = _stat(a0, b0, pairs)
    p_obs = float(np.mean(null >= obs)) if exact_null else float((1 + np.sum(null >= obs)) / (nnull + 1))
    T = t.max()
    rows = []
    for dur in durs:
        for rate in rates:
            for A in amps:
                det = 0
                for _ in range(ninj):
                    s = boxcar_signal(t, rng.uniform(0, T, rng.poisson(rate * T / 3600.0)), dur, A)
                    s -= s.mean()
                    det += _stat(a0 + s, b0 + faraday * s, pairs) > thr
                rows.append(dict(dur_s=dur, rate_h=rate, A=A, frac_detect=det / ninj, obs=obs, thr95=thr,
                                 p_obs=p_obs))
    D = pd.DataFrame(rows)
    a95 = {}
    for (dur, rate), g in D.groupby(["dur_s", "rate_h"]):
        ok = g[g.frac_detect >= 0.95]
        a95[f"dur{dur:g}s_rate{rate:g}h"] = float(ok.A.min()) if len(ok) else None
    # Si los datos SIN inyección ya superan el umbral (p_obs < 0.05), A_95 no es informativo (cualquier
    # amplitud 'se detecta'): se marca para que no se use como cota de sensibilidad.
    return D, dict(obs=obs, thr95=thr, p_obs=p_obs, umbral_superado_sin_inyeccion=bool(obs > thr), A95=a95,
                   nulo_exacto=exact_null, n_scans=n_scans)


def recover_burst(t, a, b, sa, sb, dur_grid=None, step_s=None):
    """Recupera (t0, duración, amplitud) de UNA ráfaga cuadrada por filtro adaptado en cada banda:
    para cada (t0, dur) se ajusta por mínimos cuadrados ponderados y = c + A·box y se maximiza la mejora de chi^2
    de la serie promedio. La amplitud se reporta por banda y como estimador CRUZADO sign·sqrt(|A_hi A_lo|),
    sign(A_hi+A_lo)·sqrt(max(A_hi A_lo, 0)): su esperanza no tiene sesgo
    de ruido positivo (bandas independientes); vale 0 si las bandas discrepan en signo."""
    t = np.asarray(t, float); a = np.asarray(a, float); b = np.asarray(b, float)
    wa, wb = 1 / np.asarray(sa, float) ** 2, 1 / np.asarray(sb, float) ** 2
    y = (wa * a + wb * b) / (wa + wb); wy = wa + wb
    dt = np.median(np.diff(np.sort(t)))
    step = step_s or dt
    if dur_grid is None:
        dur_grid = np.arange(dt, 40 * dt + dt / 2, dt)
    starts = np.arange(t.min(), t.max(), step)

    def fit(x, w, box):
        W, Wb, Wbb = w.sum(), (w * box).sum(), (w * box).sum()
        Wy, Wby = (w * x).sum(), (w * box * x).sum()
        det = W * Wbb - Wb * Wb
        if det <= 0 or Wbb == 0:
            return np.nan, 0.0
        A = (W * Wby - Wb * Wy) / det
        return A, A * A * det / W             # mejora de chi^2 = A^2 * Var_w(box) * sum(w)

    best = (-np.inf, None, None)
    for dur in dur_grid:
        for t0 in starts:
            box = ((t >= t0) & (t < t0 + dur)).astype(float)
            if box.sum() < 1:
                continue
            A, dchi = fit(y, wy, box)
            if dchi > best[0]:
                best = (dchi, t0, dur)
    _, t0, dur = best
    box = ((t >= t0) & (t < t0 + dur)).astype(float)
    Ah, _ = fit(a, wa, box); Al, _ = fit(b, wb, box); Am, dchi = fit(y, wy, box)
    return dict(t0=float(t0), dur=float(dur), A_mean=float(Am), A_hi=float(Ah), A_lo=float(Al),
                A_cross=float(np.sign(Ah + Al) * np.sqrt(max(Ah * Al, 0.0))), dchi2=float(dchi))


def faraday_ratio(f_hi_ghz=229.1, f_lo_ghz=227.1, index=-3.0):
    """Cociente de conversión de Faraday entre sub-bandas, V ∝ nu^index (régimen delgado: index ≈ -3)."""
    return (f_hi_ghz / f_lo_ghz) ** index
