"""Estimadores de V con signo, libres de sesgo de ruido.

Notación: para un registro k (visibilidad de 10 s), a_k = Re(V/I) en la sub-banda hi, b_k en lo.
Modelo:  a_k = s_k + c_k + n_k ,  b_k = s'_k + c'_k + m_k
  s : señal del cielo (v_net de la fuente si la baseline es intra-sitio),
  c : sistemático común a ambas bandas (p.ej. ganancia R/L por estación, D-terms),
  n, m : ruido térmico, de media cero e INDEPENDIENTE entre sub-bandas disjuntas.
Entonces E[a b] = E[(s+c)(s'+c')] : el ruido NO aporta (E[n m] = 0) y no hay que restar ningún sesgo,
a diferencia de Var(a) = Var(s+c) + sigma_n^2 o de |V|, cuyo valor esperado es >0 aunque V=0
(sesgo de Rice). La conversión de Faraday escala (229/227)^-3 ~ 0.974 entre bandas: s' ≈ s.
"""
from __future__ import annotations

import logging
from typing import Any

import numpy as np
import pandas as pd
from numpy.typing import ArrayLike

TAU_EDGES_S = np.array([10, 30, 60, 120, 300, 600, 1200, 2400, 4800, 9600, 19200, 38400], dtype=float)
Z95 = 1.645                                      # cuantil unilateral 95 %
MIN_PAIRS_PER_BIN = 20
EXACT_FLIP_MAX_SCANS = 9
BH_METHODS = ("bonferroni_min", "separate", "min_uncorrected")

log = logging.getLogger("vlbi_pol_audit")

# Escala gravitacional r_g/c = G M / c^3 (masas: Sgr A* 4.0e6 Msun, M87* 6.5e9 Msun; EHT 2019/2022)
_G, _MSUN, _C = 6.67430e-11, 1.98847e30, 2.99792458e8
RG_C_S: dict[str, float] = {"SGRA": _G * 4.0e6 * _MSUN / _C ** 3, "M87": _G * 6.5e9 * _MSUN / _C ** 3}


def signed_ratio(I: ArrayLike, V: ArrayLike, sigma_V: ArrayLike) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Re(V/I), Im(V/I) y sigma_r = sigma_V/|I|. Con SIGNO: E[Re(V/I)] = v si V = v I (sin sesgo de Rice).
    Válido en el régimen |I|/sigma_I >> 1 (el corte de calidad se hace solo en S/N de I)."""
    I_arr = np.asarray(I, complex); V_arr = np.asarray(V, complex)
    q = V_arr / I_arr
    return q.real, q.imag, np.asarray(sigma_V, float) / np.abs(I_arr)


def wmean(x: ArrayLike, s: ArrayLike) -> tuple[float, float, float, int]:
    """Media ponderada 1/s^2, su error, chi^2 respecto a la media y N."""
    x_arr = np.asarray(x, float); s_arr = np.asarray(s, float)
    ok = np.isfinite(x_arr) & np.isfinite(s_arr) & (s_arr > 0)
    x_arr, s_arr = x_arr[ok], s_arr[ok]
    if len(x_arr) == 0:
        return np.nan, np.nan, np.nan, 0
    w = 1 / s_arr ** 2
    m = float(np.sum(w * x_arr) / np.sum(w))
    return m, float(1 / np.sqrt(np.sum(w))), float(np.sum(w * (x_arr - m) ** 2)), len(x_arr)


def wcov(a: ArrayLike, b: ArrayLike, w: ArrayLike) -> float:
    """Covarianza cruzada ponderada (sobre residuos ya centrados)."""
    return float(np.sum(w * a * b) / np.sum(w))


def _center_by_group(x: np.ndarray, w: np.ndarray, g: np.ndarray) -> np.ndarray:
    """Resta la media ponderada por grupo (scan)."""
    s_wx = pd.Series(w * x).groupby(g).transform("sum").to_numpy()
    s_w = pd.Series(w).groupby(g).transform("sum").to_numpy()
    return x - s_wx / s_w


def cross_covariance(
    a: ArrayLike,
    b: ArrayLike,
    sa: ArrayLike,
    sb: ArrayLike,
    scan: ArrayLike,
    regime: str = "intra_scan",
    nperm: int = 2000,
    rng: int | np.random.Generator | None = None,
) -> dict[str, Any] | None:
    """Covarianza cruzada hi x lo, libre de sesgo de ruido, con nulos.

    regime='intra_scan' : residuos respecto de la media ponderada de cada scan (escalas 10 s – ~10 min).
    regime='entre_scans': medias ponderadas por scan respecto de la media del track (~10 min – horas).
    Pesos w = 1/(sigma_a sigma_b). Nulos: (1) permutación de b (destruye la correlación temporal),
    (2) inversión aleatoria de signo por scan en a. Cota 95 %: amp_UL95 = sqrt(max(C_x,0) + 1.645 sd_nulo).
    Devuelve dict o None si hay < 5 grados de libertad."""
    gen = np.random.default_rng(rng)
    a_arr = np.asarray(a, float); b_arr = np.asarray(b, float)
    w = 1 / (np.asarray(sa, float) * np.asarray(sb, float))
    sc = np.asarray(scan)
    if regime == "intra_scan":
        if len(a_arr) - len(np.unique(sc)) < 5:
            return None
        a_arr = _center_by_group(a_arr, w, sc); b_arr = _center_by_group(b_arr, w, sc)
    elif regime == "entre_scans":
        df = pd.DataFrame(dict(wa=w * a_arr, wb=w * b_arr, w=w, sc=sc)).groupby("sc").sum()
        w = df.w.to_numpy(); a_arr = (df.wa / df.w).to_numpy(); b_arr = (df.wb / df.w).to_numpy()
        a_arr = a_arr - np.average(a_arr, weights=w); b_arr = b_arr - np.average(b_arr, weights=w)
        sc = np.arange(len(a_arr))
        if len(a_arr) < 5:
            return None
    else:
        raise ValueError(regime)
    c = wcov(a_arr, b_arr, w)
    perm = np.array([wcov(a_arr, gen.permutation(b_arr), w) for _ in range(nperm)])
    usc, inv = np.unique(sc, return_inverse=True)
    if len(usc) <= EXACT_FLIP_MAX_SCANS:
        log.warning("cross_covariance (%s): N_scan=%d <= %d; espacio nulo de inversión de signo degenerado (2^%d=%d estados)",
                    regime, len(usc), EXACT_FLIP_MAX_SCANS, len(usc), 1 << len(usc))
    flips = np.array([wcov(a_arr * gen.choice([-1, 1], len(usc))[inv], b_arr, w) for _ in range(nperm)])
    sd = perm.std()
    return dict(n=len(a_arr), C_x=c, amp_rms=np.sign(c) * np.sqrt(abs(c)), sd_nulo=sd, z=c / sd if sd > 0 else np.nan,
                p_perm=(1 + np.sum(perm >= c)) / (nperm + 1), p_flip=(1 + np.sum(flips >= c)) / (nperm + 1),
                amp_UL95=np.sqrt(max(c, 0) + Z95 * sd))


def lag_pairs(
    t: ArrayLike,
    tau_edges: ArrayLike = TAU_EDGES_S,
    max_pairs: int | None = None,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Índices (i, j, bin) de todos los pares con |t_j - t_i| en [tau_edges[k], tau_edges[k+1]).
    Memoria O(N^2/2) en int32: con N ~ 2000 registros ocupa ~ 24 MB (aceptable en 2–4 GB de RAM)."""
    t_arr = np.asarray(t, float)
    n = len(t_arr)
    if max_pairs is not None and n * (n - 1) // 2 > max_pairs:
        raise MemoryError(f"{n} registros -> {n*(n-1)//2} pares > max_pairs={max_pairs}")
    i, j = np.triu_indices(n, 1)
    i = i.astype(np.int32); j = j.astype(np.int32)
    kb = (np.digitize(np.abs(t_arr[j] - t_arr[i]), tau_edges) - 1).astype(np.int16)
    ok = (kb >= 0) & (kb < len(tau_edges) - 1)
    return i[ok], j[ok], kb[ok]


def cross_structure_function(
    t: ArrayLike,
    a: ArrayLike,
    b: ArrayLike,
    scan: ArrayLike,
    tau_edges: ArrayLike = TAU_EDGES_S,
    nsim: int = 500,
    rng: int | np.random.Generator | None = None,
    min_pairs: int = MIN_PAIRS_PER_BIN,
    pairs: tuple[np.ndarray, np.ndarray, np.ndarray] | None = None,
) -> pd.DataFrame:
    """Función de estructura cruzada  D_x(tau) = < (a_j - a_i)(b_j - b_i) > / 2  sobre pares en el bin de tau.

    E[D_x] = varianza estructural compartida (cielo + sistemático común) a la escala tau; el ruido térmico,
    independiente entre bandas, no contribuye. Para una señal estacionaria con varianza sigma_s^2 y tau mayor
    que su tiempo de correlación, D_x -> sigma_s^2: sqrt(D_x) es la amplitud rms de delta v_net.
    Nulo: inversión de signo aleatoria por scan de a (nsim realizaciones) -> sd por bin, p unilateral.
    Cota 95 %: amp_UL95 = sqrt(max(D_x,0) + 1.645 sd_nulo). Se descartan bins con < min_pairs pares.
    Se centra a y b (media simple) como en el informe H1'."""
    gen = np.random.default_rng(rng)
    t_arr = np.asarray(t, float); a_arr = np.asarray(a, float); b_arr = np.asarray(b, float)
    a_arr = a_arr - a_arr.mean(); b_arr = b_arr - b_arr.mean()
    i, j, kb = lag_pairs(t_arr, tau_edges) if pairs is None else pairs
    nb = len(tau_edges) - 1
    cnt = np.bincount(kb, None, nb)
    db = b_arr[j] - b_arr[i]
    obs = np.bincount(kb, (a_arr[j] - a_arr[i]) * db, nb) / np.maximum(cnt, 1) / 2
    usc, inv = np.unique(np.asarray(scan), return_inverse=True)
    if len(usc) <= EXACT_FLIP_MAX_SCANS:
        log.warning("cross_structure_function: N_scan=%d <= %d; espacio nulo de inversión de signo degenerado (2^%d=%d estados)",
                    len(usc), EXACT_FLIP_MAX_SCANS, len(usc), 1 << len(usc))
    sims = np.empty((nsim, nb))
    for s in range(nsim):
        af = a_arr * gen.choice([-1.0, 1.0], len(usc))[inv]
        sims[s] = np.bincount(kb, (af[j] - af[i]) * db, nb) / np.maximum(cnt, 1) / 2
    sd = sims.std(0)
    rows = []
    for k in range(nb):
        if cnt[k] < min_pairs:
            continue
        ul = max(obs[k], 0) + Z95 * sd[k]
        rows.append(dict(tau_lo_s=tau_edges[k], tau_hi_s=tau_edges[k + 1], n_pares=int(cnt[k]), Dx=obs[k], sd_nulo=sd[k],
                         p=(1 + np.sum(sims[:, k] >= obs[k])) / (nsim + 1),
                         amp_rms=np.sign(obs[k]) * np.sqrt(abs(obs[k])), amp_UL95=np.sqrt(ul)))
    return pd.DataFrame(rows)


def upper_limit(D: float, e: float, z: float = Z95) -> float:
    """Cota superior unilateral a la amplitud rms: sqrt(max(D,0) + z e). Nunca negativa ni imaginaria.
    Conservadora: no se resta el piso instrumental (para eso ver excess_upper_limit)."""
    return float(np.sqrt(max(D, 0.0) + z * e))


def excess_upper_limit(D: float, e: float, D_ref: float, e_ref: float, z: float = Z95) -> float:
    """Cota a la varianza en exceso sobre una referencia (piso instrumental, p.ej. M87*)."""
    return upper_limit(D - D_ref, np.hypot(e, e_ref), z)


def combine_inverse_variance(df: pd.DataFrame, value: str = "Dx", err: str = "sd_nulo") -> tuple[float, float, int]:
    """Media ponderada 1/err^2 y su error."""
    w = 1 / df[err].to_numpy(float) ** 2
    return float(np.sum(w * df[value]) / np.sum(w)), float(1 / np.sqrt(np.sum(w))), int(len(df))


def bh_fdr(p: ArrayLike) -> np.ndarray:
    """Benjamini–Hochberg (1995, JRSS B 57:289–300, DOI: 10.1111/j.2517-6161.1995.tb02031.x):
    p-valores ajustados (q-values) para controlar la tasa de falsos descubrimientos (FDR)."""
    p_arr = np.asarray(p, float)
    n = len(p_arr)
    if n == 0:
        return p_arr
    o = np.argsort(p_arr)
    adj = np.empty(n)
    cm = 1.0
    for rank, i in enumerate(o[::-1]):
        cm = min(cm, p_arr[i] * n / (n - rank))
        adj[i] = cm
    return adj


def bh_fdr_dual(
    p_perm: ArrayLike,
    p_flip: ArrayLike,
    method: str = "bonferroni_min",
) -> dict[str, np.ndarray]:
    """Ajuste BH-FDR cuando cada prueba tiene dos p-valores nulos dependientes (p_perm y p_flip).

    Justificación estadística: bajo H_0, tomar min(p_perm, p_flip) sin corrección es anti-conservador:
    P(min(p_perm, p_flip) <= alpha) <= min(1, 2*alpha) > alpha (hasta 2x más falsos positivos), lo que
    viola la super-uniformidad requerida por Benjamini & Hochberg (1995, JRSS B 57:289–300,
    DOI: 10.1111/j.2517-6161.1995.tb02031.x; ver también Benjamini & Yekutieli 2001, Ann. Stat. 29:1165,
    DOI: 10.1214/aos/1013699998 para dependencia).

    Métodos:
      * 'bonferroni_min' (defecto, riguroso): p_comb = min(1, 2 * min(p_perm, p_flip)) — válido bajo
        dependencia arbitraria por cota de unión (Bonferroni) — y luego BH-FDR sobre p_comb.
      * 'separate': BH-FDR independiente por familia nula (q_BH_perm, q_BH_flip) y q_BH = max(q_BH_perm,
        q_BH_flip) (prueba intersección-unión: exige significancia frente a ambos nulos).
      * 'min_uncorrected': bh_fdr(min(p_perm, p_flip)) sin corrección (anti-conservador; conservado solo
        para reproducir byte a byte las salidas congeladas de v0.2.2 / H1').
    """
    pp = np.asarray(p_perm, float)
    pf = np.asarray(p_flip, float)
    if method == "bonferroni_min":
        p_comb = np.minimum(1.0, 2.0 * np.minimum(pp, pf))
        return {"q_BH": bh_fdr(p_comb)}
    if method == "separate":
        qp = bh_fdr(pp)
        qf = bh_fdr(pf)
        return {"q_BH_perm": qp, "q_BH_flip": qf, "q_BH": np.maximum(qp, qf)}
    if method == "min_uncorrected":
        log.warning("bh_fdr_dual: método 'min_uncorrected' es anti-conservador; úselo solo para reproducir v0.2.2/H1'")
        return {"q_BH": bh_fdr(np.minimum(pp, pf))}
    raise ValueError(f"bh_method desconocido: {method!r} (esperado uno de {BH_METHODS})")


def summarize_bounds(
    sf_target: pd.DataFrame | None,
    sf_control: pd.DataFrame | None,
    rg_c_s: float,
    tau_max_s: float = 120.0,
) -> tuple[pd.DataFrame, dict[str, Any]]:
    """Resume las cotas en escalas de r_g/c (bins con tau_hi <= tau_max_s, por defecto 10–120 s ≈ 0.5–6 r_g/c):
    combinada (1/sd^2 entre conjuntos), conservadora (máximo por conjunto) y en exceso del control."""
    from scipy.stats import norm
    empty_summary = dict(tau_rango_s=None, UL95_combinada_min=None, UL95_combinada_max=None,
                         UL95_conservadora=None, UL95_por_conjunto_rango=None)
    if sf_target is None or len(sf_target) == 0:
        cols = ["tau_lo_s", "tau_hi_s", "tau_en_rg_c", "D_target", "e_target", "n_target",
                "amp_target_rms", "amp_target_UL95", "amp_UL95_max_por_conjunto", "amp_UL95_min_por_conjunto"]
        return pd.DataFrame(columns=cols), empty_summary
    rows = []
    for (tlo, thi), g in sf_target.groupby(["tau_lo_s", "tau_hi_s"]):
        D, e, n = combine_inverse_variance(g)
        out = dict(tau_lo_s=tlo, tau_hi_s=thi, tau_en_rg_c=np.sqrt(tlo * thi) / rg_c_s, D_target=D, e_target=e, n_target=n,
                   amp_target_rms=np.sign(D) * np.sqrt(abs(D)), amp_target_UL95=upper_limit(D, e),
                   amp_UL95_max_por_conjunto=float(g.amp_UL95.max()), amp_UL95_min_por_conjunto=float(g.amp_UL95.min()))
        h = sf_control[(sf_control.tau_lo_s == tlo)] if sf_control is not None and len(sf_control) else []
        if len(h):
            Dc, ec, nc = combine_inverse_variance(h)
            z = (D - Dc) / np.hypot(e, ec)
            out.update(D_control=Dc, e_control=ec, n_control=nc, amp_control_rms=np.sign(Dc) * np.sqrt(abs(Dc)),
                       z_target_menos_control=z, p_unilateral=float(norm.sf(z)),
                       amp_exceso_UL95=excess_upper_limit(D, e, Dc, ec))
        rows.append(out)
    C = pd.DataFrame(rows)
    if "p_unilateral" in C:
        ok = C.p_unilateral.notna()
        C.loc[ok, "q_BH"] = bh_fdr(C.loc[ok, "p_unilateral"].to_numpy())
    sel = C[C.tau_hi_s <= tau_max_s]
    summary = dict(tau_rango_s=[float(sel.tau_lo_s.min()), float(sel.tau_hi_s.max())] if len(sel) else None,
                   UL95_combinada_min=float(sel.amp_target_UL95.min()) if len(sel) else None,
                   UL95_combinada_max=float(sel.amp_target_UL95.max()) if len(sel) else None,
                   UL95_conservadora=float(sel.amp_UL95_max_por_conjunto.max()) if len(sel) else None,
                   UL95_por_conjunto_rango=[float(sel.amp_UL95_min_por_conjunto.min()), float(sel.amp_UL95_max_por_conjunto.max())]
                   if len(sel) else None)
    return C, summary
