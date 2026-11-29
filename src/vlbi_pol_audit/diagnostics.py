"""Auditoría de calidad de V con signo: elevación, pérdida de estaciones, caídas de S/N de I y
separación intra-sitio (corta) vs larga.

Motivación física: una V espuria aparece típicamente (i) a baja elevación (opacidad, errores de apuntado y
de ángulo paraláctico mal corregido -> fuga I->V vía ganancias R/L y D-terms), (ii) cuando una estación entra o
sale (cambia la mezcla de ganancias R/L en el promedio), (iii) cuando cae |I|/sigma_I (decorrelación de fase;
Re(V/I) deja de ser lineal y aparecen colas). En baselines intra-sitio (ALMA–APEX, SMA–JCMT) la fuente no está
resuelta y Re(V/I) = v_net; en baselines largas Re(V/I) mezcla estructura V resuelta y offsets por estación.
"""
from __future__ import annotations

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

from .estimators import bh_fdr, wmean

DATASET_KEY = ["source", "doy", "band", "pipeline", "stage"]


def scan_means(R, comps=("r", "ri")):
    """Media ponderada por (archivo, clase, scan) con elevación mínima, nº de estaciones y S/N_I mediano."""
    nst = R.groupby(["file", "scan"]).apply(lambda g: len(set(g.st1) | set(g.st2)), include_groups=False).rename("n_est")
    rows = []
    for (f, c, s), g in R.groupby(["file", "clase", "scan"]):
        m, e, chi2, n = wmean(g.r, g.sr)
        if n < 3:
            continue
        mi, ei, _, _ = wmean(g.ri, g.sr)
        rows.append(dict(file=f, **{k: g[k].iloc[0] for k in DATASET_KEY}, clase=c, scan=int(s), t_h=float(g.t_h.mean()),
                         n=n, n_est=int(nst.loc[(f, s)]), el_min=float(np.minimum(g.el1, g.el2).mean()),
                         snrI_med=float(g.snrI.median()), v_re=m, e_re=e, v_im=mi, e_im=ei, chi2red_in_scan=chi2 / max(n - 1, 1)))
    return pd.DataFrame(rows)


def elevation_correlation(S, clase="intra"):
    """Spearman de la V con signo por scan vs elevación mínima (por archivo), con BH-FDR."""
    rows = []
    for f, g in S[S.clase == clase].groupby("file"):
        if len(g) < 5 or g.el_min.nunique() < 3:
            continue
        rho, p = spearmanr(g.el_min, g.v_re)
        rows.append(dict(file=f, **{k: g[k].iloc[0] for k in DATASET_KEY}, n_scans=len(g), rho=rho, p=p))
    T = pd.DataFrame(rows)
    if len(T):
        T["q_BH"] = bh_fdr(T.p.to_numpy())
    return T


def station_dropouts(R, S=None, clase="intra"):
    """Por archivo y scan: estaciones presentes, faltantes respecto del conjunto del track, y prueba de si
    la V con signo por scan depende del nº de estaciones activas (Spearman)."""
    rows = []
    for f, g in R.groupby("file"):
        all_st = sorted(set(g.st1) | set(g.st2))
        for s, h in g.groupby("scan"):
            present = set(h.st1) | set(h.st2)
            rows.append(dict(file=f, scan=int(s), t_h=float(h.t_h.mean()), n_est=len(present), n_track=len(all_st),
                             faltan=" ".join(x for x in all_st if x not in present)))
    D = pd.DataFrame(rows)
    T = []
    if S is not None:
        for f, g in S[S.clase == clase].groupby("file"):
            if g.n_est.nunique() < 2 or len(g) < 5:
                continue
            rho, p = spearmanr(g.n_est, g.v_re)
            T.append(dict(file=f, n_scans=len(g), rho=rho, p=p))
    T = pd.DataFrame(T)
    if len(T):
        T["q_BH"] = bh_fdr(T.p.to_numpy())
    return D, T


def artefact_flags(R, el_min_deg=15.0, snr_drop_frac=0.5, scan_window=7):
    """Marca registros sospechosos:
      flag_low_el  : min(el1, el2) < el_min_deg.
      flag_snr_drop: caída de S/N_I en dos niveles, por (archivo, baseline):
        * scan: mediana de S/N_I del scan < snr_drop_frac x mediana móvil de las medianas de los `scan_window`
          scans vecinos (sigue la variación lenta con elevación/|uv|; robusta a caídas de hasta ~scan_window/2 scans);
        * registro: S/N_I < snr_drop_frac x mediana de su propio scan (caídas breves, p.ej. pérdida de fase).
    Devuelve copia de R con ambas columnas booleanas."""
    R = R.copy()
    R["flag_low_el"] = (np.minimum(R.el1, R.el2) < el_min_deg).to_numpy()
    key = ["file", "bl", "scan"]
    sm = R.groupby(key, observed=True)["snrI"].median().rename("snr_scan").reset_index().sort_values(["file", "bl", "scan"])
    sm["snr_ref"] = sm.groupby(["file", "bl"], observed=True)["snr_scan"].transform(
        lambda x: x.rolling(scan_window, center=True, min_periods=1).median())
    sm["scan_drop"] = sm.snr_scan < snr_drop_frac * sm.snr_ref
    J = R[key].merge(sm, on=key, how="left")
    rec_drop = R.snrI.to_numpy() < snr_drop_frac * J.snr_scan.to_numpy()
    R["flag_snr_drop"] = J.scan_drop.to_numpy() | rec_drop
    return R


def artefact_association(R, flag, clase=None):
    """¿Desplaza el artefacto la V con signo? Diferencia de medias ponderadas (marcados - no marcados) por
    archivo, en unidades de su error, inflado por sqrt(chi2_red) (conservador ante dispersión extra)."""
    rows = []
    X = R if clase is None else R[R.clase == clase]
    for f, g in X.groupby("file"):
        a, b = g[g[flag]], g[~g[flag]]
        if len(a) < 5 or len(b) < 5:
            continue
        ma, ea, ca, na = wmean(a.r, a.sr); mb, eb, cb, nb = wmean(b.r, b.sr)
        ea *= np.sqrt(max(ca / max(na - 1, 1), 1)); eb *= np.sqrt(max(cb / max(nb - 1, 1), 1))
        d, e = ma - mb, np.hypot(ea, eb)
        rows.append(dict(file=f, flag=flag, n_flag=na, n_ok=nb, dv=d, e_dv=e, z=d / e))
    T = pd.DataFrame(rows)
    if len(T):
        from scipy.stats import norm
        T["p"] = 2 * norm.sf(np.abs(T.z))
        T["q_BH"] = bh_fdr(T.p.to_numpy())
    return T


def baseline_class_summary(R):
    """V con signo por archivo y clase (intra / corta / larga) y la diferencia intra - larga.
    Una diferencia significativa indica estructura V resuelta u offsets de estación: no se debe promediar
    clases para estimar v_net."""
    rows = []
    for (f, c), g in R.groupby(["file", "clase"]):
        m, e, chi2, n = wmean(g.r, g.sr); mi, _, chi2i, _ = wmean(g.ri, g.sr)
        rows.append(dict(file=f, **{k: g[k].iloc[0] for k in DATASET_KEY}, clase=c, n=n, v_re=m, e_re=e,
                         chi2red_re=chi2 / max(n - 1, 1), v_im=mi, chi2red_im=chi2i / max(n - 1, 1)))
    A = pd.DataFrame(rows)
    piv = A.pivot_table(index="file", columns="clase", values=["v_re", "e_re", "chi2red_re"])
    out = []
    for f in piv.index:
        try:
            d = piv.loc[f, ("v_re", "intra")] - piv.loc[f, ("v_re", "larga")]
            e = np.hypot(piv.loc[f, ("e_re", "intra")] * np.sqrt(max(piv.loc[f, ("chi2red_re", "intra")], 1)),
                         piv.loc[f, ("e_re", "larga")] * np.sqrt(max(piv.loc[f, ("chi2red_re", "larga")], 1)))
            out.append(dict(file=f, dv_intra_menos_larga=d, e=e, z=d / e))
        except KeyError:
            continue
    return A, pd.DataFrame(out)
