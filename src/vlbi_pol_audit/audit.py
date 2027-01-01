"""Pipeline completo de auditoría (usado por la CLI). Procesa archivo por archivo (memoria acotada)."""
from __future__ import annotations

import json
import logging
import os
import time
from collections.abc import Mapping, Sequence
from typing import Any

import numpy as np
import pandas as pd

from . import diagnostics as dg
from . import estimators as est
from . import io as vio
from . import null_tests as nt

log = logging.getLogger("vlbi_pol_audit")

KEEP = ["file", "source", "doy", "band", "pipeline", "stage", "freq_GHz", "jd", "t_h", "scan", "st1", "st2", "bl",
        "clase", "uvdist", "el1", "el2", "snrI", "r", "ri", "sr"]
KEEP_LINEAR = ["m_lin", "pa1", "pa2"]

DEFAULTS: dict[str, Any] = dict(
    seed=20261128, snr_min=vio.SNRI_MIN_DEFAULT, target="SGRA", control="M87", control_pipelines=["hops"],
    exclude_stage="zbl", nperm=2000, nsim=500, nnull=300, ninj=60, tau_max_s=120.0,
    tau_edges_s=est.TAU_EDGES_S.tolist(), el_min_deg=15.0, snr_drop_frac=0.5, pair_grid_s=vio.PAIR_GRID_S,
    inj_durs_s=[20.0, 60.0], inj_rates_h=[2.0, 10.0], inj_amps=[0.0005, 0.001, 0.002, 0.004, 0.008],
    skip_injection=False, skip_crosscov=False, plots=True, pairing="nearest",
    export_series=False, series_max_per_group=2000, sf_class="intra",
    bh_method="bonferroni_min", diag_leakage=False,
)


SERIES_FILE = "series_hi_lo.csv"
SERIES_COLS = ["source", "doy", "pipeline", "stage", "clase", "bl", "scan", "t_h", "jd", "el1", "el2", "snrI",
               "r", "sr", "r_lo", "sr_lo", "ri", "ri_lo"]


def export_series(M: pd.DataFrame | None, path: str, max_per_group: int = 2000) -> int:
    """Exporta (opcional, --export-series) la serie temporal por visibilidad de los pares hi/lo ya emparejados,
    para visualización (p. ej. vlbi-pol-viewer) sin reprocesar los UVFITS. No altera ningún resultado.

    Columnas: SERIES_COLS (r = Re(V/I) CON SIGNO en hi, r_lo en lo, sr/sr_lo sus incertidumbres 1-sigma,
    t_h = hora UT del registro hi, el1/el2 elevaciones [deg], snrI = S/N de Stokes I en hi).
    Diezmado determinista: si un grupo (source, doy, pipeline, clase) supera max_per_group filas se toma una de
    cada ceil(n/max) en orden temporal (sin azar). max_per_group <= 0 desactiva el diezmado.
    Devuelve el número de filas escritas."""
    cols = [c for c in SERIES_COLS if M is not None and c in M.columns]
    if M is None or len(M) == 0:
        pd.DataFrame(columns=SERIES_COLS).to_csv(path, index=False)
        return 0
    parts = []
    for _, g in M.groupby(["source", "doy", "pipeline", "clase"], observed=True, sort=True):
        g = g.sort_values("jd")
        if max_per_group and max_per_group > 0 and len(g) > max_per_group:
            step = int(np.ceil(len(g) / max_per_group))
            g = g.iloc[::step]
        parts.append(g[cols])
    out = pd.concat(parts, ignore_index=True)
    if "jd" in out:                                   # jd necesita ~1e-8 d (ms): no aplicar %.7g
        out["jd"] = out["jd"].map("{:.8f}".format)
    out.to_csv(path, index=False, float_format="%.7g")
    return int(len(out))


def load_records(
    files: Sequence[str],
    snr_min: float,
    csvs: Sequence[str] = (),
    include_linear: bool = False,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Lee UVFITS (y CSV opcionales), aplica el corte de calidad SOLO sobre S/N_I y concatena."""
    keep_cols = KEEP + (KEEP_LINEAR if include_linear else [])
    parts, stats = [], []
    for f in files:
        df = vio.read_uvfits(f, include_linear=include_linear)
        n0 = len(df)
        df = df[df.snrI > snr_min]
        parts.append(df[[k for k in keep_cols if k in df]].copy())
        stats.append(dict(file=os.path.basename(f), n_vis=n0, n_snrI_ok=len(df),
                          stations=" ".join(sorted(set(df.st1) | set(df.st2))), n_scans=int(df.scan.nunique())))
        log.info("%s: %d vis, %d con S/N_I>%g", os.path.basename(f), n0, len(df), snr_min)
        del df
    for c in csvs:
        df = vio.read_csv_visibilities(c, snr_min)
        parts.append(df[[k for k in keep_cols if k in df]].copy())
        stats.append(dict(file=os.path.basename(c), n_vis=len(df), n_snrI_ok=len(df), stations="", n_scans=int(df.scan.nunique())))
    R = pd.concat(parts, ignore_index=True)
    for c in ("source", "band", "pipeline", "stage", "clase", "bl", "st1", "st2", "file"):
        R[c] = R[c].astype("category")
    return R, pd.DataFrame(stats)


def run(
    files: Sequence[str],
    outdir: str,
    params: Mapping[str, Any],
    csvs: Sequence[str] = (),
) -> dict[str, Any]:
    """Ejecuta la auditoría completa de Stokes V con signo y escribe CSV, figuras y resultados.json."""
    p = {**DEFAULTS, **params}
    os.makedirs(outdir, exist_ok=True)
    figdir = os.path.join(outdir, "figuras"); os.makedirs(figdir, exist_ok=True)
    t0 = time.time()
    tau_edges = np.asarray(p["tau_edges_s"], float)
    include_linear = bool(p.get("diag_leakage", False))
    R, inv = load_records(files, p["snr_min"], csvs, include_linear=include_linear)
    for c in ("source", "band", "pipeline", "stage", "clase", "bl", "st1", "st2", "file"):
        R[c] = R[c].astype(str)
    # load_records guarda el nombre base. Solo se ordena el inventario escrito; el procesamiento no cambia.
    inv.sort_values("file", kind="stable").to_csv(os.path.join(outdir, "inventario.csv"), index=False)
    res: dict[str, Any] = dict(n_registros=int(len(R)))

    # --- diagnósticos
    A, dclass = dg.baseline_class_summary(R)
    A.to_csv(os.path.join(outdir, "medias_por_archivo_clase.csv"), index=False)
    dclass.to_csv(os.path.join(outdir, "diag_intra_vs_larga.csv"), index=False)
    S = dg.scan_means(R)
    S.to_csv(os.path.join(outdir, "medias_por_scan.csv"), index=False)
    E = dg.elevation_correlation(S); E.to_csv(os.path.join(outdir, "diag_elevacion.csv"), index=False)
    Dd, Dt = dg.station_dropouts(R, S)
    Dd.to_csv(os.path.join(outdir, "diag_estaciones_por_scan.csv"), index=False)
    Dt.to_csv(os.path.join(outdir, "diag_estaciones_vs_v.csv"), index=False)
    Rf = dg.artefact_flags(R, p["el_min_deg"], p["snr_drop_frac"])
    art = pd.concat([dg.artefact_association(Rf, "flag_low_el", "intra"), dg.artefact_association(Rf, "flag_snr_drop", "intra")],
                    ignore_index=True)
    art.to_csv(os.path.join(outdir, "diag_artefactos.csv"), index=False)
    res["diagnosticos"] = dict(
        elevacion_q_lt_0p05=f"{int((E.q_BH < 0.05).sum()) if len(E) else 0}/{len(E)}",
        estaciones_q_lt_0p05=f"{int((Dt.q_BH < 0.05).sum()) if len(Dt) else 0}/{len(Dt)}",
        frac_low_el=float(Rf.flag_low_el.mean()), frac_snr_drop=float(Rf.flag_snr_drop.mean()),
        artefactos_q_lt_0p05=f"{int((art.q_BH < 0.05).sum()) if len(art) else 0}/{len(art)}",
        intra_vs_larga_absz_gt3=f"{int((dclass.z.abs() > 3).sum()) if len(dclass) else 0}/{len(dclass)}")
    if include_linear:
        L = dg.leakage_correlation(R, clase=p.get("sf_class", "intra"))
        L.to_csv(os.path.join(outdir, "diag_fuga_pol.csv"), index=False)
        res["diagnosticos"].update(
            fuga_pol_mlin_q_lt_0p05=f"{int((L.q_BH_mlin < 0.05).sum()) if len(L) else 0}/{len(L)}",
            fuga_pol_pa_q_lt_0p05=f"{int((L.q_BH_pa < 0.05).sum()) if len(L) else 0}/{len(L)}",
            fuga_pol_2pa_q_lt_0p05=f"{int((L.q_BH_2pa < 0.05).sum()) if len(L) else 0}/{len(L)}",
        )
    if p["plots"]:
        # Conserva solo las columnas que usa plots.quality_panel (memoria acotada); evita recalcular las marcas.
        Rf = Rf[["clase", "file", "snrI", "flag_low_el", "flag_snr_drop"]]
    else:
        del Rf

    # --- emparejamiento hi/lo
    if p["pairing"] == "legacy_round":
        M = vio.pair_subbands_legacy(R, p["pair_grid_s"])
    else:
        M = vio.pair_subbands(R, p["pair_grid_s"])
    res["n_pares_hi_lo"] = int(len(M))
    if p.get("export_series"):
        n = export_series(M, os.path.join(outdir, SERIES_FILE), p.get("series_max_per_group", 2000))
        res["series_exportadas"] = dict(archivo=SERIES_FILE, n_filas=n, max_por_grupo=p.get("series_max_per_group", 2000))

    # --- covarianza cruzada (intra-scan / entre-scans)
    if not p["skip_crosscov"]:
        rows = []
        for key, g in (M.groupby(["source", "doy", "pipeline", "stage", "clase"]) if len(M) else ()):
            for comp, lab in (("r", "Re(V/I)"), ("ri", "Im(V/I)")):
                for regime in ("intra_scan", "entre_scans"):
                    rng = nt.substream(p["seed"], "crosscov", *key, comp, regime)
                    out = est.cross_covariance(g[comp], g[comp + "_lo"], g.sr, g.sr_lo, g.scan, regime, p["nperm"], rng)
                    if out:
                        rows.append(dict(zip(["source", "doy", "pipeline", "stage", "clase"], key), componente=lab, regimen=regime, **out))
        X = pd.DataFrame(rows)
        if len(X):
            for col, vals in est.bh_fdr_dual(X.p_perm.to_numpy(), X.p_flip.to_numpy(), method=p["bh_method"]).items():
                X[col] = vals
        X.to_csv(os.path.join(outdir, "covarianza_cruzada.csv"), index=False)
        xi = X[X.clase == "intra"] if len(X) else X
        res["covarianza_cruzada"] = dict(n_pruebas=int(len(X)), q_lt_0p05=int((X.q_BH < 0.05).sum()) if len(X) else 0,
                                         mediana_amp_rms_intra={"|".join(map(str, k)): float(v) for k, v in
                                                                xi.groupby(["source", "regimen", "componente"]).amp_rms.median().items()})

    # --- función de estructura cruzada (por defecto intra-sitio; configurable vía --sf-class)
    # Se agrupa por (source, doy, pipeline, stage, bl) para evitar mezclar baselines o etapas con distintos
    # offsets R/L y D-terms dentro de lag_pairs (Hamaker et al. 1996, DOI: 10.1051/aas:1996146).
    sf_class = p.get("sf_class", "intra")
    Mi = M[M.clase == sf_class] if len(M) else M
    if len(Mi) == 0:
        avail = sorted(M.clase.unique().tolist()) if len(M) else []
        log.warning("sin pares hi/lo en clase '%s' para función de estructura e inyección (clases disponibles: %s)",
                    sf_class, avail)
    multi_sf = (
        bool(len(Mi)) and any(len(g[["stage", "bl"]].drop_duplicates()) > 1
                              for _, g in Mi.groupby(["source", "doy", "pipeline"]))
    )
    sf_rows = []
    for (src, doy, pipe, stage, bl), g in (Mi.groupby(["source", "doy", "pipeline", "stage", "bl"]) if len(Mi) else ()):
        g = g.sort_values("jd")
        t = (g.jd.to_numpy() - g.jd.min()) * 86400.0
        pairs = est.lag_pairs(t, tau_edges)
        for comp, lab in (("r", "Re(V/I)"), ("ri", "Im(V/I)")):
            rng = (nt.substream(p["seed"], "sf", src, doy, pipe, stage, bl, comp)
                   if multi_sf else nt.substream(p["seed"], "sf", src, doy, pipe, comp))
            T = est.cross_structure_function(t, g[comp].to_numpy(), g[comp + "_lo"].to_numpy(), g.scan.to_numpy(), tau_edges,
                                             p["nsim"], rng, pairs=pairs)
            if len(T):
                T.insert(0, "componente", lab)
                if multi_sf:
                    T.insert(0, "bl", bl); T.insert(0, "stage", stage)
                T.insert(0, "pipeline", pipe); T.insert(0, "doy", doy); T.insert(0, "source", src)
                sf_rows.append(T)
        del pairs
    SF = pd.concat(sf_rows, ignore_index=True) if sf_rows else pd.DataFrame()
    SF.to_csv(os.path.join(outdir, "funcion_estructura_cruzada.csv"), index=False)

    # --- control de referencia y cotas
    C, summ = nt.reference_control(SF, p["target"], p["control"], tuple(p["control_pipelines"]), tau_max_s=p["tau_max_s"])
    Cim, summ_im = nt.reference_control(SF, p["target"], p["control"], tuple(p["control_pipelines"]), "Im(V/I)", tau_max_s=p["tau_max_s"])
    if len(C):
        C["D_target_Im"] = C.tau_lo_s.map(dict(zip(Cim.tau_lo_s, Cim.D_target))) if len(Cim) else np.nan
    C.to_csv(os.path.join(outdir, "cotas_objetivo_vs_control.csv"), index=False)
    res["cotas"] = summ
    res["cotas"]["control"] = f"{p['control']} ({','.join(p['control_pipelines'])})"
    res["cotas"]["tabla_rg_c"] = (
        C[C.tau_hi_s <= p["tau_max_s"]][
            ["tau_lo_s", "tau_hi_s", "tau_en_rg_c", "amp_target_UL95", "amp_UL95_max_por_conjunto"] +
            [c for c in ("amp_control_rms", "amp_exceso_UL95", "z_target_menos_control", "q_BH") if c in C]
        ].to_dict("records")
        if len(C) else []
    )
    sel = SF[(SF.componente == "Re(V/I)") & (SF.source == p["target"]) & (SF.tau_hi_s <= p["tau_max_s"])] if len(SF) else pd.DataFrame()
    if len(sel) and multi_sf and "bl" in sel.columns:
        res["cotas"]["por_conjunto"] = {
            f"{d}_{pp}_{st}_{bl}": dict(min=float(g.amp_UL95.min()), max=float(g.amp_UL95.max()))
            for (d, pp, st, bl), g in sel.groupby(["doy", "pipeline", "stage", "bl"])
        }
    else:
        res["cotas"]["por_conjunto"] = (
            {f"{d}_{pp}": dict(min=float(g.amp_UL95.min()), max=float(g.amp_UL95.max()))
             for (d, pp), g in sel.groupby(["doy", "pipeline"])}
            if len(sel) else {}
        )

    # --- inyección de ráfagas (agrupada por doy, pipeline, stage, bl; propaga --tau-max)
    DI = pd.DataFrame()
    if not p["skip_injection"]:
        tau_lo = float(tau_edges[0]) if len(tau_edges) else 10.0
        tau_hi = float(p["tau_max_s"])
        if tau_hi <= tau_lo:
            raise ValueError(f"tau_max_s ({tau_hi}) debe ser mayor que tau_edges_s[0] ({tau_lo})")
        inj = []
        a95: dict[str, Any] = {}
        flags: dict[str, bool] = {}
        Mi_tgt = Mi[Mi.source == p["target"]] if len(Mi) else Mi
        multi_inj = (
            bool(len(Mi_tgt)) and any(len(g[["stage", "bl"]].drop_duplicates()) > 1
                                      for _, g in Mi_tgt.groupby(["doy", "pipeline"]))
        )
        for (doy, pipe, stage, bl), g in (Mi_tgt.groupby(["doy", "pipeline", "stage", "bl"]) if len(Mi_tgt) else ()):
            g = g.sort_values("jd")
            t = (g.jd.to_numpy() - g.jd.min()) * 86400.0
            rng = (nt.substream(p["seed"], "inyeccion", doy, pipe, stage, bl)
                   if multi_inj else nt.substream(p["seed"], "inyeccion", doy, pipe))
            D, info = nt.burst_detection(
                t, g.r.to_numpy(), g.r_lo.to_numpy(), g.scan.to_numpy(), rng, p["inj_durs_s"],
                p["inj_rates_h"], p["inj_amps"], p["nnull"], p["ninj"], tau_window=(tau_lo, tau_hi))
            if multi_inj:
                D.insert(0, "bl", bl); D.insert(0, "stage", stage)
            D.insert(0, "pipeline", pipe); D.insert(0, "doy", doy); inj.append(D)
            key_str = f"{doy}_{pipe}_{stage}_{bl}" if multi_inj else f"{doy}_{pipe}"
            a95[key_str] = info["A95"]
            flags[key_str] = info["umbral_superado_sin_inyeccion"]
        if inj:
            DI = pd.concat(inj, ignore_index=True)
            DI.to_csv(os.path.join(outdir, "inyeccion_rafagas.csv"), index=False)
            worst = {}
            informative = {c: v for c, v in a95.items() if not flags[c]}     # solo conjuntos con nulo no superado
            for k in next(iter(a95.values())).keys():
                vals = [v[k] for v in (informative or a95).values()]
                worst[k] = None if any(v is None for v in vals) else max(vals)
            res["inyeccion"] = dict(A95_por_conjunto=a95, umbral_superado_sin_inyeccion=flags, A95_peor_conjunto=worst,
                                    nota="A95_peor_conjunto usa solo conjuntos cuyo estadístico observado no supera ya el umbral")
        else:
            DI = pd.DataFrame(columns=["doy", "pipeline", "dur_s", "rate_h", "A", "frac_detect", "obs", "thr95", "p_obs"])
            DI.to_csv(os.path.join(outdir, "inyeccion_rafagas.csv"), index=False)
            log.warning("inyección de ráfagas omitida: sin pares hi/lo de %s en clase '%s'", p["target"], sf_class)
            res["inyeccion"] = dict(A95_por_conjunto={}, umbral_superado_sin_inyeccion={}, A95_peor_conjunto={},
                                    nota=f"sin pares hi/lo de {p['target']} en clase '{sf_class}' para inyección de ráfagas")

    if p["plots"]:
        from . import plots
        plots.vnet_per_scan(S, os.path.join(figdir, "vnet_por_scan.png"))
        if len(SF) and len(C):
            plots.structure_functions(SF, C, os.path.join(figdir, "sf_cruzada_y_cotas.png"), p["target"],
                                      control=p["control"], control_pipelines=p["control_pipelines"])
        plots.quality_panel(Rf, S, os.path.join(figdir, "calidad.png"))
        if not p["skip_injection"] and len(DI):
            plots.injection_curves(DI, os.path.join(figdir, "inyeccion_rafagas.png"))
    res["tiempo_s"] = round(time.time() - t0, 1)
    with open(os.path.join(outdir, "resultados.json"), "w") as fh:
        json.dump(res, fh, indent=2, ensure_ascii=False, default=_jsonable)
    return res


def _jsonable(o: Any) -> Any:
    if isinstance(o, (np.integer,)):
        return int(o)
    if isinstance(o, (np.floating,)):
        return float(o)
    if isinstance(o, np.ndarray):
        return o.tolist()
    return str(o)
