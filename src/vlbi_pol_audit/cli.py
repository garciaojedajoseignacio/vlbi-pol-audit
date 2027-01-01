"""CLI `vlbi-pol-audit`. Siempre escribe run_metadata.json (también si la corrida falla)."""
from __future__ import annotations

import argparse
import datetime as _dt
import json
import logging
import os
import platform
import socket
import subprocess
import sys
import traceback

from . import __version__
from . import io as vio


def _git_commit():
    here = os.path.dirname(os.path.abspath(__file__))
    try:
        c = subprocess.run(["git", "-C", here, "rev-parse", "HEAD"], capture_output=True, text=True, timeout=5)
        if c.returncode != 0:
            return None
        d = subprocess.run(["git", "-C", here, "status", "--porcelain"], capture_output=True, text=True, timeout=5)
        return dict(commit=c.stdout.strip(), dirty=bool(d.stdout.strip()))
    except Exception:
        return None


def _versions():
    out = {"python": sys.version.split()[0]}
    for m in ("numpy", "scipy", "pandas", "matplotlib"):
        try:
            out[m] = __import__(m).__version__
        except Exception:
            out[m] = None
    return out


def write_metadata(outdir, cmd, params, inputs, status, extra=None):
    meta = dict(paquete="vlbi-pol-audit", version=__version__, git=_git_commit(), comando=cmd,
                fecha=_dt.datetime.now().astimezone().isoformat(timespec="seconds"),
                host=socket.gethostname(), plataforma=platform.platform(), dependencias=_versions(),
                seed=params.get("seed"), parametros=params, entradas=inputs, estado=status)
    if extra:
        meta.update(extra)
    os.makedirs(outdir, exist_ok=True)
    with open(os.path.join(outdir, "run_metadata.json"), "w") as fh:
        json.dump(meta, fh, indent=2, ensure_ascii=False, default=str)


def cmd_audit(a):
    from . import audit
    params = dict(seed=a.seed, snr_min=a.snr_min, target=a.target.upper(), control=a.control.upper(),
                  control_pipelines=a.control_pipelines, exclude_stage=a.exclude_stage or None, nperm=a.nperm, nsim=a.nsim,
                  nnull=a.nnull, ninj=a.ninj, tau_max_s=a.tau_max, el_min_deg=a.el_min, snr_drop_frac=a.snr_drop_frac,
                  skip_injection=a.skip_injection, skip_crosscov=a.skip_crosscov, plots=not a.no_plots,
                  pairing=a.pairing, export_series=a.export_series, series_max_per_group=a.series_max_per_group, sf_class=a.sf_class,
                  bh_method=a.bh_method, diag_leakage=a.diag_leakage)
    inputs, extra = [], {}
    try:
        inv = vio.discover_uvfits(a.data, {params["target"], params["control"]}, params["exclude_stage"])
        inputs = [dict(path=f, sha256=inv.hashes[f], bytes=os.path.getsize(f)) for f in inv.files]
        for c in a.csv or []:
            inputs.append(dict(path=c, sha256=vio.sha256(c), bytes=os.path.getsize(c)))
        extra["duplicados_descartados"] = [dict(descartado=d, conservado=k) for d, k in inv.duplicates]
        if not inputs:
            raise SystemExit(f"no se encontraron UVFITS de {params['target']}/{params['control']} en {a.data}")
        res = audit.run(inv.files, a.out, params, a.csv or [])
        write_metadata(a.out, sys.argv, params, inputs, "ok", extra)
        s = res["cotas"]
        print(json.dumps(dict(salida=os.path.abspath(a.out), n_entradas=len(inputs), cotas=dict(
            tau_rango_s=s["tau_rango_s"], UL95_combinada=[s["UL95_combinada_min"], s["UL95_combinada_max"]],
            UL95_por_conjunto=s["UL95_por_conjunto_rango"], UL95_conservadora=s["UL95_conservadora"]),
            inyeccion=res.get("inyeccion", {}).get("A95_peor_conjunto"), tiempo_s=res["tiempo_s"]), indent=2, default=str))
    except BaseException as e:
        write_metadata(a.out, sys.argv, params, inputs, f"error: {type(e).__name__}: {e}", dict(extra, traceback=traceback.format_exc()))
        raise


def cmd_selftest(a):
    """Autoverificación sintética rápida (sin datos): nulo V=0 y recuperación de una ráfaga."""
    import numpy as np
    from . import estimators as est, null_tests as nt, synthetic as syn
    params = dict(seed=a.seed, n_seeds=a.n_seeds)
    vals = []
    for k in range(a.n_seeds):
        d = syn.make_track(a.seed + k)
        vals.append(est.cross_covariance(d.a, d.b, d.sa, d.sb, d.scan, "intra_scan", nperm=50, rng=k)["C_x"])
    vals = np.array(vals)
    d = syn.make_track(a.seed, n_scans=6)
    s = nt.boxcar_signal(d.t.to_numpy(), [d.t.iloc[40]], 120.0, 0.01)
    r = nt.recover_burst(d.t, d.a + s, d.b + 0.974 * s, d.sa, d.sb)
    out = dict(nulo_media_Cx=float(vals.mean()), nulo_sem=float(vals.std(ddof=1) / np.sqrt(len(vals))),
               nulo_z=float(vals.mean() / (vals.std(ddof=1) / np.sqrt(len(vals)))), rafaga_inyectada=dict(A=0.01, dur=120.0),
               rafaga_recuperada=r)
    os.makedirs(a.out, exist_ok=True)
    with open(os.path.join(a.out, "selftest.json"), "w") as fh:
        json.dump(out, fh, indent=2)
    write_metadata(a.out, sys.argv, params, [], "ok")
    print(json.dumps(out, indent=2))


def main(argv=None):
    ap = argparse.ArgumentParser(prog="vlbi-pol-audit", description="Auditoría de Stokes V con signo (VLBI/EHT).",
                                 epilog="Ejemplos:\n  vlbi-pol-audit selftest --out runs/selftest\n"
                                        "  vlbi-pol-audit -v audit --data 2024-D02-01 2023-D01-01 --out runs/eht2017\n"
                                        "Ayuda de cada subcomando: vlbi-pol-audit audit -h",
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--version", action="version", version=f"vlbi-pol-audit {__version__}")
    ap.add_argument("-v", "--verbose", action="store_true", help="registro detallado (INFO) del progreso")
    sub = ap.add_subparsers(dest="cmd", required=True)
    au = sub.add_parser("audit", help="auditoría completa sobre UVFITS (y/o CSV)")
    au.add_argument("--data", nargs="+", default=[], help="directorios donde buscar *.uvfits (recursivo, deduplicado)")
    au.add_argument("--csv", nargs="*", help="CSV por visibilidad con V con signo (ver README)")
    au.add_argument("--out", required=True, help="carpeta de salida de la corrida (se crea si no existe)")
    au.add_argument("--seed", type=int, default=20261128, help="semilla maestra de todas las pruebas Monte Carlo (def. 20261128)")
    au.add_argument("--target", default="SGRA", help="fuente objetivo según el nombre del UVFITS (def. SGRA)")
    au.add_argument("--control", default="M87", help="fuente de control instrumental (def. M87)")
    au.add_argument("--control-pipelines", nargs="+", default=["hops"], help="pipelines del control (def. hops)")
    au.add_argument("--exclude-stage", default="zbl", help="regex de etapas a excluir ('' para ninguna)")
    au.add_argument("--snr-min", type=float, default=10.0, help="corte de calidad sobre S/N de Stokes I (nunca sobre V; def. 10)")
    au.add_argument("--nperm", type=int, default=2000, help="permutaciones/inversiones del nulo de covarianza cruzada (def. 2000)")
    au.add_argument("--nsim", type=int, default=500, help="realizaciones del nulo de la función de estructura (def. 500)")
    au.add_argument("--nnull", type=int, default=300, help="realizaciones del nulo de ráfagas (def. 300)")
    au.add_argument("--ninj", type=int, default=60, help="inyecciones por amplitud/duración/tasa (def. 60)")
    au.add_argument("--tau-max", type=float, default=120.0, help="tau máx [s] para el resumen en escalas de r_g/c")
    au.add_argument("--el-min", type=float, default=15.0, help="umbral de baja elevación [grados] para diagnósticos (def. 15)")
    au.add_argument("--snr-drop-frac", type=float, default=0.5, help="caída relativa de S/N_I que marca artefacto (def. 0.5)")
    au.add_argument("--skip-injection", action="store_true", help="omitir inyección/recuperación de ráfagas")
    au.add_argument("--skip-crosscov", action="store_true", help="omitir la covarianza cruzada por grupo")
    au.add_argument("--no-plots", action="store_true", help="no generar figuras PNG")
    au.add_argument("--pairing", choices=["nearest", "legacy_round"], default="nearest",
                    help="emparejamiento hi/lo: 'nearest' (recomendado) o 'legacy_round' (reproduce el informe H1')")
    au.add_argument("--sf-class", choices=["intra", "corta", "larga"], default="intra",
                    help="clase de baseline para función de estructura e inyección (def. intra; útil si un calibrador carece de AA-AP)")
    au.add_argument("--export-series", action="store_true",
                    help="exporta además series_hi_lo.csv (Re(V/I) con signo por visibilidad, pares hi/lo) para el visor")
    au.add_argument("--series-max-per-group", type=int, default=2000,
                    help="diezmado determinista de series_hi_lo.csv por (fuente, día, pipeline, clase); 0 = sin diezmar")
    au.add_argument("--bh-method", choices=["bonferroni_min", "separate", "min_uncorrected"], default="bonferroni_min",
                    help="ajuste BH-FDR sobre (p_perm, p_flip): 'bonferroni_min' (def., riguroso), 'separate' (FDR por nulo) o 'min_uncorrected' (legado v0.2.2/H1')")
    au.add_argument("--diag-leakage", action="store_true",
                    help="habilita el diagnóstico opcional de fuga Q,U -> V (correlación con |P|/I y ángulo paraláctico; escribe diag_fuga_pol.csv)")
    au.set_defaults(func=cmd_audit)
    st = sub.add_parser("selftest", help="autoverificación sintética (sin datos)")
    st.add_argument("--out", required=True, help="carpeta de salida (selftest.json + run_metadata.json)")
    st.add_argument("--seed", type=int, default=20261128, help="semilla (def. 20261128)")
    st.add_argument("--n-seeds", type=int, default=200, help="número de pistas sintéticas del nulo V=0 (def. 200)")
    st.set_defaults(func=cmd_selftest)
    a = ap.parse_args(argv)
    logging.basicConfig(level=logging.INFO if a.verbose else logging.WARNING, format="%(asctime)s %(message)s")
    a.func(a)
    return 0


if __name__ == "__main__":
    sys.exit(main())
