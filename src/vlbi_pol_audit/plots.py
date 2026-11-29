"""Paneles diagnósticos (matplotlib, backend Agg). Unidades: % de v_net."""
from __future__ import annotations

import numpy as np

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

from .estimators import RG_C_S  # noqa: E402

plt.rcParams.update({"font.size": 9, "axes.grid": True, "grid.alpha": 0.3, "savefig.dpi": 200, "figure.dpi": 100})


def vnet_per_scan(S, path, clase="intra"):
    g0 = S[S.clase == clase]
    groups = list(g0.groupby(["source", "doy"]))
    n = max(len(groups), 1); nc = min(4, n); nr = int(np.ceil(n / nc))
    fig, axs = plt.subplots(nr, nc, figsize=(4 * nc, 3.3 * nr), sharey=True, squeeze=False)
    for ax, ((src, doy), g) in zip(axs.ravel(), groups):
        for (pipe, band), h in g.groupby(["pipeline", "band"]):
            ax.errorbar(h.t_h, 100 * h.v_re, 100 * h.e_re, fmt="o" if band == "hi" else "s", ms=3, alpha=.8, label=f"{pipe} {band}")
        ax.axhline(0, c="k", lw=.5); ax.set_title(f"{src} día {doy} ({clase})"); ax.set_xlabel("t [h UT]")
    for ax in axs.ravel()[len(groups):]:
        ax.axis("off")
    for ax in axs[:, 0]:
        ax.set_ylabel("Re(V/I) [%]")
    axs[0, 0].legend(fontsize=7)
    fig.suptitle("v_net con signo por scan (no absoluto: piso de calibración R/L)", fontsize=9)
    fig.tight_layout(); fig.savefig(path); plt.close(fig)


def structure_functions(sf, C, path, target="SGRA"):
    fig, axs = plt.subplots(1, 2, figsize=(12, 4.6))
    s = sf[sf.componente == "Re(V/I)"]
    for (src, doy, pipe), g in s.groupby(["source", "doy", "pipeline"]):
        tc = np.sqrt(g.tau_lo_s * g.tau_hi_s)
        axs[0].plot(tc, 100 * g.amp_rms, "o-" if src == target else "x:", ms=3, lw=.8, label=f"{src} {doy} {pipe}")
    axs[0].axhline(0, c="k", lw=.5); axs[0].set_xscale("log")
    axs[0].set_xlabel("τ [s]"); axs[0].set_ylabel("sign(D_x)·sqrt|D_x| [%]"); axs[0].set_title("SF cruzada hi×lo, Re(V/I) intra-sitio")
    axs[0].legend(fontsize=6, ncol=2)
    tc = np.sqrt(C.tau_lo_s * C.tau_hi_s)
    ax = axs[1]
    ax.plot(tc, 100 * C.amp_target_UL95, "o-", label=f"{target}: cota 95 % rms δv_net (combinada)")
    ax.plot(tc, 100 * C.amp_UL95_max_por_conjunto, "v--", label=f"{target}: cota conservadora (peor conjunto)")
    if "amp_control_rms" in C:
        ax.plot(tc, 100 * np.abs(C.amp_control_rms), "s--", label="control (M87* HOPS): |rms compartido|")
        ax.plot(tc, 100 * C.amp_exceso_UL95, "^:", label=f"{target}: cota 95 % exceso sobre control")
    rg = RG_C_S.get(target)
    if rg:
        ax.axvline(rg, c="gray", ls=":"); ax.text(rg * 1.05, 0.02, "r_g/c", fontsize=8)
    ax.set_xscale("log"); ax.set_yscale("log"); ax.set_xlabel("τ [s]"); ax.set_ylabel("amplitud rms de v_net [%]")
    ax.set_title("Cotas a la variabilidad de V/I"); ax.legend(fontsize=7)
    fig.tight_layout(); fig.savefig(path); plt.close(fig)


def injection_curves(D, path):
    keys = list(D.groupby(["doy", "pipeline"]))
    fig, axs = plt.subplots(1, max(len(keys), 1), figsize=(3.6 * max(len(keys), 1), 3.4), sharey=True, squeeze=False)
    for ax, ((doy, pipe), g) in zip(axs.ravel(), keys):
        for (dur, rate), h in g.groupby(["dur_s", "rate_h"]):
            ax.plot(100 * h.A, h.frac_detect, "o-", ms=3, label=f"{dur:g} s, {rate:g}/h")
        ax.axhline(0.95, c="k", ls=":", lw=.7); ax.set_xscale("log"); ax.set_title(f"día {doy} {pipe}")
        ax.set_xlabel("A [% v_net]")
    axs[0, 0].set_ylabel("fracción detectada"); axs[0, 0].legend(fontsize=6)
    fig.tight_layout(); fig.savefig(path); plt.close(fig)


def quality_panel(R, S, path, clase="intra"):
    fig, axs = plt.subplots(1, 3, figsize=(14, 4))
    s = S[S.clase == clase]
    axs[0].scatter(s.el_min, 100 * s.v_re, c=s.doy, s=8, cmap="viridis")
    axs[0].set_xlabel("elevación mínima [°]"); axs[0].set_ylabel("Re(V/I) por scan [%]"); axs[0].set_title("V con signo vs elevación")
    for c, g in R.groupby("clase"):
        axs[1].hist(np.log10(g.snrI.clip(lower=1)), bins=60, histtype="step", label=c)
    axs[1].set_xlabel("log10 S/N_I"); axs[1].set_title("S/N de I por clase de baseline"); axs[1].legend(fontsize=7)
    if "flag_low_el" in R:
        fr = R.groupby("file")[["flag_low_el", "flag_snr_drop"]].mean()
        x = np.arange(len(fr))
        axs[2].bar(x - .2, 100 * fr.flag_low_el, .4, label="baja elevación"); axs[2].bar(x + .2, 100 * fr.flag_snr_drop, .4, label="caída S/N_I")
        axs[2].set_xticks(x); axs[2].set_xticklabels([f[:22] for f in fr.index], rotation=90, fontsize=5)
        axs[2].set_ylabel("% registros marcados"); axs[2].legend(fontsize=7)
    fig.tight_layout(); fig.savefig(path); plt.close(fig)
