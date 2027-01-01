"""Paneles diagnósticos (matplotlib, backend Agg). Unidades: % de v_net."""
from __future__ import annotations

import re
import numpy as np

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.ticker import NullFormatter  # noqa: E402

from .estimators import RG_C_S  # noqa: E402

plt.rcParams.update({"font.size": 9, "axes.grid": True, "grid.alpha": 0.3, "savefig.dpi": 200, "figure.dpi": 100})

_SRC_DISPLAY = {"SGRA": "Sgr A*", "M87": "M87*"}
_CLASS_EN = {"intra": "intra-site", "corta": "short", "larga": "long"}


def _src_label(src: str, lang: str) -> str:
    return _SRC_DISPLAY.get(src, src) if lang == "en" else src


def _short_file_label(fname: str) -> str:
    """Compact, unambiguous label for a UVFITS filename in quality bar charts."""
    m = re.search(r"_(SGRA|M87|[A-Za-z0-9+-]+)_(\d{4})_(\d{3})_(hi|lo)_(casa|hops)", fname, re.I)
    if m:
        src, _yr, doy, band, pipe = m.groups()
        src_u = "SgrA*" if src.upper() == "SGRA" else ("M87*" if src.upper() == "M87" else src)
        return f"{src_u} {int(doy)} {band.lower()} {pipe.lower()}"
    return fname[:24]


def vnet_per_scan(S, path, clase="intra", lang="es"):
    en = (lang == "en")
    g0 = S[S.clase == clase]
    groups = list(g0.groupby(["source", "doy"]))
    n = max(len(groups), 1)
    nc = min(4 if n <= 4 else 3, n)
    nr = int(np.ceil(n / nc))
    fig, axs = plt.subplots(nr, nc, figsize=(4.1 * nc, 3.3 * nr), sharey=True, squeeze=False)
    cls_lbl = _CLASS_EN.get(clase, clase) if en else clase
    handles_map = {}
    for ax, ((src, doy), g) in zip(axs.ravel(), groups):
        for (pipe, band), h in g.groupby(["pipeline", "band"]):
            lbl = f"{pipe} {band}"
            c = ax.errorbar(h.t_h, 100 * h.v_re, 100 * h.e_re, fmt="o" if band == "hi" else "s", ms=3, alpha=0.8, label=lbl)
            handles_map.setdefault(lbl, c)
        ax.axhline(0, c="k", lw=0.5)
        ax.set_title(f"{_src_label(src, lang)} DOY {doy} ({cls_lbl})" if en else f"{src} día {doy} ({clase})")
        ax.set_xlabel("Time [h UT]" if en else "t [h UT]")
    for ax in axs.ravel()[len(groups):]:
        ax.axis("off")
    for ax in axs[:, 0]:
        ax.set_ylabel("Re(V/I) [%]")
    if handles_map:
        axs[0, 0].legend(handles_map.values(), handles_map.keys(), fontsize=7, loc="best")
    fig.suptitle(
        r"Signed $v_{\mathrm{net}}$ per scan (non-absolute: R/L calibration floor)" if en
        else "v_net con signo por scan (no absoluto: piso de calibración R/L)",
        fontsize=10 if en else 9,
    )
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)


def structure_functions(sf, C, path, target="SGRA", lang="es", control="M87", control_pipelines=("hops",)):
    en = (lang == "en")
    t_lbl = _src_label(target, lang)
    fig, axs = plt.subplots(1, 2, figsize=(12.6, 4.8))
    s = sf[sf.componente == "Re(V/I)"]
    for (src, doy, pipe), g in s.groupby(["source", "doy", "pipeline"]):
        tc = np.sqrt(g.tau_lo_s * g.tau_hi_s)
        axs[0].plot(tc, 100 * g.amp_rms, "o-" if src == target else "x:", ms=3, lw=0.9,
                    label=f"{_src_label(src, lang)} {doy} {pipe}")
    axs[0].axhline(0, c="k", lw=0.5)
    axs[0].set_xscale("log")
    axs[0].set_xlabel(r"$\tau$ [s]")
    axs[0].set_ylabel(r"$\mathrm{sign}(D_\times)\sqrt{|D_\times|}$ [%]" if en else "sign(D_x)·sqrt|D_x| [%]")
    axs[0].set_title(r"Cross SF ($\mathrm{hi} \times \mathrm{lo}$), intra-site Re(V/I)" if en
                     else "SF cruzada hi×lo, Re(V/I) intra-sitio")
    axs[0].legend(fontsize=6.5, ncol=2)

    tc = np.sqrt(C.tau_lo_s * C.tau_hi_s)
    ax = axs[1]
    ax.plot(tc, 100 * C.amp_target_UL95, "o-",
            label=(f"{t_lbl}: combined 95% UL (rms $\\delta v_{{\\mathrm{{net}}}}$)" if en
                   else f"{target}: cota 95 % rms δv_net (combinada)"))
    ax.plot(tc, 100 * C.amp_UL95_max_por_conjunto, "v--",
            label=(f"{t_lbl}: conservative 95% UL (worst set)" if en
                   else f"{target}: cota conservadora (peor conjunto)"))
    if "amp_control_rms" in C and C["amp_control_rms"].notna().any():
        pipes = ", ".join(str(x).upper() for x in (control_pipelines or ()))
        c_lbl = " ".join(x for x in (_SRC_DISPLAY.get(control, control), pipes) if x)
        ax.plot(tc, 100 * np.abs(C.amp_control_rms), "s--",
                label=(f"Control ({c_lbl}): |shared rms|" if en
                       else f"control ({c_lbl}): |rms compartido|"))
        ax.plot(tc, 100 * C.amp_exceso_UL95, "^:",
                label=(f"{t_lbl}: 95% UL on excess over control" if en
                       else f"{target}: cota 95 % exceso sobre control"))
    ax.set_xscale("log")
    ax.set_yscale("log")
    rg = RG_C_S.get(target)
    if rg:
        ax.axvline(rg, c="gray", ls=":", lw=1.0)
        xlim = ax.get_xlim()
        if rg > np.sqrt(xlim[0] * xlim[1]):
            ax.text(rg * 0.90, 0.06, r"$r_g/c$", fontsize=8, color="0.35",
                    ha="right", va="bottom", transform=ax.get_xaxis_transform())
        else:
            ax.text(rg * 1.10, 0.06, r"$r_g/c$", fontsize=8, color="0.35",
                    ha="left", va="bottom", transform=ax.get_xaxis_transform())
    ax.set_xlabel(r"$\tau$ [s]")
    ax.set_ylabel(r"RMS amplitude of $v_{\mathrm{net}}$ [%]" if en else "amplitud rms de v_net [%]")
    ax.set_title("Upper limits on Stokes V/I variability" if en else "Cotas a la variabilidad de V/I")
    ax.legend(fontsize=7.5, loc="best")
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)


def injection_curves(D, path, lang="es"):
    en = (lang == "en")
    keys = list(D.groupby(["doy", "pipeline"]))
    n = max(len(keys), 1)
    fig, axs = plt.subplots(1, n, figsize=(3.9 * n, 3.5), sharey=True, squeeze=False)
    ticks = sorted((100 * D["A"]).unique().tolist()) if len(D) else []
    for ax, ((doy, pipe), g) in zip(axs.ravel(), keys):
        for (dur, rate), h in g.groupby(["dur_s", "rate_h"]):
            ax.plot(100 * h.A, h.frac_detect, "o-", ms=3, label=f"{dur:g} s, {rate:g}/h")
        ax.axhline(0.95, c="k", ls=":", lw=0.8)
        ax.set_xscale("log")
        ax.set_ylim(-0.04, 1.06)
        if en and ticks:
            ax.set_xticks(ticks)
            ax.set_xticklabels([f"{t:g}" for t in ticks], fontsize=8)
            ax.xaxis.set_minor_formatter(NullFormatter())
        ax.set_title(f"DOY {doy} ({pipe})" if en else f"día {doy} {pipe}")
        ax.set_xlabel(r"$A$ [% $v_{\mathrm{net}}$]" if en else "A [% v_net]")
    axs[0, 0].set_ylabel("Detection fraction" if en else "fracción detectada")
    axs[0, 0].legend(fontsize=6.5, loc="best")
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)


def quality_panel(R, S, path, clase="intra", lang="es"):
    en = (lang == "en")
    has_flags = "flag_low_el" in R
    n_files = R["file"].nunique() if has_flags else 0
    fig_h = 5.4 if (en and n_files > 10) else 4.2
    fig, axs = plt.subplots(1, 3, figsize=(15.0 if en else 14.0, fig_h),
                            gridspec_kw={"width_ratios": [1.0, 1.0, 1.25]} if en else None)
    s = S[S.clase == clase]
    sc = axs[0].scatter(s.el_min, 100 * s.v_re, c=s.doy, s=10, cmap="viridis")
    axs[0].set_xlabel("Minimum elevation [deg]" if en else "elevación mínima [°]")
    axs[0].set_ylabel("Scan-averaged Re(V/I) [%]" if en else "Re(V/I) por scan [%]")
    axs[0].set_title("Signed V/I vs. elevation" if en else "V con signo vs elevación")
    if en:
        cb = fig.colorbar(sc, ax=axs[0], pad=0.02)
        cb.set_label("DOY", fontsize=8)
        cb.ax.tick_params(labelsize=7)

    for c, g in R.groupby("clase"):
        lbl = _CLASS_EN.get(c, c) if en else c
        axs[1].hist(np.log10(g.snrI.clip(lower=1)), bins=60, histtype="step", lw=1.2, label=lbl)
    axs[1].set_xlabel(r"$\log_{10}(\mathrm{SNR}_I)$" if en else "log10 S/N_I")
    if en:
        axs[1].set_ylabel("Count")
    axs[1].set_title(r"$\mathrm{SNR}_I$ by baseline class" if en else "S/N de I por clase de baseline")
    axs[1].legend(fontsize=7.5)

    if has_flags:
        fr = R.groupby("file")[["flag_low_el", "flag_snr_drop"]].mean()
        y = np.arange(len(fr))
        if en:
            h = 0.38
            axs[2].barh(y - h / 2, 100 * fr.flag_low_el, h, label="Low elevation")
            axs[2].barh(y + h / 2, 100 * fr.flag_snr_drop, h, label=r"$\mathrm{SNR}_I$ drop")
            axs[2].set_yticks(y)
            axs[2].set_yticklabels([_short_file_label(f) for f in fr.index], fontsize=6.5 if len(fr) > 10 else 8)
            axs[2].invert_yaxis()
            axs[2].set_xlabel("Flagged records [%]")
            axs[2].set_title("Flagged records per UVFITS file")
            axs[2].legend(fontsize=7.5, loc="best")
        else:
            axs[2].bar(y - 0.2, 100 * fr.flag_low_el, 0.4, label="baja elevación")
            axs[2].bar(y + 0.2, 100 * fr.flag_snr_drop, 0.4, label="caída S/N_I")
            axs[2].set_xticks(y)
            axs[2].set_xticklabels([f[:22] for f in fr.index], rotation=90, fontsize=5)
            axs[2].set_ylabel("% registros marcados")
            axs[2].legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)
