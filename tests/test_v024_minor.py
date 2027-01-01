"""Tests de las mejoras menores de 0.2.4: reutilización de marcas, etiquetas de figuras e inventario ordenado."""
from __future__ import annotations

import os
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from matplotlib.figure import Figure

from vlbi_pol_audit import audit, plots
from vlbi_pol_audit import diagnostics as dg
from vlbi_pol_audit import io as vio


def _png(path):
    b = Path(path).read_bytes()
    assert b[:8] == b"\x89PNG\r\n\x1a\n"
    assert b[-8:-4] == b"IEND"
    img = plots.plt.imread(path)
    assert img.ndim == 3 and img.shape[0] > 0 and img.shape[1] > 0


def _data(n_files=24):
    names = []
    for k in range(n_files):
        if k % 4 == 3:
            names.append(f"archivo_csv_sin_formato_{k:02d}.csv")
        else:
            src = ("SGRA", "M87", "3C279")[k % 3]
            names.append(f"SYN_{src}_2017_{95 + k % 7:03d}_{('hi', 'lo')[k % 2]}_{('casa', 'hops')[k % 2]}_netcal.uvfits")
    rows = []
    for k, f in enumerate(names):
        src = ("SGRA", "M87", "3C279")[k % 3]
        for j in range(6):
            rows.append(dict(file=f, source=src, doy=95 + k % 7, pipeline=("casa", "hops")[k % 2],
                             band=("hi", "lo")[(k + j) % 2], clase=("intra", "corta", "larga")[j % 3],
                             t_h=float(j), el_min=20.0 + j * 5, v_re=0.001 * (j - 2), e_re=0.0005,
                             snrI=10.0 + 5 * j + k, flag_low_el=j == 0, flag_snr_drop=j == 5))
    R = pd.DataFrame(rows)
    tau_lo = np.array([10.0, 30.0, 60.0, 120.0])
    sf = []
    for src, pipe in (("SGRA", "casa"), ("M87", "hops"), ("3C279", "aips")):
        for t in tau_lo:
            sf.append(dict(source=src, doy=96, pipeline=pipe, componente="Re(V/I)", tau_lo_s=t, tau_hi_s=t * 2,
                           amp_rms=0.0003))
    C = pd.DataFrame(dict(tau_lo_s=tau_lo, tau_hi_s=tau_lo * 2, amp_target_UL95=[0.0004] * 4,
                          amp_UL95_max_por_conjunto=[0.001] * 4, amp_control_rms=[0.0008] * 4,
                          amp_exceso_UL95=[0.0006] * 4))
    D = pd.DataFrame([dict(doy=96, pipeline=pipe, dur_s=20.0, rate_h=10.0, A=A, frac_detect=f)
                      for pipe in ("casa", "hops") for A, f in ((0.001, 0.2), (0.002, 0.7), (0.004, 1.0))])
    return R, pd.DataFrame(sf), C, D


@pytest.fixture
def captured(monkeypatch):
    """Captura leyendas y etiquetas de r_g/c en el momento de guardar cada figura."""
    out = []
    orig = Figure.savefig

    def save(self, *args, **kwargs):
        out.append([dict(legend=[t.get_text() for t in ax.get_legend().get_texts()] if ax.get_legend() else [],
                         rg=[(t.get_text(), t.get_position()) for t in ax.texts if "r_g" in t.get_text()])
                    for ax in self.axes])
        return orig(self, *args, **kwargs)

    monkeypatch.setattr(Figure, "savefig", save)
    return out


@pytest.mark.parametrize("lang", ["es", "en"])
def test_plots_all_panels_many_files(tmp_path, lang):
    R, sf, C, D = _data(24)
    paths = [tmp_path / f"{k}.png" for k in range(5)]
    plots.vnet_per_scan(R, paths[0], lang=lang)
    plots.structure_functions(sf, C, paths[1], target="SGRA", lang=lang)
    plots.structure_functions(sf, C, paths[2], target="M87", lang=lang)
    plots.injection_curves(D, paths[3], lang=lang)
    plots.quality_panel(R, R, paths[4], lang=lang)
    for p in paths:
        _png(p)


@pytest.mark.filterwarnings("ignore:No artists with labels found:UserWarning")
@pytest.mark.parametrize("lang", ["es", "en"])
def test_plots_empty_and_missing_data(tmp_path, lang):
    R, sf, C, D = _data(2)
    empties = [tmp_path / f"e{k}.png" for k in range(4)]
    plots.vnet_per_scan(R.iloc[:0], empties[0], lang=lang)
    plots.structure_functions(sf.iloc[:0], C.drop(columns=["amp_control_rms", "amp_exceso_UL95"]), empties[1],
                              target="3C279", lang=lang)
    plots.injection_curves(D.iloc[:0], empties[2], lang=lang)
    plots.quality_panel(R.drop(columns=["flag_low_el", "flag_snr_drop"]), R.iloc[:0], empties[3], lang=lang)
    for p in empties:
        _png(p)


@pytest.mark.parametrize("lang,kwargs,expected", [
    ("es", {}, "control (M87* HOPS): |rms compartido|"),
    ("en", {}, "Control (M87* HOPS): |shared rms|"),
    ("es", dict(control="M87", control_pipelines=["hops"]), "control (M87* HOPS): |rms compartido|"),
    ("en", dict(control="SGRA", control_pipelines=["casa", "hops"]), "Control (Sgr A* CASA, HOPS): |shared rms|"),
    ("es", dict(control="3C279", control_pipelines=["aips"]), "control (3C279 AIPS): |rms compartido|"),
])
def test_structure_function_control_label(tmp_path, captured, lang, kwargs, expected):
    _, sf, C, _ = _data(2)
    p = tmp_path / "sf.png"
    plots.structure_functions(sf, C, p, lang=lang, **kwargs)
    assert expected in captured[-1][1]["legend"]
    assert captured[-1][1]["rg"][0][1][1] == pytest.approx(0.06)
    _png(p)


@pytest.fixture
def dataset(tmp_path):
    sys.path.insert(0, str(Path(__file__).parent))
    try:
        from test_audit_synthetic_e2e import write_synthetic_uvfits
    finally:
        sys.path.pop(0)
    root = tmp_path / "data"
    root.mkdir()
    files = []
    for k, (src, pipe) in enumerate((("SGRA", "hops"), ("M87", "hops"), ("M87", "casa"))):
        for j, band in enumerate(("hi", "lo")):
            files.append(write_synthetic_uvfits(root / f"SYN_{src}_2017_096_{band}_{pipe}_netcal.uvfits",
                                                source=src, band=band, pipeline=pipe, seed=10 + 2 * k + j))
    return [str(f) for f in files]


FAST = dict(seed=7, nperm=30, nsim=30, skip_injection=True, plots=True)


def test_audit_reuses_flags_and_passes_control(dataset, tmp_path, monkeypatch, captured):
    calls = []
    orig = dg.artefact_flags

    def spy(R, *args, **kwargs):
        calls.append(1)
        return orig(R, *args, **kwargs)

    monkeypatch.setattr(dg, "artefact_flags", spy)
    seen = {}
    orig_q = plots.quality_panel

    def quality(R, S, path, **kwargs):
        seen["R"] = R.copy()
        return orig_q(R, S, path, **kwargs)

    monkeypatch.setattr(plots, "quality_panel", quality)
    out = tmp_path / "out"
    audit.run(dataset, str(out), dict(FAST, control="M87", control_pipelines=["casa"], el_min_deg=89.0))
    assert len(calls) == 1
    legends = [lbl for fig in captured for ax in fig for lbl in ax["legend"]]
    assert "control (M87* CASA): |rms compartido|" in legends
    assert "control (M87* HOPS): |rms compartido|" not in legends

    R, _ = audit.load_records(dataset, audit.DEFAULTS["snr_min"])
    for c in ("source", "band", "pipeline", "stage", "clase", "bl", "st1", "st2", "file"):
        R[c] = R[c].astype(str)
    expected = orig(R, 89.0, audit.DEFAULTS["snr_drop_frac"])
    got = seen["R"]
    pd.testing.assert_frame_equal(got, expected[list(got.columns)])

    for name in ("vnet_por_scan.png", "sf_cruzada_y_cotas.png", "calidad.png"):
        _png(out / "figuras" / name)

    calls.clear()
    audit.run(dataset, str(tmp_path / "noplots"), dict(FAST, plots=False))
    assert len(calls) == 1


def test_inventory_sorted_by_basename_independent_of_directories(dataset, tmp_path):
    # Distribuye los archivos en subdirectorios cuyo orden invierte el de los nombres base.
    root = tmp_path / "tree"
    ordered = sorted(dataset, key=os.path.basename)
    for k, f in enumerate(ordered):
        d = root / f"dir_{len(ordered) - k:02d}"
        d.mkdir(parents=True)
        shutil.copy(f, d / os.path.basename(f))
    inv = vio.discover_uvfits([str(root)], {"SGRA", "M87"})
    assert [os.path.basename(f) for f in inv.files] != [os.path.basename(f) for f in ordered]

    params = dict(FAST, plots=False)
    a, b = tmp_path / "a", tmp_path / "b"
    audit.run(ordered, str(a), params)
    audit.run(inv.files, str(b), params)
    ia = pd.read_csv(a / "inventario.csv")
    assert ia["file"].tolist() == [os.path.basename(f) for f in ordered]
    assert (a / "inventario.csv").read_bytes() == (b / "inventario.csv").read_bytes()
    assert (a / "cotas_objetivo_vs_control.csv").read_bytes() == (b / "cotas_objetivo_vs_control.csv").read_bytes()
