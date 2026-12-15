#!/usr/bin/env python3
"""
True-Aspect (`aspect='equal'`) & Anti-Aliased Continuous Diffuse-Interface Stokes POM
Publication Figure Suite (Python / Matplotlib exclusive track) for `wide_mm2_and_tips_expansion`.

Generates five 180-mm (7.087-in) 600-dpi multi-panel figures (.svg, .pdf, .png, .tiff)
with mandatory 1.5-pt render-time panel-alignment verification:
  1. wide_fig1_c8_millimeter_1_to_4_mm2_atlas (1.0 mm^2 1:1, 2.0 mm^2 1:2, 4.0 mm^2 1:1)
  2. wide_fig2_c8_fine_200x300_2to3_four_panel_pom (Exact 2:3 200x300 um, dx=0.50 um 4-panel POM & bilayer)
  3. wide_fig3_c8_multiseed_and_process_window (n=3 random seeds + T/U/PS window on 2:3 fine grids)
  4. wide_fig4_tips_pentacene_ps_toluene_twolayer_and_z (TIPS-Pentacene:PS/Toluene 200x300 2:3, 1 mm^2 & TernaryZ)
  5. wide_fig5_five_family_cross_symmetry_shear_and_seed (5-family m=2,4,6 120x40 um 3:1 shear & 64x64 1:1 TIPS seed)
"""

from __future__ import annotations

import json
import sys
from pathlib import Path
from typing import Dict, List

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "common"))

from audit_panel_alignment import require_matplotlib_panel_alignment
from pom_stokes_renderer import add_true_aspect_scale_bar


mpl.rcParams.update(
    {
        "font.family": "sans-serif",
        "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica", "sans-serif"],
        "svg.fonttype": "none",
        "pdf.fonttype": 42,
        "font.size": 6.9,
        "axes.labelsize": 7.2,
        "axes.titlesize": 7.0,
        "xtick.labelsize": 6.3,
        "ytick.labelsize": 6.3,
        "legend.fontsize": 5.8,
        "axes.spines.right": False,
        "axes.spines.top": False,
        "axes.linewidth": 0.8,
        "xtick.major.width": 0.8,
        "ytick.major.width": 0.8,
        "legend.frameon": False,
    }
)

PAL = {
    "blue": "#2B5C8F",
    "teal": "#2F7B68",
    "terra": "#C85A32",
    "gold": "#B5892E",
    "slate": "#555A64",
    "plum": "#6A4C82",
}


def add_panel_label(ax: plt.Axes, letter: str, dx_pt: float = -30.0, dy_pt: float = 8.5) -> None:
    ax.annotate(
        letter,
        xy=(0.0, 1.0),
        xycoords="axes fraction",
        xytext=(dx_pt, dy_pt),
        textcoords="offset points",
        fontsize=9.0,
        fontweight="bold",
        ha="left",
        va="bottom",
        color="#111111",
    )


def save_pub_figure(
    fig: plt.Figure,
    out_stem: Path,
    exclude_axes: List[plt.Axes] | None = None,
    exemptions: List[Dict[str, object]] | None = None,
) -> None:
    out_stem.parent.mkdir(parents=True, exist_ok=True)
    require_matplotlib_panel_alignment(
        fig,
        json_out=str(out_stem) + ".alignment.json",
        overlay_svg=str(out_stem) + ".alignment.svg",
        tolerance_pt=1.5,
        gutter_tolerance_pt=1.5,
        exclude_axes=exclude_axes or [],
        exemptions=exemptions or [],
        strict=True,
    )
    fig.savefig(str(out_stem) + ".svg", bbox_inches="tight")
    fig.savefig(str(out_stem) + ".pdf", bbox_inches="tight")
    fig.savefig(str(out_stem) + ".png", dpi=600, bbox_inches="tight")
    fig.savefig(str(out_stem) + ".tiff", dpi=600, bbox_inches="tight")


def render_fig1_millimeter_atlas(summary: dict, prof_dir: Path, fig_dir: Path) -> None:
    """Figure 1: Millimeter-scale 1.0 mm^2 (1:1), 2.0 mm^2 (1:2), and 4.0 mm^2 (1:1) Two-Layer C8-BTBT:PS Atlas."""
    w_fig = 7.087
    left, right = 0.082, 0.982
    hspace = 0.46
    r_span = 0.5 * (2.0 + hspace)  # 1.23 -> makes 2-row spanning col exact 1:2 portrait!
    wspace = 0.34
    mean_ratio = (1.0 + 1.0 + r_span) / 3.0
    total_units = (1.0 + 1.0 + r_span) + 2.0 * wspace * mean_ratio
    w_sq = w_fig * (right - left) / total_units
    h_row = w_sq
    grid_h = (2.0 + hspace) * h_row
    h_fig = 5.18
    bottom = 0.145
    top = bottom + grid_h / h_fig

    fig = plt.figure(figsize=(7.087, 5.18))
    gs = fig.add_gridspec(
        2, 3, left=left, right=right, bottom=bottom, top=top,
        wspace=wspace, hspace=hspace, width_ratios=[1.0, 1.0, r_span],
    )
    ax_a = fig.add_subplot(gs[0, 0])
    ax_b = fig.add_subplot(gs[0, 1])
    ax_c = fig.add_subplot(gs[:, 2])
    ax_d = fig.add_subplot(gs[1, 0])
    ax_e = fig.add_subplot(gs[1, 1])

    mm = np.load(prof_dir / "groupA_mm2_maps.npz")
    sm = summary["results"]["groupA_c8_millimeter_1_to_4_mm2"]

    s1 = sm["c8_mm2_1x1mm"]
    im_pom = ax_a.imshow(mm["c8_mm2_1x1mm_pom0"], origin="lower", extent=[0, 1000, 0, 1000], aspect="equal", cmap="gray", vmin=0, vmax=1, interpolation="bicubic")
    ax_a.set_title(f"1.0 mm² (1×1 mm, 1:1) POM 0°/90°\nCoated cov = {s1['coated_zone_coverage']*100:.1f}%", pad=4.0, fontsize=6.7)
    add_true_aspect_scale_bar(ax_a, 1000.0, 1000.0, 250.0)
    add_panel_label(ax_a, "a", dx_pt=-28.0)

    s4 = sm["c8_mm2_2x2mm"]
    ax_b.imshow(mm["c8_mm2_2x2mm_pom0"], origin="lower", extent=[0, 2000, 0, 2000], aspect="equal", cmap="gray", vmin=0, vmax=1, interpolation="bicubic")
    ax_b.set_title(f"4.0 mm² (2×2 mm, 1:1) POM 0°/90°\nCoated cov = {s4['coated_zone_coverage']*100:.1f}%", pad=4.0, fontsize=6.7)
    add_true_aspect_scale_bar(ax_b, 2000.0, 2000.0, 500.0)
    add_panel_label(ax_b, "b", dx_pt=-28.0)

    s2 = sm["c8_mm2_1x2mm"]
    ax_c.imshow(mm["c8_mm2_1x2mm_pom0"], origin="lower", extent=[0, 1000, 0, 2000], aspect="equal", cmap="gray", vmin=0, vmax=1, interpolation="bicubic")
    ax_c.set_title(f"2.0 mm² (1×2 mm, 1:2) POM 0°/90°\nCoated cov = {s2['coated_zone_coverage']*100:.1f}%", pad=4.0, fontsize=6.7)
    add_true_aspect_scale_bar(ax_c, 1000.0, 2000.0, 250.0)
    add_panel_label(ax_c, "c", dx_pt=-28.0)

    ax_d.imshow(mm["c8_mm2_2x2mm_pom45"], origin="lower", extent=[0, 2000, 0, 2000], aspect="equal", cmap="gray", vmin=0, vmax=1, interpolation="bicubic")
    ax_d.set_title("4.0 mm² (2×2 mm, 1:1) POM 45°/135°\nComplementary extinction", pad=4.0, fontsize=6.7)
    add_true_aspect_scale_bar(ax_d, 2000.0, 2000.0, 500.0)
    add_panel_label(ax_d, "d", dx_pt=-28.0)

    im_ps = ax_e.imshow(mm["c8_mm2_2x2mm_bot_ps_nm"], origin="lower", extent=[0, 2000, 0, 2000], aspect="equal", cmap="Purples", vmin=0, vmax=7.0, interpolation="bicubic")
    ax_e.set_title(f"4.0 mm² bottom SiO₂ PS layer (nm)\nMean = {s4['mean_bottom_PS_nm']:.2f} nm [PS on BOTTOM]", pad=4.0, fontsize=6.7)
    add_true_aspect_scale_bar(ax_e, 2000.0, 2000.0, 500.0)
    add_panel_label(ax_e, "e", dx_pt=-28.0, dy_pt=8.5)

    for ax, xm, ym in [(ax_a, 1000, 1000), (ax_b, 2000, 2000), (ax_c, 1000, 2000), (ax_d, 2000, 2000), (ax_e, 2000, 2000)]:
        ax.spines["top"].set_visible(True)
        ax.spines["right"].set_visible(True)
        ax.set_xticks([0, xm // 2, xm])
        ax.set_yticks([0, ym // 2, ym])
        ax.set_xlabel("x (μm)")
        ax.set_ylabel("y (μm)")

    cax1 = fig.add_axes([0.10, 0.048, 0.36, 0.018])
    cb1 = fig.colorbar(im_pom, cax=cax1, orientation="horizontal")
    cb1.set_label("Crossed-polarizer POM intensity (0–1)", fontsize=6.2)
    cb1.ax.tick_params(labelsize=5.9)

    cax2 = fig.add_axes([0.56, 0.048, 0.36, 0.018])
    cb2 = fig.colorbar(im_ps, cax=cax2, orientation="horizontal")
    cb2.set_label("Bottom SiO₂-side PS thickness (nm)", fontsize=6.2)
    cb2.ax.tick_params(labelsize=5.9)

    save_pub_figure(
        fig,
        fig_dir / "wide_fig1_c8_millimeter_1_to_4_mm2_atlas",
        exclude_axes=[cax1, cax2],
        exemptions=[{"panels": ["c"], "checks": ["panel-width"], "reason": "true 1:2 physical aspect ratio for 1000x2000 um (2.0 mm2) spanning panel"}],
    )
    plt.close(fig)


def render_fig2_fine_200x300_2to3_pom(summary: dict, prof_dir: Path, fig_dir: Path) -> None:
    """Figure 2: Exact 2:3 Portrait Aspect (`200 x 300 um`, dx = 0.50 um) 4-Panel POM & Bilayer Structure."""
    w_fig = 7.087
    left, right, wspace = 0.115, 0.945, 0.36
    w_col = w_fig * (right - left) / (2.0 + wspace)  # 2.4925 in
    h_row = w_col * (300.0 / 200.0)                  # 3.7387 in -> exact 2:3!
    hspace = 0.25
    grid_h = h_row * (2.0 + hspace)                  # 8.412 in
    h_fig = 9.52
    bottom = 0.080
    top = bottom + grid_h / h_fig

    fig = plt.figure(figsize=(7.087, 9.52))
    gs = fig.add_gridspec(2, 2, left=left, right=right, bottom=bottom, top=top, wspace=wspace, hspace=hspace)
    ax_a = fig.add_subplot(gs[0, 0])
    ax_b = fig.add_subplot(gs[0, 1])
    ax_c = fig.add_subplot(gs[1, 0])
    ax_d = fig.add_subplot(gs[1, 1])

    bm = np.load(prof_dir / "groupB_c8_200x300_maps.npz")
    s1 = summary["results"]["groupB_c8_fine_200x300_multiseed_and_window"]["c8_200x300_seed1"]

    im_pom = ax_a.imshow(bm["c8_200x300_seed1_pom0"], origin="lower", extent=[0, 200, 0, 300], aspect="equal", cmap="gray", vmin=0, vmax=1, interpolation="bicubic")
    ax_a.set_title(f"POM 0°/90° (200 × 300 μm, Exact 2:3)\nΔx = {s1['fv_dx_um']:.2f} μm | Coated cov = {s1['coated_zone_coverage']*100:.1f}%", pad=5.0, fontsize=7.0)
    add_true_aspect_scale_bar(ax_a, 200.0, 300.0, 50.0)
    add_panel_label(ax_a, "a", dy_pt=9.5)

    ax_b.imshow(bm["c8_200x300_seed1_pom45"], origin="lower", extent=[0, 200, 0, 300], aspect="equal", cmap="gray", vmin=0, vmax=1, interpolation="bicubic")
    ax_b.set_title(f"Diagonal POM 45°/135° (Exact 2:3)\nComplementary extinction | S2 = {s1['orientation_S2']:.2f}", pad=5.0, fontsize=7.0)
    add_true_aspect_scale_bar(ax_b, 200.0, 300.0, 50.0)
    add_panel_label(ax_b, "b", dy_pt=9.5)

    im_c8 = ax_c.imshow(bm["c8_200x300_seed1_top_c8_nm"], origin="lower", extent=[0, 200, 0, 300], aspect="equal", cmap="viridis", vmin=0, vmax=16.0, interpolation="bicubic")
    ax_c.set_title(f"Top air-side (001) C8-BTBT (nm)\nMean = {s1['mean_top_solute_nm']:.2f} nm [C8-BTBT on TOP]", pad=5.0, fontsize=7.0)
    add_true_aspect_scale_bar(ax_c, 200.0, 300.0, 50.0)
    add_panel_label(ax_c, "c", dy_pt=9.5)

    im_ps = ax_d.imshow(bm["c8_200x300_seed1_bot_ps_nm"], origin="lower", extent=[0, 200, 0, 300], aspect="equal", cmap="Purples", vmin=0, vmax=7.0, interpolation="bicubic")
    ax_d.set_title(f"Bottom SiO₂-side PS layer (nm)\nMean = {s1['mean_bottom_PS_nm']:.2f} nm [PS on BOTTOM]", pad=5.0, fontsize=7.0)
    add_true_aspect_scale_bar(ax_d, 200.0, 300.0, 50.0)
    add_panel_label(ax_d, "d", dy_pt=9.5)

    for ax in (ax_a, ax_b, ax_c, ax_d):
        ax.spines["top"].set_visible(True)
        ax.spines["right"].set_visible(True)
        ax.set_xticks([0, 100, 200])
        ax.set_yticks([0, 100, 200, 300])
        ax.set_xlabel("Coating direction x (μm)")
        ax.set_ylabel("Transverse y (μm)")

    cax1 = fig.add_axes([0.08, 0.032, 0.25, 0.011])
    cb1 = fig.colorbar(im_pom, cax=cax1, orientation="horizontal")
    cb1.set_label("POM intensity (0–1)", fontsize=6.2)
    cb1.ax.tick_params(labelsize=5.9)

    cax2 = fig.add_axes([0.395, 0.032, 0.25, 0.011])
    cb2 = fig.colorbar(im_c8, cax=cax2, orientation="horizontal")
    cb2.set_label("Top C8-BTBT (nm)", fontsize=6.2)
    cb2.ax.tick_params(labelsize=5.9)

    cax3 = fig.add_axes([0.71, 0.032, 0.25, 0.011])
    cb3 = fig.colorbar(im_ps, cax=cax3, orientation="horizontal")
    cb3.set_label("Bottom PS (nm)", fontsize=6.2)
    cb3.ax.tick_params(labelsize=5.9)

    save_pub_figure(fig, fig_dir / "wide_fig2_c8_fine_200x300_2to3_four_panel_pom", exclude_axes=[cax1, cax2, cax3])
    plt.close(fig)


def render_fig3_multiseed_and_window(summary: dict, prof_dir: Path, fig_dir: Path) -> None:
    """Figure 3: Multi-Seed (n=3) Reproducibility & Process-Window (U, T, PS) on Exact 2:3 200x300 um Fine Grids."""
    w_fig = 7.087
    left, right, wspace = 0.084, 0.982, 0.36
    w_col = w_fig * (right - left) / (4.0 + 3.0 * wspace)  # 1.2528 in
    h_row0 = w_col * 1.50                                   # 1.8792 in -> exact 2:3 portrait!
    h_row1 = 1.56
    h_mean = 0.5 * (h_row0 + h_row1)
    hspace = 0.52
    grid_h = h_row0 + h_row1 + hspace * h_mean
    h_fig = 5.15
    bottom = 0.115
    top = bottom + grid_h / h_fig

    fig = plt.figure(figsize=(7.087, 5.15))
    gs = fig.add_gridspec(
        2, 4, left=left, right=right, bottom=bottom, top=top,
        wspace=wspace, hspace=hspace, height_ratios=[h_row0, h_row1],
    )
    ax_a = fig.add_subplot(gs[0, 0])
    ax_b = fig.add_subplot(gs[0, 1])
    ax_c = fig.add_subplot(gs[0, 2])
    ax_d = fig.add_subplot(gs[0, 3])
    ax_e = fig.add_subplot(gs[1, 0:2])
    ax_f = fig.add_subplot(gs[1, 2:4])

    bm = np.load(prof_dir / "groupB_c8_200x300_maps.npz")
    sb = summary["results"]["groupB_c8_fine_200x300_multiseed_and_window"]
    agg = summary["results"]["groupB_multiseed_aggregate_n3"]

    top_panels = [
        (ax_a, "c8_200x300_U150_slow", "150 μm/s (40 °C)\nWide ribbons", "a"),
        (ax_b, "c8_200x300_seed1", "300 μm/s (40 °C)\nOptimal window", "b"),
        (ax_c, "c8_200x300_U1000_fast", "1,000 μm/s (40 °C)\nGate outrun", "c"),
        (ax_d, "c8_200x300_T25_cold", "300 μm/s (25 °C)\nCold dense nuclei", "d"),
    ]
    for ax, key, ttl, let in top_panels:
        ax.imshow(bm[f"{key}_pom0"], origin="lower", extent=[0, 200, 0, 300], aspect="equal", cmap="gray", vmin=0, vmax=1, interpolation="bicubic")
        ax.spines["top"].set_visible(True)
        ax.spines["right"].set_visible(True)
        ax.set_xticks([0, 100, 200])
        ax.set_yticks([0, 150, 300])
        ax.set_xlabel("x (μm)")
        if let == "a":
            ax.set_ylabel("Transverse y (μm)")
        ax.set_title(ttl, pad=4.0, fontsize=6.4)
        add_true_aspect_scale_bar(ax, 200.0, 300.0, 50.0)
        add_panel_label(ax, let, dx_pt=-28.0, dy_pt=8.5)

    # Panel e: Speed sweep (150, 300 [mean +/- 1 SD, n=3 seeds], 600, 1000 um/s)
    speeds = np.array([150.0, 300.0, 600.0, 1000.0])
    cov_u = np.array([
        sb["c8_200x300_U150_slow"]["coated_zone_coverage"] * 100.0,
        agg["coated_zone_coverage_mean_sd"][0] * 100.0,
        sb["c8_200x300_U600_trans"]["coated_zone_coverage"] * 100.0,
        sb["c8_200x300_U1000_fast"]["coated_zone_coverage"] * 100.0,
    ])
    cov_sd = np.array([0.0, agg["coated_zone_coverage_mean_sd"][1] * 100.0, 0.0, 0.0])
    emb_u = np.array([
        sb["c8_200x300_U150_slow"]["accepted_embryos"],
        np.mean([sb[f"c8_200x300_seed{i}"]["accepted_embryos"] for i in (1, 2, 3)]),
        sb["c8_200x300_U600_trans"]["accepted_embryos"],
        sb["c8_200x300_U1000_fast"]["accepted_embryos"],
    ])
    emb_sd = np.array([
        0.0,
        np.std([sb[f"c8_200x300_seed{i}"]["accepted_embryos"] for i in (1, 2, 3)], ddof=1),
        0.0,
        0.0,
    ])
    ax_e.errorbar(speeds, cov_u, yerr=cov_sd, fmt="-o", color=PAL["teal"], lw=1.6, ms=4.2, capsize=2.5, label="Coated coverage (%, mean ± SD, n = 3)")
    ax_e.errorbar(speeds, np.clip(emb_u / 4.0, 0, 120), yerr=emb_sd / 4.0, fmt="--s", color=PAL["terra"], lw=1.5, ms=4.0, capsize=2.5, label="Accepted nuclei / 4 (count ± SD)")
    ax_e.set_ylim(0.0, 138.0)
    ax_e.set_xlabel("Coating speed U (μm/s)")
    ax_e.set_ylabel("Coverage (%) or scaled nuclei")
    ax_e.set_title("Speed window & 3-seed reproducibility", pad=4.5, fontsize=6.8)
    ax_e.legend(loc="upper left", handlelength=1.2, borderpad=0.06, labelspacing=0.12, fontsize=5.8)
    add_panel_label(ax_e, "e", dx_pt=-28.0)

    # Panel f: Temperature (25, 40 [mean +/- SD], 55 C) & PS loading (3 vs 7 mg/mL)
    conds = ["25 °C\nPS 3", "40 °C\nPS 3 (n=3)", "55 °C\nPS 3", "40 °C\nPS 7 visc"]
    cov_c = [
        sb["c8_200x300_T25_cold"]["coated_zone_coverage"] * 100.0,
        agg["coated_zone_coverage_mean_sd"][0] * 100.0,
        sb["c8_200x300_T55_hot"]["coated_zone_coverage"] * 100.0,
        sb["c8_200x300_PS7_visc"]["coated_zone_coverage"] * 100.0,
    ]
    cov_c_sd = [0.0, agg["coated_zone_coverage_mean_sd"][1] * 100.0, 0.0, 0.0]
    ps_c = [
        sb["c8_200x300_T25_cold"]["mean_bottom_PS_nm"] * 10.0,
        agg["bottom_PS_nm_mean_sd"][0] * 10.0,
        sb["c8_200x300_T55_hot"]["mean_bottom_PS_nm"] * 10.0,
        sb["c8_200x300_PS7_visc"]["mean_bottom_PS_nm"] * 10.0,
    ]
    ps_c_sd = [0.0, agg["bottom_PS_nm_mean_sd"][1] * 10.0, 0.0, 0.0]
    xf = np.arange(len(conds))
    wd = 0.34
    ax_f.bar(xf - 0.5 * wd, cov_c, yerr=cov_c_sd, width=wd, color=PAL["blue"], alpha=0.88, capsize=2.2, label="Coated coverage (%)")
    ax_f.bar(xf + 0.5 * wd, ps_c, yerr=ps_c_sd, width=wd, color=PAL["plum"], alpha=0.86, capsize=2.2, label="Bottom PS × 10 (nm)")
    ax_f.set_xticks(xf)
    ax_f.set_xticklabels(conds, fontsize=5.9)
    ax_f.set_ylim(0.0, 138.0)
    ax_f.set_ylabel("Coverage (%) or 10 × PS (nm)")
    ax_f.set_title("Thermal & PS-loading window (mean ± SD)", pad=4.5, fontsize=6.8)
    ax_f.legend(loc="upper right", handlelength=1.15, borderpad=0.06, labelspacing=0.12, fontsize=5.8)
    add_panel_label(ax_f, "f", dx_pt=-28.0, dy_pt=8.5)

    save_pub_figure(fig, fig_dir / "wide_fig3_c8_multiseed_and_process_window")
    plt.close(fig)


def render_fig4_tips_pentacene_generalization(summary: dict, prof_dir: Path, fig_dir: Path) -> None:
    """Figure 4: TIPS-Pentacene : PS-192k / Toluene Native 2026-10 Generalization (Exact 2:3 & 1:1 Grids + TernaryZ)."""
    w_fig = 7.087
    left, right, wspace = 0.088, 0.982, 0.34
    w_col = w_fig * (right - left) / (3.0 + 2.0 * wspace)  # 1.7222 in
    h_row0 = w_col * 1.50                                   # 2.5833 in -> exact 2:3 for 200x300 um!
    h_row1 = w_col * 1.00                                   # 1.7222 in -> exact 1:1 for 1000x1000 um!
    h_mean = 0.5 * (h_row0 + h_row1)
    hspace = 0.48
    grid_h = h_row0 + h_row1 + hspace * h_mean
    h_fig = 6.28
    bottom = 0.125
    top = bottom + grid_h / h_fig

    fig = plt.figure(figsize=(7.087, 6.28))
    gs = fig.add_gridspec(
        2, 3, left=left, right=right, bottom=bottom, top=top,
        wspace=wspace, hspace=hspace, height_ratios=[1.50, 1.00],
    )
    ax_a = fig.add_subplot(gs[0, 0])
    ax_b = fig.add_subplot(gs[0, 1])
    ax_c = fig.add_subplot(gs[0, 2])
    ax_d = fig.add_subplot(gs[1, 0])
    ax_e = fig.add_subplot(gs[1, 1])
    ax_f = fig.add_subplot(gs[1, 2])

    tm = np.load(prof_dir / "groupC_tips_maps.npz")
    tz = np.load(prof_dir / "tips_ternary_z.npz")
    st_xy = summary["results"]["groupC3_tips_twolayer_xy_and_1mm2"]
    sb_c8 = summary["results"]["groupB_c8_fine_200x300_multiseed_and_window"]

    s_1l = st_xy["tips_200x300_1layer_arrest"]
    im_pom = ax_a.imshow(tm["tips_200x300_1layer_arrest_pom0"], origin="lower", extent=[0, 200, 0, 300], aspect="equal", cmap="gray", vmin=0, vmax=1, interpolation="bicubic")
    ax_a.set_title(f"TIPS:PS 1-layer (200×300, 2:3)\nLateral PS arrest, cov = {s_1l['coated_zone_coverage']*100:.1f}%", pad=4.5, fontsize=6.6)
    add_true_aspect_scale_bar(ax_a, 200.0, 300.0, 50.0)
    add_panel_label(ax_a, "a", dx_pt=-28.0)

    s_opt = st_xy["tips_200x300_2layer_U320_opt"]
    ax_b.imshow(tm["tips_200x300_2layer_U320_opt_pom0"], origin="lower", extent=[0, 200, 0, 300], aspect="equal", cmap="gray", vmin=0, vmax=1, interpolation="bicubic")
    ax_b.set_title(f"TIPS:PS 2-layer 320 μm/s POM (2:3)\nBrickwork ribbons, cov = {s_opt['coated_zone_coverage']*100:.1f}%", pad=4.5, fontsize=6.6)
    add_true_aspect_scale_bar(ax_b, 200.0, 300.0, 50.0)
    add_panel_label(ax_b, "b", dx_pt=-28.0)

    im_ps = ax_c.imshow(tm["tips_200x300_2layer_U320_opt_bot_ps_nm"], origin="lower", extent=[0, 200, 0, 300], aspect="equal", cmap="Purples", vmin=0, vmax=7.0, interpolation="bicubic")
    ax_c.set_title(f"Bottom SiO₂ PS in Toluene (2:3)\nMean = {s_opt['mean_bottom_PS_nm']:.2f} nm [PS on BOTTOM]", pad=4.5, fontsize=6.6)
    add_true_aspect_scale_bar(ax_c, 200.0, 300.0, 50.0)
    add_panel_label(ax_c, "c", dx_pt=-28.0)

    for ax in (ax_a, ax_b, ax_c):
        ax.spines["top"].set_visible(True)
        ax.spines["right"].set_visible(True)
        ax.set_xticks([0, 100, 200])
        ax.set_yticks([0, 150, 300])
        ax.set_xlabel("x (μm)")
        ax.set_ylabel("y (μm)")

    # Panel d: 1.0 mm^2 (1000 x 1000 um, 1:1) TIPS-Pentacene : PS / Toluene wide-domain Two-Layer POM
    s_mm = st_xy["tips_mm2_1x1mm"]
    ax_d.imshow(tm["tips_mm2_1x1mm_pom0"], origin="lower", extent=[0, 1000, 0, 1000], aspect="equal", cmap="gray", vmin=0, vmax=1, interpolation="bicubic")
    ax_d.spines["top"].set_visible(True)
    ax_d.spines["right"].set_visible(True)
    ax_d.set_xticks([0, 500, 1000])
    ax_d.set_yticks([0, 500, 1000])
    ax_d.set_xlabel("x (μm)")
    ax_d.set_ylabel("y (μm)")
    ax_d.set_title(f"TIPS:PS 1.0 mm² (1×1 mm, 1:1)\nCoated cov = {s_mm['coated_zone_coverage']*100:.1f}%", pad=4.5, fontsize=6.6)
    add_true_aspect_scale_bar(ax_d, 1000.0, 1000.0, 250.0)
    add_panel_label(ax_d, "d", dx_pt=-28.0)

    # Panel e: 1D Moving-Z TernaryZ PS-bottom / TIPS-top centroid trajectories in Toluene
    for zkey, lb_t, lb_p, col, ls in [
        ("tips_z_md_OH_PS192k", "TIPS top (≡Si–OH)", "PS-192k bottom", PAL["teal"], "--"),
        ("tips_z_neutral_control", None, "PS (neutral wall)", PAL["slate"], ":"),
        ("tips_z_PS5_inverted", None, "PS-5 (inverted)", PAL["gold"], "-."),
    ]:
        ta = tz[f"{zkey}_time"]
        za = tz[f"{zkey}_z_nm"]
        ha = np.maximum(tz[f"{zkey}_H_nm"], 1e-6)
        ba = tz[f"{zkey}_TIPS"]
        pa = tz[f"{zkey}_PS"]
        zb = (za * ba).sum(axis=1) / np.maximum(ba.sum(axis=1), 1e-12) / ha
        zp = (za * pa).sum(axis=1) / np.maximum(pa.sum(axis=1), 1e-12) / ha
        if lb_t:
            ax_e.plot(ta, zb, "-", color=PAL["teal"], lw=1.7, label=lb_t)
        ax_e.plot(ta, zp, ls, color=PAL["blue"] if zkey == "tips_z_md_OH_PS192k" else col, lw=1.5, label=lb_p)
    ax_e.axhline(0.5, color="#CCCCCC", lw=0.7)
    ax_e.set_ylim(0.0, 1.42)
    ax_e.set_xlabel("Toluene drying time t (s)")
    ax_e.set_ylabel("Centroid <Z> / H(t)")
    ax_e.set_title("TernaryZ PS-bottom / TIPS-top\n(45 °C Toluene, MD w = +1.71 kBT)", pad=4.5, fontsize=6.6)
    ax_e.legend(loc="upper right", handlelength=1.1, borderpad=0.05, labelspacing=0.10, fontsize=5.8)
    add_panel_label(ax_e, "e", dx_pt=-28.0)

    # Panel f: Volatility-shifted speed window comparison (C8-BTBT/CB vs TIPS-Pentacene/Toluene)
    u_c8 = [150.0, 300.0, 1000.0]
    s2_c8 = [sb_c8["c8_200x300_U150_slow"]["orientation_S2"], sb_c8["c8_200x300_seed1"]["orientation_S2"], sb_c8["c8_200x300_U1000_fast"]["orientation_S2"]]
    u_tp = [180.0, 320.0, 1000.0]
    s2_tp = [st_xy["tips_200x300_2layer_U180_slow"]["orientation_S2"], st_xy["tips_200x300_2layer_U320_opt"]["orientation_S2"], st_xy["tips_200x300_2layer_U1000_fast"]["orientation_S2"]]
    ax_f.plot(u_c8, s2_c8, "-o", color=PAL["blue"], lw=1.6, ms=4.2, label="C8-BTBT / CB (40 °C)")
    ax_f.plot(u_tp, s2_tp, "-^", color=PAL["terra"], lw=1.6, ms=4.4, label="TIPS-Pent / TOL (45 °C)")
    ax_f.set_ylim(0.0, max(max(s2_c8), max(s2_tp)) * 1.52)
    ax_f.set_xlabel("Coating speed U (μm/s)")
    ax_f.set_ylabel("Birefringence order S2")
    ax_f.set_title("Toluene volatility window shift\n(320 μm/s brickwork optimum)", pad=4.5, fontsize=6.6)
    ax_f.legend(loc="upper right", handlelength=1.15, borderpad=0.05, labelspacing=0.12, fontsize=5.8)
    add_panel_label(ax_f, "f", dx_pt=-28.0)

    cax1 = fig.add_axes([0.10, 0.040, 0.35, 0.015])
    cb1 = fig.colorbar(im_pom, cax=cax1, orientation="horizontal")
    cb1.set_label("Crossed-polarizer POM intensity (0–1)", fontsize=6.2)
    cb1.ax.tick_params(labelsize=5.9)

    cax2 = fig.add_axes([0.56, 0.040, 0.35, 0.015])
    cb2 = fig.colorbar(im_ps, cax=cax2, orientation="horizontal")
    cb2.set_label("Bottom SiO₂-side PS thickness (nm)", fontsize=6.2)
    cb2.ax.tick_params(labelsize=5.9)

    save_pub_figure(fig, fig_dir / "wide_fig4_tips_pentacene_ps_toluene_twolayer_and_z", exclude_axes=[cax1, cax2])
    plt.close(fig)


def render_fig5_five_family_shear_and_seed(summary: dict, prof_dir: Path, fig_dir: Path) -> None:
    """Figure 5: Five-Family Cross-Symmetry (m=2,4,6) Exact 3:1 (120x40 um, dx=0.40 um) Shear & 1:1 (64x64) TIPS Seed."""
    w_fig = 7.087
    left, right = 0.082, 0.980
    hspace = 0.74
    # Left col: 5 stacked 3:1 strips (h_strip = w_left / 3). Top-right spans 3 rows -> H_top3 = (3 + 2*hspace) * (w_left / 3).
    # For top-right 64x64 um to be an EXACT 1:1 square, w_right = H_top3 = ((3 + 2*hspace)/3) * w_left!
    r_right = (3.0 + 2.0 * hspace) / 3.0  # 1.37333
    wspace = 0.32
    mean_w = 0.5 * (1.0 + r_right)
    w_left = w_fig * (right - left) / (1.0 + r_right + wspace * mean_w)
    h_strip = w_left / 3.0
    grid_h = (5.0 + 4.0 * hspace) * h_strip
    h_fig = 7.22
    bottom = 0.115
    top = bottom + grid_h / h_fig

    fig = plt.figure(figsize=(7.087, 7.22))
    gs = fig.add_gridspec(
        5, 2, left=left, right=right, bottom=bottom, top=top,
        wspace=wspace, hspace=hspace, width_ratios=[1.0, r_right],
    )
    ax_strips = [fig.add_subplot(gs[r, 0]) for r in range(5)]
    ax_seed = fig.add_subplot(gs[0:3, 1])
    ax_quant = fig.add_subplot(gs[3:5, 1])

    sh = np.load(prof_dir / "five_family_shear.npz")
    s_sh = summary["results"]["groupD_five_family_jeffery_shear"]
    ts = np.load(prof_dir / "tips_single_seed.npz")
    s_ts = summary["results"]["groupC2_tips_single_seed"]

    strip_specs = [
        ("shear_tips_toluene_m2", "TIPS-Pent / TOL (m = 2, β = 0.753)", "a", 0.7530),
        ("shear_c8_cb_m2", "C8-BTBT / CB (m = 2, β = 0.680)", "b", 0.6799),
        ("shear_cspbbr3_dmso_m4", "CsPbBr₃ / DMSO (m = 4, β = 0.152)", "c", 0.1515),
        ("shear_mapbi3_dmfdmso_m4", "MAPbI₃ / DMF:DMSO (m = 4, β = 0.138)", "d", 0.1377),
        ("shear_zno_2me_mea_m6", "ZnO / 2-ME+MEA (m = 6, β = 0.120)", "e", 0.1200),
    ]
    im_pom = None
    for idx, (ax, (key, lbl, let, _)) in enumerate(zip(ax_strips, strip_specs)):
        im_pom = ax.imshow(sh[f"{key}_pom0"], origin="lower", extent=[0, 120, 0, 40], aspect="equal", cmap="gray", vmin=0, vmax=1, interpolation="bicubic")
        ax.spines["top"].set_visible(True)
        ax.spines["right"].set_visible(True)
        ax.set_yticks([0, 20, 40])
        ax.set_xticks([0, 60, 120])
        if idx == 4:
            ax.set_xlabel("Coating direction x (μm)")
        ax.set_ylabel("y (μm)")
        ax.set_title(f"{lbl} | Sx = {s_sh[key]['nematic_Sx']:+.2f}", pad=3.2, fontsize=6.4)
        add_true_aspect_scale_bar(ax, 120.0, 40.0, 25.0)
        add_panel_label(ax, let, dx_pt=-26.0, dy_pt=7.5)

    # Panel f: Exact 1:1 square (64 x 64 um, dx = 0.33 um) TIPS-Pentacene single-seed PS expulsion halo
    ps_map = ts["ps_end"]
    eta_map = ts["eta_end"]
    im_ps = ax_seed.imshow(ps_map, origin="lower", extent=[0, 64, 0, 64], aspect="equal", cmap="magma", vmin=0, vmax=max(0.24, float(ps_map.max())), interpolation="bicubic")
    ax_seed.contour(
        np.linspace(0.0, 64.0, eta_map.shape[1]),
        np.linspace(0.0, 64.0, eta_map.shape[0]),
        eta_map, levels=[0.5], colors=["#FFFFFF"], linewidths=1.2,
    )
    ax_seed.spines["top"].set_visible(True)
    ax_seed.spines["right"].set_visible(True)
    ax_seed.set_xlabel("x (μm)", labelpad=1.5)
    ax_seed.set_ylabel("y (μm)")
    ax_seed.set_title(f"TIPS-Pentacene single seed in Toluene (64 × 64 μm, 1:1, Δx = 0.50 μm)\nArea = {s_ts['area_growth_ratio']:.2f}× | TIPS: {s_ts['new_growth_TIPS_before_after'][0]*100:.0f}% → {s_ts['new_growth_TIPS_before_after'][1]*100:.0f}%, PS expelled to {s_ts['new_growth_PS_before_after'][1]*100:.1f}%", pad=4.5, fontsize=6.5)
    add_true_aspect_scale_bar(ax_seed, 64.0, 64.0, 15.0)
    add_panel_label(ax_seed, "f", dx_pt=-26.0, dy_pt=7.5)

    # Panel g: Quantitative 5-family nematic shear order Sx vs MD Jeffery factor beta_Jeffery
    betas = [x[3] for x in strip_specs]
    sxs = [s_sh[x[0]]["nematic_Sx"] for x in strip_specs]
    short_names = ["TIPS (m=2)", "C8-BTBT (m=2)", "CsPbBr₃ (m=4)", "MAPbI₃ (m=4)", "ZnO (m=6)"]
    cols = [PAL["terra"], PAL["teal"], PAL["blue"], PAL["plum"], PAL["gold"]]
    yg = np.arange(len(short_names))
    ax_quant.barh(yg, sxs, height=0.56, color=cols, alpha=0.88)
    ax_quant.axvline(0.0, color="#999999", lw=0.8)
    ax_quant.set_yticks(yg)
    ax_quant.set_yticklabels(short_names, fontsize=6.1)
    ax_quant.invert_yaxis()
    xmin = min(-0.08, min(sxs) * 1.18)
    xmax = max(0.22, max(sxs) * 1.32)
    ax_quant.set_xlim(xmin, xmax)
    ax_quant.set_xlabel("Native 2026-10 Jeffery shear alignment Sx")
    ax_quant.set_title("Anisotropic organic (m = 2) vs isotropic inorganic (m = 4, 6)", pad=3.2, fontsize=6.5)
    add_panel_label(ax_quant, "g", dx_pt=-26.0, dy_pt=7.5)

    cax1 = fig.add_axes([0.085, 0.038, 0.36, 0.015])
    cb1 = fig.colorbar(im_pom, cax=cax1, orientation="horizontal")
    cb1.set_label("3:1 Shear POM 0°/90° intensity (0–1)", fontsize=6.1)
    cb1.ax.tick_params(labelsize=5.9)

    cax2 = fig.add_axes([0.555, 0.038, 0.36, 0.015])
    cb2 = fig.colorbar(im_ps, cax=cax2, orientation="horizontal")
    cb2.set_label("TIPS single-seed PS-192k fraction", fontsize=6.1)
    cb2.ax.tick_params(labelsize=5.9)

    save_pub_figure(
        fig,
        fig_dir / "wide_fig5_five_family_cross_symmetry_shear_and_seed",
        exclude_axes=[cax1, cax2],
        exemptions=[{"panels": ["f", "g"], "checks": ["panel-width"], "reason": "right column width set to 4/3 of left 3:1 strips so 3-row spanning 64x64 um panel f is an exact 1:1 square"}],
    )
    plt.close(fig)


def main() -> None:
    summary = json.loads((HERE / "wide_expansion_summary.json").read_text(encoding="utf-8"))
    prof_dir = HERE / "profiles"
    fig_dir = HERE / "figures"

    render_fig1_millimeter_atlas(summary, prof_dir, fig_dir)
    render_fig2_fine_200x300_2to3_pom(summary, prof_dir, fig_dir)
    render_fig3_multiseed_and_window(summary, prof_dir, fig_dir)
    render_fig4_tips_pentacene_generalization(summary, prof_dir, fig_dir)
    render_fig5_five_family_shear_and_seed(summary, prof_dir, fig_dir)
    print("Successfully rendered all 5 true-aspect (`aspect='equal'`) wide-mm2 & TIPS/5-family expansion figures.", flush=True)


if __name__ == "__main__":
    main()
