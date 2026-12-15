#!/usr/bin/env python3
"""
Upgraded True-Aspect (`aspect='equal'`) & Anti-Aliased Continuous Diffuse-Interface Stokes POM
Publication Figure Suite (Python / Matplotlib exclusive track) for `c8_btbt_oct2026_animations_and_ps_separation`.

Every 2D `(x, y)` simulation domain is drawn with `aspect='equal'` so 1 um in x equals 1 um in y
physically on the page, and sub-cell diffuse-interface Stokes tensor reconstruction eliminates
the binary `maximum >= 0.8` staircase teeth while preserving crisp physical grain boundaries.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path
from typing import List

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "common"))

from audit_panel_alignment import require_matplotlib_panel_alignment
from pom_stokes_renderer import (
    add_true_aspect_scale_bar,
    pom_8channel_smooth,
    pom_continuous_smooth,
    smooth_scalar_field,
)


mpl.rcParams.update(
    {
        "font.family": "sans-serif",
        "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica", "sans-serif"],
        "svg.fonttype": "none",
        "pdf.fonttype": 42,
        "font.size": 7.1,
        "axes.labelsize": 7.5,
        "axes.titlesize": 7.3,
        "xtick.labelsize": 6.6,
        "ytick.labelsize": 6.6,
        "legend.fontsize": 6.0,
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


def add_panel_label(ax: plt.Axes, letter: str, dx_pt: float = -34.0, dy_pt: float = 9.0) -> None:
    ax.annotate(
        letter,
        xy=(0.0, 1.0),
        xycoords="axes fraction",
        xytext=(dx_pt, dy_pt),
        textcoords="offset points",
        fontsize=9.2,
        fontweight="bold",
        ha="left",
        va="bottom",
        color="#111111",
    )


def save_pub_figure(fig: plt.Figure, out_stem: Path, exclude_axes: List[plt.Axes] | None = None) -> None:
    out_stem.parent.mkdir(parents=True, exist_ok=True)
    require_matplotlib_panel_alignment(
        fig,
        json_out=str(out_stem) + ".alignment.json",
        overlay_svg=str(out_stem) + ".alignment.svg",
        tolerance_pt=1.5,
        gutter_tolerance_pt=1.5,
        exclude_axes=exclude_axes or [],
        strict=True,
    )
    fig.savefig(str(out_stem) + ".svg", bbox_inches="tight")
    fig.savefig(str(out_stem) + ".pdf", bbox_inches="tight")
    fig.savefig(str(out_stem) + ".png", dpi=600, bbox_inches="tight")
    fig.savefig(str(out_stem) + ".tiff", dpi=600, bbox_inches="tight")


def render_fig1_animations_atlas(summary: dict, prof_dir: Path, fig_dir: Path) -> None:
    """Figure 1: True-aspect (`aspect='equal'`) 1:1 (500x500, 64x64) & 10:3 (100x30) fine-grid atlas."""
    w_fig = 7.087
    left, right, wspace = 0.092, 0.980, 0.30
    w_col = w_fig * (right - left) / (2.0 + wspace)  # 2.7367 in
    h_row0 = w_col * 1.00  # exact 1:1 for 500x500 and 64x64
    h_row1 = w_col * 0.30  # exact 3:10 for 100x30 um
    h_mean = 0.5 * (h_row0 + h_row1)
    hspace = 0.56
    grid_h = h_row0 + h_row1 + hspace * h_mean
    h_fig = 5.38
    bottom = 0.148
    top = bottom + grid_h / h_fig

    fig = plt.figure(figsize=(w_fig, h_fig))
    gs = fig.add_gridspec(
        2, 2, left=left, right=right, bottom=bottom, top=top,
        wspace=wspace, hspace=hspace, height_ratios=[1.0, 0.30],
    )
    ax_a = fig.add_subplot(gs[0, 0])
    ax_b = fig.add_subplot(gs[0, 1])
    ax_c = fig.add_subplot(gs[1, 0])
    ax_d = fig.add_subplot(gs[1, 1])

    # Panel a: 500 x 500 um (1:1 aspect='equal') competitive ribbon POM 0°/90°
    a1 = np.load(prof_dir / "anim1_ribbon_500x500_final.npz")
    s1 = summary["results"]["anim1_wide_ribbon_500x500"]
    pom_a = pom_8channel_smooth(a1["channel"], a1["order"], polarizer_deg=0.0, n_channels=8, upsample=3)
    im_a = ax_a.imshow(pom_a, origin="lower", extent=[0, 500, 0, 500], aspect="equal", cmap="gray", vmin=0, vmax=1, interpolation="bicubic")
    ax_a.spines["top"].set_visible(True)
    ax_a.spines["right"].set_visible(True)
    ax_a.set_xlabel("Coating direction x (μm)")
    ax_a.set_ylabel("Transverse y (μm)")
    ax_a.set_title(f"500 × 500 μm (1:1) ribbon POM (P ∥ x, A ∥ y)\nOrdered = {s1['final_coverage']*100:.1f}%", pad=4.5, fontsize=7.0)
    add_true_aspect_scale_bar(ax_a, 500.0, 500.0, 100.0)
    add_panel_label(ax_a, "a", dy_pt=10.0)

    # Panel b: 64 x 64 um (1:1 aspect='equal') Single-seed PS expulsion halo
    a2 = np.load(prof_dir / "anim2_single_seed_snapshots.npz")
    s2 = summary["results"]["anim2_single_seed_ps_expulsion"]
    ps_end = smooth_scalar_field(a2["ps_end"], upsample=3, sigma_cells=0.35, periodic_y=False)
    eta_end = smooth_scalar_field(a2["eta_end"], upsample=3, sigma_cells=0.35, periodic_y=False)
    im_b = ax_b.imshow(ps_end, origin="lower", extent=[0, 64, 0, 64], aspect="equal", cmap="magma", vmin=0, vmax=max(0.24, float(ps_end.max())), interpolation="bicubic")
    ax_b.contour(
        np.linspace(0.0, 64.0, eta_end.shape[1]),
        np.linspace(0.0, 64.0, eta_end.shape[0]),
        eta_end, levels=[0.5], colors=["#FFFFFF"], linewidths=1.15,
    )
    ax_b.spines["top"].set_visible(True)
    ax_b.spines["right"].set_visible(True)
    ax_b.set_xlabel("x (μm)")
    ax_b.set_ylabel("y (μm)")
    ax_b.set_title(f"64 × 64 μm (1:1) single-seed PS expulsion\nArea growth = {s2['area_growth_ratio']:.2f}×", pad=4.5, fontsize=7.0)
    add_true_aspect_scale_bar(ax_b, 64.0, 64.0, 15.0)
    add_panel_label(ax_b, "b", dy_pt=10.0)

    # Panel c: 100 x 30 um (exact 10:3 aspect='equal', fine dx = 0.40 um!) 3D Jeffery shear POM
    a4 = np.load(prof_dir / "anim4_jeffery_shear_final.npz")
    s4 = summary["results"]["anim4_jeffery_shear_30x100"]["md_flow_Dr61p6"]
    pom_c = a4["md_flow_Dr61p6_pom0_smooth"] if "md_flow_Dr61p6_pom0_smooth" in a4 else a4["md_flow_Dr61p6_pom0"]
    ax_c.imshow(pom_c, origin="lower", extent=[0, 100, 0, 30], aspect="equal", cmap="gray", vmin=0, vmax=1, interpolation="bicubic")
    ax_c.spines["top"].set_visible(True)
    ax_c.spines["right"].set_visible(True)
    ax_c.set_yticks([0, 15, 30])
    ax_c.set_xlabel("Coating direction x (μm)")
    ax_c.set_ylabel("y (μm)")
    ax_c.set_title(f"100 × 30 μm (10:3, Δx = 0.4 μm) Jeffery shear POM\nOrdered = {s4['coverage']*100:.0f}%, Sx = {s4['nematic_Sx']:+.2f}", pad=4.0, fontsize=6.9)
    add_true_aspect_scale_bar(ax_c, 100.0, 30.0, 20.0)
    add_panel_label(ax_c, "c", dy_pt=9.5)

    # Panel d: Quantitative C8 uptake / PS expulsion & 1-layer arrest comparison (horizontal bar chart fitting compact row height cleanly)
    s3 = summary["results"]["anim3_one_layer_ternary_gap10"]
    c8_ba = s2["new_growth_C8_frac_before_after"]
    ps_ba = s2["new_growth_PS_frac_before_after"]
    cats = ["C8 (seed)", "PS (seed)", "1-layer", "Ribbons"]
    v_before = [c8_ba[0] * 100.0, ps_ba[0] * 100.0, 0.0, 0.0]
    v_after = [c8_ba[1] * 100.0, ps_ba[1] * 100.0, s3["final_coverage"] * 100.0, s1["final_coverage"] * 100.0]
    xd = np.arange(len(cats))
    wd = 0.34
    ax_d.bar(xd - 0.5 * wd, v_before, width=wd, color=PAL["slate"], alpha=0.82, label="Initial (%)")
    ax_d.bar(xd + 0.5 * wd, v_after, width=wd, color=PAL["teal"], alpha=0.90, label="Final (%)")
    ax_d.set_xticks(xd)
    ax_d.set_xticklabels(cats, fontsize=6.0)
    ax_d.set_ylim(0.0, 132.0)
    ax_d.set_yticks([0, 50, 100])
    ax_d.set_ylabel("Fraction (%)")
    ax_d.set_title("Mass sorting & 1-layer arrest\n(Native MOOSE + MD)", pad=4.0, fontsize=6.9)
    ax_d.legend(loc="upper left", ncol=2, columnspacing=0.7, handlelength=1.1, borderpad=0.05, fontsize=5.8)
    add_panel_label(ax_d, "d", dy_pt=9.5)

    cax1 = fig.add_axes([0.105, 0.050, 0.355, 0.017])
    cb1 = fig.colorbar(im_a, cax=cax1, orientation="horizontal")
    cb1.set_label("Crossed-polarizer POM intensity (0 extinct – 1 bright)", fontsize=6.3)
    cb1.ax.tick_params(labelsize=6.0)

    cax2 = fig.add_axes([0.585, 0.050, 0.355, 0.017])
    cb2 = fig.colorbar(im_b, cax=cax2, orientation="horizontal")
    cb2.set_label("Single-seed PS-192k volume fraction", fontsize=6.3)
    cb2.ax.tick_params(labelsize=6.0)

    save_pub_figure(fig, fig_dir / "oct_fig1_crystal_growth_animations_atlas", exclude_axes=[cax1, cax2])
    plt.close(fig)


def render_fig2_ternary_z_separation(summary: dict, prof_dir: Path, fig_dir: Path) -> None:
    """Figure 2: 2026-10 1D Moving-Domain Thickness (Z) Phase Separation (PS Bottom / C8-BTBT Top)."""
    fig = plt.figure(figsize=(7.087, 5.35))
    gs = fig.add_gridspec(2, 2, left=0.095, right=0.980, bottom=0.095, top=0.935, wspace=0.33, hspace=0.41)
    axes = [fig.add_subplot(gs[r, c]) for r in range(2) for c in range(2)]

    zd = np.load(prof_dir / "ternary_z_all_cases.npz")
    ts = zd["z_md_OH_PS192k_time"]
    zs = zd["z_md_OH_PS192k_z_nm"]
    c8s = zd["z_md_OH_PS192k_C8"]
    pss = zd["z_md_OH_PS192k_PS"]
    cbs = zd["z_md_OH_PS192k_CB"]
    hs = zd["z_md_OH_PS192k_H_nm"]

    snap_targets = [(0.45, "a"), (1.825, "b"), (float(ts[-1]), "c")]
    for ax, (t_tar, let) in zip(axes[:3], snap_targets):
        k = int(np.argmin(np.abs(ts - t_tar)))
        zk = zs[k]
        hk = float(hs[k])
        ax.plot(c8s[k], zk, "-", color=PAL["teal"], lw=1.8, label="C8-BTBT (top air side)")
        ax.plot(pss[k], zk, "-", color=PAL["terra"], lw=1.8, label="PS-192k (bottom SiO₂)")
        ax.plot(cbs[k], zk, "--", color=PAL["slate"], lw=1.3, label="Chlorobenzene")
        ax.set_xlim(0.0, 1.03)
        ax.set_ylim(0.0, hk * 1.30)
        ax.set_xlabel("Volume fraction")
        ax.set_ylabel("Physical height Z (nm)")
        ax.set_title(f"t = {ts[k]:.2f} s | H = {hk:.1f} nm (≡Si–OH)", pad=6.0)
        ax.legend(loc="upper right", handlelength=1.3, borderpad=0.10, labelspacing=0.15, fontsize=5.9)
        add_panel_label(ax, let)

    ax_d = axes[3]
    for zkey, lbl_c8, lbl_ps, col, ls_ps in (
        ("z_md_OH_PS192k", "C8 centroid (PS-192k ≡Si–OH)", "PS centroid (PS-192k ≡Si–OH)", PAL["teal"], "--"),
        ("z_neutral_control", None, "PS centroid (neutral wall = 0)", PAL["slate"], ":"),
        ("z_md_OH_PS5_inverted", None, "PS-5 centroid (inverted top)", PAL["gold"], "-."),
    ):
        t_arr = zd[f"{zkey}_time"]
        z_arr = zd[f"{zkey}_z_nm"]
        h_arr = np.maximum(zd[f"{zkey}_H_nm"], 1e-6)
        c8_arr = zd[f"{zkey}_C8"]
        ps_arr = zd[f"{zkey}_PS"]
        zc_c8 = (z_arr * c8_arr).sum(axis=1) / np.maximum(c8_arr.sum(axis=1), 1e-12) / h_arr
        zc_ps = (z_arr * ps_arr).sum(axis=1) / np.maximum(ps_arr.sum(axis=1), 1e-12) / h_arr
        if lbl_c8:
            ax_d.plot(t_arr, zc_c8, "-", color=PAL["teal"], lw=1.8, label=lbl_c8)
        ax_d.plot(t_arr, zc_ps, ls_ps, color=PAL["blue"] if zkey == "z_md_OH_PS192k" else col, lw=1.6, label=lbl_ps)

    ax_d.axhline(0.5, color="#CCCCCC", lw=0.7)
    ax_d.set_xlim(0.0, float(ts[-1]))
    ax_d.set_ylim(0.0, 1.36)
    ax_d.set_xlabel("Evaporation & relaxation time t (s)")
    ax_d.set_ylabel("Normalized centroid <Z> / H(t)")
    ax_d.set_title("Dynamic PS-bottom vs C8-top trajectories", pad=6.0)
    ax_d.legend(loc="upper right", handlelength=1.3, borderpad=0.10, labelspacing=0.14, fontsize=5.8)
    add_panel_label(ax_d, "d")

    save_pub_figure(fig, fig_dir / "oct_fig2_ternary_z_ps_bottom_c8_top_separation")
    plt.close(fig)


def _make_exact_7to3_2x2_figure() -> tuple[plt.Figure, list[plt.Axes]]:
    """Create a 2x2 figure whose four subplot rectangles have exact 280:120 (7:3) physical aspect ratio."""
    w_fig = 7.087
    left, right, wspace = 0.088, 0.980, 0.28
    w_col = w_fig * (right - left) / (2.0 + wspace)  # 2.7727 in
    h_row = w_col * (120.0 / 280.0)                  # 1.1883 in -> exact 7:3!
    hspace = 0.56
    grid_h = h_row * (2.0 + hspace)                  # 3.042 in
    h_fig = 4.18
    bottom = 0.185
    top = bottom + grid_h / h_fig
    fig = plt.figure(figsize=(w_fig, h_fig))
    gs = fig.add_gridspec(2, 2, left=left, right=right, bottom=bottom, top=top, wspace=wspace, hspace=hspace)
    axes = [fig.add_subplot(gs[r, c]) for r in range(2) for c in range(2)]
    return fig, axes


def render_fig3_two_layer_ladder(summary: dict, prof_dir: Path, fig_dir: Path) -> None:
    """Figure 3: True 7:3 aspect (`aspect='equal'`) 280x120 um One-Layer vs Two-Layer comparison."""
    fig, (ax_a, ax_b, ax_c, ax_d) = _make_exact_7to3_2x2_figure()

    tl = np.load(prof_dir / "two_layer_all_cases.npz")
    s_tl = summary["results"]["partB2_two_layer_xy_partition"]
    lx, ly = float(tl["lx"]), float(tl["ly"])
    s_1l = s_tl["tl_B_PS3_one_layer"]
    s_2l = s_tl["tl_B2_PS3_MD_twolayer"]
    ps_vmax = 10.0

    pom_1l = tl["tl_B_PS3_one_layer_pom0_smooth"]
    ps_1l = smooth_scalar_field(tl["tl_B_PS3_one_layer_tot_ps_nm"], upsample=3)
    pom_2l = tl["tl_B2_PS3_MD_twolayer_pom0_smooth"]
    ps_2l = smooth_scalar_field(tl["tl_B2_PS3_MD_twolayer_bot_ps_nm"], upsample=3)

    im_pom = ax_a.imshow(pom_1l, origin="lower", extent=[0, lx, 0, ly], aspect="equal", cmap="gray", vmin=0, vmax=1, interpolation="bicubic")
    ax_a.set_title(f"One-layer PS 3 mg/mL POM (280 × 120 μm, 7:3)\nArrested droplets, cov = {s_1l['coverage']*100:.1f}%", pad=4.5, fontsize=6.9)
    add_true_aspect_scale_bar(ax_a, lx, ly, 40.0)
    add_panel_label(ax_a, "a", dy_pt=9.5)

    im_ps = ax_b.imshow(ps_1l, origin="lower", extent=[0, lx, 0, ly], aspect="equal", cmap="Purples", vmin=0, vmax=ps_vmax, interpolation="bicubic")
    ax_b.set_title("One-layer depth-averaged PS (nm)\nLateral PS walls choke crystal growth", pad=4.5, fontsize=6.9)
    add_true_aspect_scale_bar(ax_b, lx, ly, 40.0)
    add_panel_label(ax_b, "b", dy_pt=9.5)

    ax_c.imshow(pom_2l, origin="lower", extent=[0, lx, 0, ly], aspect="equal", cmap="gray", vmin=0, vmax=1, interpolation="bicubic")
    ax_c.set_title(f"Two-layer MD PS-bottom / C8-top POM (7:3)\nSpace-filling ribbons, cov = {s_2l['coverage']*100:.1f}%", pad=4.5, fontsize=6.9)
    add_true_aspect_scale_bar(ax_c, lx, ly, 40.0)
    add_panel_label(ax_c, "c", dy_pt=9.5)

    ps_bot_mean = s_2l["mean_bottom_substrate_PS_nm"]
    ps_part_pct = s_2l["PS_fraction_partitioned_to_bottom_substrate"] * 100.0
    ax_d.imshow(ps_2l, origin="lower", extent=[0, lx, 0, ly], aspect="equal", cmap="Purples", vmin=0, vmax=ps_vmax, interpolation="bicubic")
    ax_d.set_title(f"Bottom SiO₂-side PS layer ≈ after C8 wash\nMean = {ps_bot_mean:.2f} nm ({ps_part_pct:.1f}% PS at bottom)", pad=4.5, fontsize=6.9)
    add_true_aspect_scale_bar(ax_d, lx, ly, 40.0)
    add_panel_label(ax_d, "d", dy_pt=9.5)

    for ax in (ax_a, ax_b, ax_c, ax_d):
        ax.spines["top"].set_visible(True)
        ax.spines["right"].set_visible(True)
        ax.set_yticks([0, 60, 120])
        ax.set_xlabel("Coating direction x (μm)")
        ax.set_ylabel("Transverse y (μm)")

    cax1 = fig.add_axes([0.105, 0.062, 0.355, 0.022])
    cb1 = fig.colorbar(im_pom, cax=cax1, orientation="horizontal")
    cb1.set_label("Crossed-polarizer POM (P ∥ x, A ∥ y)", fontsize=6.4)
    cb1.ax.tick_params(labelsize=6.0)

    cax2 = fig.add_axes([0.585, 0.062, 0.355, 0.022])
    cb2 = fig.colorbar(im_ps, cax=cax2, orientation="horizontal")
    cb2.set_label("Equivalent PS thickness (nm)", fontsize=6.4)
    cb2.ax.tick_params(labelsize=6.0)

    save_pub_figure(fig, fig_dir / "oct_fig3_two_layer_ladder_pom_and_bottom_ps", exclude_axes=[cax1, cax2])
    plt.close(fig)


def render_fig4_four_panel_pom_bilayer(summary: dict, prof_dir: Path, fig_dir: Path) -> None:
    """Figure 4: True 7:3 aspect (`aspect='equal'`) Four-Panel POM (0°/90° & 45°/135°) & Top-C8 / Bottom-PS."""
    fig, (ax_a, ax_b, ax_c, ax_d) = _make_exact_7to3_2x2_figure()

    tl = np.load(prof_dir / "two_layer_all_cases.npz")
    s_2l = summary["results"]["partB2_two_layer_xy_partition"]["tl_B2_PS3_MD_twolayer"]
    lx, ly = float(tl["lx"]), float(tl["ly"])

    pom0 = tl["tl_B2_PS3_MD_twolayer_pom0_smooth"]
    pom45 = tl["tl_B2_PS3_MD_twolayer_pom45_smooth"]
    top_c8 = smooth_scalar_field(tl["tl_B2_PS3_MD_twolayer_top_c8_nm"], upsample=3)
    bot_ps = smooth_scalar_field(tl["tl_B2_PS3_MD_twolayer_bot_ps_nm"], upsample=3)

    im_pom = ax_a.imshow(pom0, origin="lower", extent=[0, lx, 0, ly], aspect="equal", cmap="gray", vmin=0, vmax=1, interpolation="bicubic")
    ax_a.set_title(f"Crossed-polarizer POM 0°/90° (280 × 120 μm, 7:3)\n40 °C, 300 μm/s | cov = {s_2l['coverage']*100:.1f}%", pad=4.5, fontsize=6.9)
    add_true_aspect_scale_bar(ax_a, lx, ly, 40.0)
    add_panel_label(ax_a, "a", dy_pt=9.5)

    ax_b.imshow(pom45, origin="lower", extent=[0, lx, 0, ly], aspect="equal", cmap="gray", vmin=0, vmax=1, interpolation="bicubic")
    ax_b.set_title(f"Diagonal POM 45°/135° (P ∥ 45°, A ∥ 135°)\nComplementary birefringence | S2 = {s_2l['orientation_S2']:.2f}", pad=4.5, fontsize=6.9)
    add_true_aspect_scale_bar(ax_b, lx, ly, 40.0)
    add_panel_label(ax_b, "b", dy_pt=9.5)

    im_c8 = ax_c.imshow(top_c8, origin="lower", extent=[0, lx, 0, ly], aspect="equal", cmap="viridis", vmin=0, vmax=16.0, interpolation="bicubic")
    ax_c.set_title(f"Top air-side (001) C8-BTBT layer (nm)\nMean = {s_2l['mean_total_C8_nm']:.2f} nm [C8-BTBT on TOP]", pad=4.5, fontsize=6.9)
    add_true_aspect_scale_bar(ax_c, lx, ly, 40.0)
    add_panel_label(ax_c, "c", dy_pt=9.5)

    im_ps = ax_d.imshow(bot_ps, origin="lower", extent=[0, lx, 0, ly], aspect="equal", cmap="Purples", vmin=0, vmax=7.0, interpolation="bicubic")
    ax_d.set_title(f"Bottom SiO₂-side PS layer (nm) ≈ C8-washed\nMean = {s_2l['mean_bottom_substrate_PS_nm']:.2f} nm [PS on BOTTOM]", pad=4.5, fontsize=6.9)
    add_true_aspect_scale_bar(ax_d, lx, ly, 40.0)
    add_panel_label(ax_d, "d", dy_pt=9.5)

    for ax in (ax_a, ax_b, ax_c, ax_d):
        ax.spines["top"].set_visible(True)
        ax.spines["right"].set_visible(True)
        ax.set_yticks([0, 60, 120])
        ax.set_xlabel("Coating direction x (μm)")
        ax.set_ylabel("Transverse y (μm)")

    cax1 = fig.add_axes([0.075, 0.062, 0.255, 0.022])
    cb1 = fig.colorbar(im_pom, cax=cax1, orientation="horizontal")
    cb1.set_label("POM intensity (0–1)", fontsize=6.2)
    cb1.ax.tick_params(labelsize=6.0)

    cax2 = fig.add_axes([0.395, 0.062, 0.255, 0.022])
    cb2 = fig.colorbar(im_c8, cax=cax2, orientation="horizontal")
    cb2.set_label("Top C8-BTBT (nm)", fontsize=6.2)
    cb2.ax.tick_params(labelsize=6.0)

    cax3 = fig.add_axes([0.715, 0.062, 0.255, 0.022])
    cb3 = fig.colorbar(im_ps, cax=cax3, orientation="horizontal")
    cb3.set_label("Bottom PS (nm)", fontsize=6.2)
    cb3.ax.tick_params(labelsize=6.0)

    save_pub_figure(fig, fig_dir / "oct_fig4_crossed_polarizer_four_panel_pom", exclude_axes=[cax1, cax2, cax3])
    plt.close(fig)


def render_fig5_front_lag_and_controls(summary: dict, prof_dir: Path, fig_dir: Path) -> None:
    """Figure 5: Front-Tracking Lag, Competitive Grain Elimination & True-Aspect 7:3 POM Regimes."""
    w_fig = 7.087
    left, right, wspace = 0.095, 0.980, 0.30
    w_col = w_fig * (right - left) / (2.0 + wspace)  # 2.7270 in
    h_row1 = w_col * (120.0 / 280.0)                 # 1.1687 in -> exact 7:3 for 280x120 um!
    h_row0 = h_row1 * 1.28                           # 1.4960 in for quantitative line plots
    h_mean = 0.5 * (h_row0 + h_row1)
    hspace = 0.52
    grid_h = h_row0 + h_row1 + hspace * h_mean
    h_fig = 4.46
    bottom = 0.168
    top = bottom + grid_h / h_fig

    fig = plt.figure(figsize=(w_fig, h_fig))
    gs = fig.add_gridspec(
        2, 2, left=left, right=right, bottom=bottom, top=top,
        wspace=wspace, hspace=hspace, height_ratios=[1.28, 1.0],
    )
    ax_a = fig.add_subplot(gs[0, 0])
    ax_b = fig.add_subplot(gs[0, 1])
    ax_c = fig.add_subplot(gs[1, 0])
    ax_d = fig.add_subplot(gs[1, 1])

    tl = np.load(prof_dir / "two_layer_all_cases.npz")
    s_tl = summary["results"]["partB2_two_layer_xy_partition"]
    lx, ly = float(tl["lx"]), float(tl["ly"])

    series_a = [
        ("tl_A0_PS0_noflow", "A0: PS 0, no flow", PAL["slate"], "--"),
        ("tl_A2_PS0_MDflow", "A2: PS 0 + MD flow", PAL["blue"], "-."),
        ("tl_B2_PS3_MD_twolayer", "B2: PS 3 two-layer (MD)", PAL["teal"], "-"),
        ("tl_B2_U1000_fast", "Fast 1,000 μm/s (outrun)", PAL["terra"], ":"),
    ]
    max_lag = 40.0
    for key, lbl, col, ls in series_a:
        fp = s_tl[key]["front_and_elimination"]
        t_a = np.asarray(fp["time_s"], dtype=float)
        g_a = np.asarray(fp["gate_um"], dtype=float)
        f_a = np.asarray(fp["front_um"], dtype=float)
        keep = (t_a <= 0.85) & (f_a > 0.0)
        if np.any(keep):
            lag = np.maximum(0.0, np.minimum(g_a[keep], lx) - f_a[keep])
            max_lag = max(max_lag, float(lag.max()))
            ax_a.plot(t_a[keep], lag, ls=ls, color=col, lw=1.6, label=lbl)
    ax_a.set_ylim(0.0, max_lag * 1.54)
    ax_a.set_xlabel("Coating time t (s)")
    ax_a.set_ylabel("Gate − front lag (μm)")
    ax_a.set_title("Crystal front lag behind drying gate\n(300 vs 1,000 μm/s)", pad=4.5, fontsize=6.9)
    ax_a.legend(loc="upper left", handlelength=1.25, borderpad=0.08, labelspacing=0.12, fontsize=5.8)
    add_panel_label(ax_a, "a", dy_pt=9.5)

    max_gmm = 50.0
    for key, lbl, col, mk in (
        ("tl_A0_PS0_noflow", "A0: PS 0, no flow", PAL["slate"], "s"),
        ("tl_A2_PS0_MDflow", "A2: PS 0 + MD flow", PAL["blue"], "^"),
        ("tl_B2_PS3_MD_twolayer", "B2: PS 3 two-layer (MD)", PAL["teal"], "o"),
        ("tl_B2_U1000_fast", "Fast 1,000 μm/s mosaic", PAL["terra"], "d"),
    ):
        fp = s_tl[key]["front_and_elimination"]
        xp = np.asarray(fp["x_probes_um"], dtype=float)
        gm = np.asarray(fp["grains_per_mm_width"], dtype=float)
        max_gmm = max(max_gmm, float(gm.max()))
        ax_b.plot(xp, gm, marker=mk, ls="-", color=col, lw=1.5, ms=3.8, label=lbl)
    ax_b.set_xlim(5.0, 265.0)
    ax_b.set_ylim(0.0, max_gmm * 1.54)
    ax_b.set_xlabel("Coating distance x (μm)")
    ax_b.set_ylabel("Grains per mm width")
    ax_b.set_title("Competitive grain elimination along x\n(Van der Drift ribbon coarsening)", pad=4.5, fontsize=6.9)
    ax_b.legend(loc="upper right", handlelength=1.2, borderpad=0.08, labelspacing=0.12, fontsize=5.8)
    add_panel_label(ax_b, "b", dy_pt=9.5)

    s_fast = s_tl["tl_B2_U1000_fast"]
    im_pom = ax_c.imshow(tl["tl_B2_U1000_fast_pom0_smooth"], origin="lower", extent=[0, lx, 0, ly], aspect="equal", cmap="gray", vmin=0, vmax=1, interpolation="bicubic")
    ax_c.spines["top"].set_visible(True)
    ax_c.spines["right"].set_visible(True)
    ax_c.set_yticks([0, 60, 120])
    ax_c.set_xlabel("Coating direction x (μm)")
    ax_c.set_ylabel("Transverse y (μm)")
    ax_c.set_title(f"Fast U = 1,000 μm/s POM (280 × 120 μm, 7:3)\nGate outruns tips ({s_fast['accepted_embryos']} embryos)", pad=4.5, fontsize=6.9)
    add_true_aspect_scale_bar(ax_c, lx, ly, 40.0)
    add_panel_label(ax_c, "c", dy_pt=9.5)

    s_c2 = s_tl["tl_C2_PS7_high_visc"]
    ax_d.imshow(tl["tl_C2_PS7_high_visc_pom0_smooth"], origin="lower", extent=[0, lx, 0, ly], aspect="equal", cmap="gray", vmin=0, vmax=1, interpolation="bicubic")
    ax_d.spines["top"].set_visible(True)
    ax_d.spines["right"].set_visible(True)
    ax_d.set_yticks([0, 60, 120])
    ax_d.set_xlabel("Coating direction x (μm)")
    ax_d.set_ylabel("Transverse y (μm)")
    ax_d.set_title(f"High PS (7 mg/mL) viscosity-coupled C2 (7:3)\nBottom PS = {s_c2['mean_bottom_substrate_PS_nm']:.1f} nm, cov = {s_c2['coverage']*100:.1f}%", pad=4.5, fontsize=6.9)
    add_true_aspect_scale_bar(ax_d, lx, ly, 40.0)
    add_panel_label(ax_d, "d", dy_pt=9.5)

    cax = fig.add_axes([0.30, 0.056, 0.44, 0.020])
    cb = fig.colorbar(im_pom, cax=cax, orientation="horizontal")
    cb.set_label("Crossed-polarizer POM 0°/90° intensity (P ∥ x, A ∥ y)", fontsize=6.4)
    cb.ax.tick_params(labelsize=6.0)

    save_pub_figure(fig, fig_dir / "oct_fig5_speed_front_lag_and_competitive_selection", exclude_axes=[cax])
    plt.close(fig)


def main() -> None:
    summary = json.loads((HERE / "oct2026_summary.json").read_text(encoding="utf-8"))
    prof_dir = HERE / "profiles"
    fig_dir = HERE / "figures"

    render_fig1_animations_atlas(summary, prof_dir, fig_dir)
    render_fig2_ternary_z_separation(summary, prof_dir, fig_dir)
    render_fig3_two_layer_ladder(summary, prof_dir, fig_dir)
    render_fig4_four_panel_pom_bilayer(summary, prof_dir, fig_dir)
    render_fig5_front_lag_and_controls(summary, prof_dir, fig_dir)
    print("Successfully rendered all 5 true-aspect (`aspect='equal'`) anti-aliased 2026-10 POM & PS figures.", flush=True)


if __name__ == "__main__":
    main()
