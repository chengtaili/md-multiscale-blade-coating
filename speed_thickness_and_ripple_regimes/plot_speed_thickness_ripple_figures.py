#!/usr/bin/env python3
"""
True-Aspect (`aspect='equal'`) & Continuous Diffuse-Interface Pure-Malus Stokes POM Publication Figure Suite
(Python / Matplotlib exclusive track) for `speed_thickness_and_ripple_regimes`:
  Unifying Michels et al. (Nat. Mater. 2021, 20, 68-75, DOI: 10.1038/s41563-020-0760-2) V-Shaped
  Coating-Velocity vs Film-Thickness & Morphology Theory with Viscoelastic Meniscus Ripple Dynamics
  and 80 Hz Periodic Stage-Oscillation Mitigation across C8-BTBT : PS-192k / Chlorobenzene (40 C)
  and TIPS-Pentacene : PS-192k / Toluene (45 C).

Generates four 180-mm (7.087-in) 600-dpi multi-panel publication figures (.svg, .pdf, .png, .tiff)
with mandatory 1.5-pt render-time panel-alignment verification:
  1. speed_fig1_michels_v_curve_thickness_and_landau_levich_hydrodynamics
  2. speed_fig2_c8_and_tips_morphology_transition_across_speeds_2to3
  3. speed_fig3_coating_speed_effect_on_viscoelastic_ripples_2to3
  4. speed_fig4_speed_ripple_phase_diagram_and_stage_oscillation_window
"""

from __future__ import annotations

import json
import sys
from pathlib import Path
from typing import Dict, List

import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.ticker import LogLocator
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent / "common"))

from audit_panel_alignment import require_matplotlib_panel_alignment
from pom_stokes_renderer import add_true_aspect_scale_bar


mpl.rcParams.update(
    {
        "font.family": "sans-serif",
        "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica", "sans-serif"],
        "svg.fonttype": "none",
        "pdf.fonttype": 42,
        "font.size": 6.8,
        "axes.labelsize": 7.0,
        "axes.titlesize": 6.7,
        "xtick.labelsize": 6.2,
        "ytick.labelsize": 6.2,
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


def format_exp_unicode(exp: int) -> str:
    sup_digits = {
        "-": "⁻", "0": "⁰", "1": "¹", "2": "²", "3": "³",
        "4": "⁴", "5": "⁵", "6": "⁶", "7": "⁷", "8": "⁸", "9": "⁹",
    }
    sup = "".join(sup_digits[ch] for ch in str(exp))
    return f"10{sup}"


def style_unicode_log_axis(ax: plt.Axes, which: str, exp_ticks: List[int]) -> None:
    vals = [10.0 ** e for e in exp_ticks]
    lbls = [format_exp_unicode(e) for e in exp_ticks]
    if which == "x":
        ax.xaxis.set_major_locator(LogLocator(base=10.0))
        ax.set_xticks(vals)
        ax.set_xticklabels(lbls)
        ax.xaxis.set_minor_formatter(mpl.ticker.NullFormatter())
    else:
        ax.yaxis.set_major_locator(LogLocator(base=10.0))
        ax.set_yticks(vals)
        ax.set_yticklabels(lbls)
        ax.yaxis.set_minor_formatter(mpl.ticker.NullFormatter())


def add_panel_label(ax: plt.Axes, letter: str, dx_pt: float = -28.0, dy_pt: float = 8.5) -> None:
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
    fig.savefig(str(out_stem) + ".tiff", dpi=600, bbox_inches="tight", pil_kwargs={"compression": "tiff_lzw"})


def collect_series(runs: Dict[str, dict], prefix: str, speeds: List[int], suffix: str) -> List[dict]:
    out = [runs[f"{prefix}_U{u:04d}_{suffix}"] for u in speeds]
    assert all(out[i]["speed_um_s"] < out[i + 1]["speed_um_s"] for i in range(len(out) - 1))
    return out


def render_fig1_michels_v_curve_and_hydrodynamics(summary: dict, prof_dir: Path, fig_dir: Path) -> None:
    """Figure 1: Michels V-shaped film thickness scaling, entrained meniscus state, blade-reservoir LL, & grain surge."""
    fig = plt.figure(figsize=(7.087, 5.10))
    gs = fig.add_gridspec(2, 2, left=0.095, right=0.980, bottom=0.105, top=0.915, wspace=0.33, hspace=0.46)
    ax_a = fig.add_subplot(gs[0, 0])
    ax_b = fig.add_subplot(gs[0, 1])
    ax_c = fig.add_subplot(gs[1, 0])
    ax_d = fig.add_subplot(gs[1, 1])

    runs = summary["speed_runs"]
    ll_runs = summary["landau_levich_reservoir_runs"]
    mc = summary["michels_model_constants"]
    c8_p = summary["c8_md_parameters"]
    tips_p = summary["tips_md_parameters"]

    c8_sp = [60, 100, 180, 240, 300, 600, 1000, 2000, 3500, 5000]
    tp_sp = [60, 100, 180, 260, 320, 600, 1000, 2000, 3500, 5000]
    c8_s = collect_series(runs, "s1_c8_200x300", c8_sp, "steady")
    tp_s = collect_series(runs, "s3_tips_200x300", tp_sp, "steady")

    # Continuous analytical V-curves across U in [48, 6000] um/s
    u_grid = np.geomspace(48.0, 6000.0, 240)
    phi_c8_b = c8_p["phi_solute_0"] + c8_p["phi_PS_0"]
    eta_c8 = c8_p["eta_Pa_s"] * np.exp(5.0 * c8_p["phi_solute_0"] + 20.0 * c8_p["phi_PS_0"])
    h_c8_ev = 1000.0 * phi_c8_b * mc["Qe_CB_um2_s"] / u_grid
    h_c8_ll = 1000.0 * phi_c8_b * 1.34 * mc["R_men_um"] * ((eta_c8 * u_grid * 1e-6 / c8_p["gamma_N_m"]) ** (2.0 / 3.0))

    phi_tp_b = tips_p["phi_solute_0"] + tips_p["phi_PS_0"]
    eta_tp = tips_p["eta_Pa_s"] * np.exp(5.0 * tips_p["phi_solute_0"] + 20.0 * tips_p["phi_PS_0"])
    h_tp_ev = 1000.0 * phi_tp_b * mc["Qe_TOL_um2_s"] / u_grid
    h_tp_ll = 1000.0 * phi_tp_b * 1.34 * mc["R_men_um"] * ((eta_tp * u_grid * 1e-6 / tips_p["gamma_N_m"]) ** (2.0 / 3.0))

    # Panel a: Log-log V-shaped dry bilayer thickness h_dry(U) (Michels Fig. 5a counterpart)
    ax_a.loglog(u_grid, h_c8_ev + h_c8_ll, color=PAL["blue"], lw=1.45, label="C8-BTBT : PS / CB theory")
    ax_a.loglog(u_grid, h_tp_ev + h_tp_ll, color=PAL["terra"], lw=1.45, label="TIPS : PS / Toluene theory")
    m_ev = (u_grid <= 950.0) & (h_c8_ev >= 5.75)
    m_ll = (u_grid >= 750.0) & (h_c8_ll >= 5.75)
    ax_a.loglog(u_grid[m_ev], h_c8_ev[m_ev], color=PAL["slate"], lw=0.95, ls="--", label="Asymptotes (U⁻¹ & U²ᐟ³)")
    ax_a.loglog(u_grid[m_ll], h_c8_ll[m_ll], color=PAL["slate"], lw=0.95, ls="--")

    ax_a.loglog([r["speed_um_s"] for r in c8_s], [r["h_dry_moose_nm"] for r in c8_s], "o", color=PAL["blue"], ms=4.2, mfc="white", mew=1.2, label="C8-BTBT MOOSE (10 speeds)")
    ax_a.loglog([r["speed_um_s"] for r in tp_s], [r["h_dry_moose_nm"] for r in tp_s], "s", color=PAL["terra"], ms=4.0, mfc="white", mew=1.2, label="TIPS MOOSE (10 speeds)")

    ax_a.set_xlim(48.0, 6200.0)
    ax_a.set_ylim(5.2, 165.0)
    style_unicode_log_axis(ax_a, "x", [2, 3])
    ax_a.set_yticks([6, 10, 20, 40, 80, 140])
    ax_a.set_yticklabels(["6", "10", "20", "40", "80", "140"])
    ax_a.yaxis.set_minor_formatter(mpl.ticker.NullFormatter())
    ax_a.set_xlabel("Coating speed U (μm/s)")
    ax_a.set_ylabel("Dry bilayer thickness h (nm)")
    ax_a.set_title("Evaporative (U⁻¹) to Landau-Levich (U²ᐟ³) V-curve", pad=4.5)
    ax_a.legend(loc="upper right", handlelength=1.25, borderpad=0.05, labelspacing=0.11)
    add_panel_label(ax_a, "a")

    # Panel b: Top-crystal vs Bottom-PS bilayer thickness & meniscus concentration enrichment (Michels Fig. 5b-c)
    ax_b.semilogx([r["speed_um_s"] for r in c8_s], [r["mean_top_crystal_nm"] for r in c8_s], "-o", color=PAL["blue"], lw=1.35, ms=3.8, label="C8-BTBT top crystal (nm)")
    ax_b.semilogx([r["speed_um_s"] for r in tp_s], [r["mean_top_crystal_nm"] for r in tp_s], "-s", color=PAL["terra"], lw=1.35, ms=3.6, label="TIPS top crystal (nm)")
    ax_b.semilogx([r["speed_um_s"] for r in c8_s], [r["mean_bottom_PS_nm"] for r in c8_s], "--^", color=PAL["plum"], lw=1.15, ms=3.5, label="Bottom PS dielectric (C8, nm)")
    ax_b.semilogx([r["speed_um_s"] for r in tp_s], [r["mean_bottom_PS_nm"] for r in tp_s], ":v", color=PAL["teal"], lw=1.15, ms=3.5, label="Bottom PS dielectric (TIPS, nm)")

    ax_b.set_xlim(48.0, 6200.0)
    ymax_b = max(float(c8_s[0]["mean_top_crystal_nm"]), float(tp_s[0]["mean_top_crystal_nm"])) * 1.42
    ax_b.set_ylim(0.0, max(58.0, ymax_b))
    style_unicode_log_axis(ax_b, "x", [2, 3])
    ax_b.set_xlabel("Coating speed U (μm/s)")
    ax_b.set_ylabel("Layer thickness (nm)")
    ax_b.set_title("Top semiconductor & buried bottom-PS scaling", pad=4.5)
    ax_b.legend(loc="upper right", handlelength=1.2, borderpad=0.05, labelspacing=0.11)
    add_panel_label(ax_b, "b")

    # Panel c: Direct 4th-order free-surface blade_reservoir Landau-Levich verification (h_wet / g vs Ca)
    c8_ll = sorted([v for v in ll_runs.values() if v["system"] == "c8_cb"], key=lambda x: x["Ca"])
    tp_ll = sorted([v for v in ll_runs.values() if v["system"] == "tips_tol"], key=lambda x: x["Ca"])
    ca_line = np.geomspace(1.1e-4, 7.5e-4, 120)

    ax_c.loglog(ca_line, 0.67 * (ca_line ** (2.0 / 3.0)), color=PAL["slate"], lw=1.35, ls="--", label="Landau-Levich 0.67 Ca²ᐟ³")
    ax_c.loglog(ca_line, 0.67 * (ca_line ** (2.0 / 3.0)) * (1.0 - 0.95 * (ca_line ** (1.0 / 3.0))), color=PAL["gold"], lw=1.15, ls=":", label="Finite-Ca higher-order")
    ax_c.loglog([x["Ca"] for x in c8_ll], [x["h_over_g_moose"] for x in c8_ll], "o", color=PAL["blue"], ms=4.8, label="4th-order MOOSE (CB, 8–25 mm/s)")
    ax_c.loglog([x["Ca"] for x in tp_ll], [x["h_over_g_moose"] for x in tp_ll], "s", color=PAL["terra"], ms=4.6, label="4th-order MOOSE (Toluene, 8–25 mm/s)")

    ax_c.set_xlim(1.1e-4, 7.5e-4)
    ax_c.set_ylim(1.4e-3, 9.5e-3)
    style_unicode_log_axis(ax_c, "x", [-4, -3])
    style_unicode_log_axis(ax_c, "y", [-3, -2])
    ax_c.set_xlabel("Capillary number Ca = ηU / γ")
    ax_c.set_ylabel("Dimensionless wet film h / g")
    ax_c.set_title("Free-surface blade-reservoir pullout (g = 50 μm)", pad=4.5)
    ax_c.legend(loc="upper left", handlelength=1.2, borderpad=0.05, labelspacing=0.11)
    add_panel_label(ax_c, "c")

    # Panel d: Nucleation grain density surge across U (Michels Scenario I-II -> III -> IV transition)
    u_star_c8 = int(round(c8_s[0]["U_star_um_s"]))
    u_star_tp = int(round(tp_s[0]["U_star_um_s"]))
    ax_d.semilogx([r["speed_um_s"] for r in c8_s], [r["grain_density_mm2"] / 1e3 for r in c8_s], "-o", color=PAL["blue"], lw=1.45, ms=4.0, label=f"C8-BTBT : PS / CB (U* = {u_star_c8} μm/s)")
    ax_d.semilogx([r["speed_um_s"] for r in tp_s], [r["grain_density_mm2"] / 1e3 for r in tp_s], "-s", color=PAL["terra"], lw=1.45, ms=3.8, label=f"TIPS : PS / Toluene (U* = {u_star_tp} μm/s)")
    ax_d.axvline(c8_s[0]["U_star_um_s"], color=PAL["blue"], lw=0.9, ls="--", alpha=0.75)
    ax_d.axvline(tp_s[0]["U_star_um_s"], color=PAL["terra"], lw=0.9, ls=":", alpha=0.80)

    ymax_d = max(max(r["grain_density_mm2"] for r in c8_s), max(r["grain_density_mm2"] for r in tp_s)) / 1e3 * 1.34
    ax_d.set_xlim(48.0, 6200.0)
    ax_d.set_ylim(0.0, max(6.0, ymax_d))
    style_unicode_log_axis(ax_d, "x", [2, 3])
    ax_d.set_xlabel("Coating speed U (μm/s)")
    ax_d.set_ylabel("Crystal grain density (10³ mm⁻²)")
    ax_d.set_title("Ribbon-to-polycrystalline nucleation transition", pad=4.5)
    ax_d.legend(loc="upper left", handlelength=1.2, borderpad=0.05, labelspacing=0.11)
    add_panel_label(ax_d, "d")

    save_pub_figure(fig, fig_dir / "speed_fig1_michels_v_curve_thickness_and_landau_levich_hydrodynamics")
    plt.close(fig)


def render_fig2_morphology_transition_2to3(summary: dict, prof_dir: Path, fig_dir: Path) -> None:
    """Figure 2: 2 x 4 Exact 2:3 (200 x 300 um) pure-Malus POM gallery from Evaporative ribbons to Landau-Levich grains."""
    w_fig = 7.087
    left, right, wspace = 0.082, 0.982, 0.34
    w_col = w_fig * (right - left) / (4.0 + 3.0 * wspace)
    h_row = w_col * (300.0 / 200.0)
    hspace = 0.42
    grid_h = h_row * (2.0 + hspace)
    h_fig = 5.62
    bottom = 0.130
    top = bottom + grid_h / h_fig

    fig = plt.figure(figsize=(w_fig, h_fig))
    gs = fig.add_gridspec(2, 4, left=left, right=right, bottom=bottom, top=top, wspace=wspace, hspace=hspace)

    d_npz = np.load(prof_dir / "speed_thickness_ripple_maps_and_spectra.npz")
    runs = summary["speed_runs"]

    rows_cfg = [
        (
            0,
            "C8",
            [
                ("s1_c8_200x300_U0100_steady", "a"),
                ("s1_c8_200x300_U0300_steady", "b"),
                ("s1_c8_200x300_U1000_steady", "c"),
                ("s1_c8_200x300_U3500_steady", "d"),
            ],
        ),
        (
            1,
            "TIPS",
            [
                ("s3_tips_200x300_U0100_steady", "e"),
                ("s3_tips_200x300_U0320_steady", "f"),
                ("s3_tips_200x300_U1000_steady", "g"),
                ("s3_tips_200x300_U3500_steady", "h"),
            ],
        ),
    ]

    im_ref = None
    for r_i, tag, cols in rows_cfg:
        for c_i, (key, let) in enumerate(cols):
            ax = fig.add_subplot(gs[r_i, c_i])
            meta = runs[key]
            u_val = int(round(meta["speed_um_s"]))
            im = ax.imshow(
                d_npz[f"{key}_pom0_malus"].astype(np.float32),
                origin="lower",
                extent=[0, 200, 0, 300],
                aspect="equal",
                cmap="gray",
                vmin=0,
                vmax=1,
                interpolation="bicubic",
            )
            ax.spines["top"].set_visible(True)
            ax.spines["right"].set_visible(True)
            ax.set_xticks([0, 100, 200])
            ax.set_yticks([0, 150, 300])
            ax.set_xlabel("x (μm)")
            if c_i == 0:
                ax.set_ylabel("Transverse y (μm)")
            ax.set_title(
                f"{tag} U = {u_val} μm/s\nh = {meta['h_dry_moose_nm']:.1f} nm | N = {meta['unique_grains']}",
                pad=4.0,
                fontsize=6.2,
            )
            add_true_aspect_scale_bar(ax, 200.0, 300.0, 50.0)
            add_panel_label(ax, let, dx_pt=-26.0 if c_i == 0 else -22.0, dy_pt=8.0)
            im_ref = im

    cax = fig.add_axes([0.33, 0.045, 0.38, 0.016])
    cb = fig.colorbar(im_ref, cax=cax, orientation="horizontal")
    cb.set_label("Crossed-polarizer pure-Malus POM intensity (0°/90°, 0–1)", fontsize=6.1)
    cb.ax.tick_params(labelsize=5.8)

    save_pub_figure(
        fig,
        fig_dir / "speed_fig2_c8_and_tips_morphology_transition_across_speeds_2to3",
        exclude_axes=[cax],
    )
    plt.close(fig)


def render_fig3_speed_effect_on_ripples_2to3(summary: dict, prof_dir: Path, fig_dir: Path) -> None:
    """Figure 3: 2 x 4 Exact 2:3 (200 x 300 um) normalized top-crystal thickness maps across U = 60 to 1,000 um/s."""
    w_fig = 7.087
    left, right, wspace = 0.082, 0.982, 0.34
    w_col = w_fig * (right - left) / (4.0 + 3.0 * wspace)
    h_row = w_col * (300.0 / 200.0)
    hspace = 0.42
    grid_h = h_row * (2.0 + hspace)
    h_fig = 5.62
    bottom = 0.130
    top = bottom + grid_h / h_fig

    fig = plt.figure(figsize=(w_fig, h_fig))
    gs = fig.add_gridspec(2, 4, left=left, right=right, bottom=bottom, top=top, wspace=wspace, hspace=hspace)

    d_npz = np.load(prof_dir / "speed_thickness_ripple_maps_and_spectra.npz")
    runs = summary["speed_runs"]

    rows_cfg = [
        (
            0,
            "C8",
            [
                ("s1_c8_200x300_U0060_steady", "a"),
                ("s1_c8_200x300_U0100_steady", "b"),
                ("s1_c8_200x300_U0300_steady", "c"),
                ("s1_c8_200x300_U1000_steady", "d"),
            ],
        ),
        (
            1,
            "TIPS",
            [
                ("s3_tips_200x300_U0060_steady", "e"),
                ("s3_tips_200x300_U0100_steady", "f"),
                ("s3_tips_200x300_U0320_steady", "g"),
                ("s3_tips_200x300_U1000_steady", "h"),
            ],
        ),
    ]

    im_ref = None
    for r_i, tag, cols in rows_cfg:
        for c_i, (key, let) in enumerate(cols):
            ax = fig.add_subplot(gs[r_i, c_i])
            meta = runs[key]
            u_val = int(round(meta["speed_um_s"]))
            top_map = d_npz[f"{key}_top_crystal_nm"].astype(np.float32)
            # Remove smooth macro-scale finite-domain capillary x-ramp (sigma = 18 um) to isolate 2D ribbons + meniscus ripples
            prof_1d = top_map.mean(axis=0)
            rad_px = 54  # 18 um at 3x upsample (dx_up = 0.333 um)
            kx_g = np.exp(-0.5 * (np.arange(-2 * rad_px, 2 * rad_px + 1) / float(rad_px)) ** 2)
            kx_g /= kx_g.sum()
            pad_1d = np.pad(prof_1d, (2 * rad_px, 2 * rad_px), mode="edge")
            macro_1d = np.convolve(pad_1d, kx_g, mode="valid")
            norm_map = top_map / np.maximum(macro_1d[None, :], 1.0)
            im = ax.imshow(
                norm_map,
                origin="lower",
                extent=[0, 200, 0, 300],
                aspect="equal",
                cmap="viridis",
                vmin=0.72,
                vmax=1.28,
                interpolation="bicubic",
            )
            ax.spines["top"].set_visible(True)
            ax.spines["right"].set_visible(True)
            ax.set_xticks([0, 100, 200])
            ax.set_yticks([0, 150, 300])
            ax.set_xlabel("x (μm)")
            if c_i == 0:
                ax.set_ylabel("Transverse y (μm)")
            ax.set_title(
                f"{tag} {u_val} μm/s ({meta['mean_top_crystal_nm']:.1f} nm)\nRMS = {meta['top_ripple_rms_nm']:.2f} nm",
                pad=4.0,
                fontsize=6.15,
            )
            add_true_aspect_scale_bar(ax, 200.0, 300.0, 50.0)
            add_panel_label(ax, let, dx_pt=-26.0 if c_i == 0 else -22.0, dy_pt=8.0)
            im_ref = im

    cax = fig.add_axes([0.29, 0.045, 0.46, 0.016])
    cb = fig.colorbar(im_ref, cax=cax, orientation="horizontal")
    cb.set_label("Detrended top-crystal thickness d(x, y) / d_macro(x) (meniscus ripple contrast)", fontsize=6.1)
    cb.ax.tick_params(labelsize=5.8)

    save_pub_figure(
        fig,
        fig_dir / "speed_fig3_coating_speed_effect_on_viscoelastic_ripples_2to3",
        exclude_axes=[cax],
    )
    plt.close(fig)


def render_fig4_speed_ripple_phase_diagram(summary: dict, prof_dir: Path, fig_dir: Path) -> None:
    """Figure 4: Speed vs Viscoelastic Ripple PSD, CY Shear-Thinning, Morphology Trade-Off & Stage-Oscillation Window."""
    fig = plt.figure(figsize=(7.087, 5.10))
    gs = fig.add_gridspec(2, 2, left=0.095, right=0.980, bottom=0.105, top=0.915, wspace=0.33, hspace=0.46)
    ax_a = fig.add_subplot(gs[0, 0])
    ax_b = fig.add_subplot(gs[0, 1])
    ax_c = fig.add_subplot(gs[1, 0])
    ax_d = fig.add_subplot(gs[1, 1])

    runs = summary["speed_runs"]
    d_npz = np.load(prof_dir / "speed_thickness_ripple_maps_and_spectra.npz")

    c8_sp = [60, 100, 180, 240, 300, 600, 1000, 2000, 3500, 5000]
    tp_sp = [60, 100, 180, 260, 320, 600, 1000, 2000, 3500, 5000]
    c8_s = collect_series(runs, "s1_c8_200x300", c8_sp, "steady")
    tp_s = collect_series(runs, "s3_tips_200x300", tp_sp, "steady")
    c8_o = collect_series(runs, "s2_c8_200x300", [100, 180, 300, 600], "osc_A14_f80Hz")
    tp_o = collect_series(runs, "s4_tips_200x300", [100, 180, 320, 600], "osc_A16_f80Hz")

    # Panel a: Ripple Peak PSD vs Coating Speed U (Steady vs 80 Hz Stage Oscillation, log-log)
    ax_a.loglog([r["speed_um_s"] for r in c8_s], [max(r["peak_psd"], 1e-4) for r in c8_s], "-o", color=PAL["blue"], lw=1.45, ms=3.9, label="C8-BTBT steady (A = 0)")
    ax_a.loglog([r["speed_um_s"] for r in tp_s], [max(r["peak_psd"], 1e-4) for r in tp_s], "-s", color=PAL["terra"], lw=1.45, ms=3.7, label="TIPS steady (A = 0)")
    ax_a.loglog([r["speed_um_s"] for r in c8_o], [max(r["peak_psd"], 1e-4) for r in c8_o], "--^", color=PAL["teal"], lw=1.35, ms=4.1, label="C8-BTBT osc (14 μm, 80 Hz)")
    ax_a.loglog([r["speed_um_s"] for r in tp_o], [max(r["peak_psd"], 1e-4) for r in tp_o], ":v", color=PAL["plum"], lw=1.35, ms=4.1, label="TIPS osc (16 μm, 80 Hz)")

    max_psd = max(max(r["peak_psd"] for r in c8_s), max(r["peak_psd"] for r in tp_s), 1.0)
    ax_a.set_xlim(48.0, 6200.0)
    ax_a.set_ylim(1e-4, max(100.0, max_psd * 45.0))
    style_unicode_log_axis(ax_a, "x", [2, 3])
    style_unicode_log_axis(ax_a, "y", [-4, -3, -2, -1, 0, 1, 2])
    ax_a.set_xlabel("Coating speed U (μm/s)")
    ax_a.set_ylabel("Peak ripple PSD (nm²)")
    ax_a.set_title("Speed dependence of viscoelastic ripple PSD", pad=4.5)
    ax_a.legend(loc="upper right", handlelength=1.2, borderpad=0.05, labelspacing=0.10)
    add_panel_label(ax_a, "a")

    # Panel b: Intrinsic vs Oscillatory Carreau-Yasuda Shear-Thinning Factor across U
    ax_b.semilogx([r["speed_um_s"] for r in c8_s], [100.0 * r["mean_cy_factor"] for r in c8_s], "-o", color=PAL["blue"], lw=1.40, ms=3.8, label="C8-BTBT steady CY (%)")
    ax_b.semilogx([r["speed_um_s"] for r in tp_s], [100.0 * r["mean_cy_factor"] for r in tp_s], "-s", color=PAL["terra"], lw=1.40, ms=3.6, label="TIPS steady CY (%)")
    ax_b.semilogx([r["speed_um_s"] for r in c8_o], [100.0 * r["mean_cy_factor"] for r in c8_o], "--^", color=PAL["teal"], lw=1.30, ms=4.0, label="C8-BTBT 80 Hz CY (%)")
    ax_b.semilogx([r["speed_um_s"] for r in tp_o], [100.0 * r["mean_cy_factor"] for r in tp_o], ":v", color=PAL["plum"], lw=1.30, ms=4.0, label="TIPS 80 Hz CY (%)")

    ax_b.set_xlim(48.0, 6200.0)
    ax_b.set_ylim(0.0, 132.0)
    ax_b.set_yticks([0, 25, 50, 75, 100, 125])
    style_unicode_log_axis(ax_b, "x", [2, 3])
    ax_b.set_xlabel("Coating speed U (μm/s)")
    ax_b.set_ylabel("Meniscus CY factor (%)")
    ax_b.set_title("Intrinsic vs 80 Hz oscillatory shear-thinning", pad=4.5)
    ax_b.legend(loc="upper right", handlelength=1.2, borderpad=0.05, labelspacing=0.10)
    add_panel_label(ax_b, "b")

    # Panel c: Pareto Trade-Off Map (Grain Count vs Ripple RMS) Showing How Stage Oscillation Breaks the Speed Dilemma
    ax_c.plot([r["unique_grains"] for r in c8_s], [r["top_ripple_rms_nm"] for r in c8_s], "-o", color=PAL["blue"], lw=1.35, ms=3.9, label="C8-BTBT steady trajectory")
    ax_c.plot([r["unique_grains"] for r in tp_s], [r["top_ripple_rms_nm"] for r in tp_s], "-s", color=PAL["terra"], lw=1.35, ms=3.7, label="TIPS steady trajectory")
    ax_c.plot([r["unique_grains"] for r in c8_o], [r["top_ripple_rms_nm"] for r in c8_o], "--^", color=PAL["teal"], lw=1.35, ms=4.3, label="C8-BTBT 80 Hz window")
    ax_c.plot([r["unique_grains"] for r in tp_o], [r["top_ripple_rms_nm"] for r in tp_o], ":v", color=PAL["plum"], lw=1.35, ms=4.3, label="TIPS 80 Hz window")

    xmax_c = max(max(r["unique_grains"] for r in c8_s), max(r["unique_grains"] for r in tp_s)) * 1.15
    ymax_c = max(max(r["top_ripple_rms_nm"] for r in c8_s), max(r["top_ripple_rms_nm"] for r in tp_s)) * 1.38
    ax_c.set_xlim(0.0, max(350.0, xmax_c))
    ax_c.set_ylim(0.0, max(0.8, ymax_c))
    ax_c.set_xlabel("Unique crystal grains in 200 × 300 μm")
    ax_c.set_ylabel("Thickness ripple RMS (nm)")
    ax_c.set_title("Breaking the ripple-vs-polycrystal speed trade-off", pad=4.5)
    ax_c.legend(loc="upper right", handlelength=1.2, borderpad=0.05, labelspacing=0.10)
    add_panel_label(ax_c, "c")

    # Panel d: Slow Thick-Film Evaporative (U = 100 um/s) Longitudinal Ripple Profiles (Steady vs 80 Hz Stage Oscillation)
    xc = d_npz["s1_c8_200x300_U0100_steady_x_um"]
    bpc_s = d_npz["s1_c8_200x300_U0100_steady_top_bandpass_nm"]
    bpc_o = d_npz["s2_c8_200x300_U0100_osc_A14_f80Hz_top_bandpass_nm"]
    xt = d_npz["s3_tips_200x300_U0100_steady_x_um"]
    bpt_s = d_npz["s3_tips_200x300_U0100_steady_top_bandpass_nm"]
    bpt_o = d_npz["s4_tips_200x300_U0100_osc_A16_f80Hz_top_bandpass_nm"]

    amp = max(
        float(np.max(np.abs(bpc_s))),
        float(np.max(np.abs(bpt_s))),
        0.55,
    )
    off = round(max(0.55, amp * 1.65), 2)

    ax_d.plot(xc, bpc_s + 1.5 * off, color=PAL["blue"], lw=1.25, label="C8 steady 100 μm/s (+offset)")
    ax_d.plot(xc, bpc_o + 0.5 * off, color=PAL["teal"], lw=1.30, label="C8 osc 14 μm / 80 Hz")
    ax_d.plot(xt, bpt_s - 0.5 * off, color=PAL["terra"], lw=1.25, label="TIPS steady 100 μm/s")
    ax_d.plot(xt, bpt_o - 1.5 * off, color=PAL["plum"], lw=1.30, label="TIPS osc 16 μm / 80 Hz (-offset)")

    ax_d.set_xlim(55.0, 142.0)
    ax_d.set_ylim(-2.4 * off, 3.4 * off)
    ax_d.set_xlabel("Coating coordinate x (μm)")
    ax_d.set_ylabel("Ripple Δd + offset (nm)")
    ax_d.set_title("Slow thick-film (U = 100 μm/s) ripple elimination", pad=4.5)
    ax_d.legend(loc="upper right", handlelength=1.15, borderpad=0.05, labelspacing=0.10)
    add_panel_label(ax_d, "d")

    save_pub_figure(fig, fig_dir / "speed_fig4_speed_ripple_phase_diagram_and_stage_oscillation_window")
    plt.close(fig)


def main() -> None:
    summary = json.loads((HERE / "speed_thickness_ripple_summary.json").read_text(encoding="utf-8"))
    prof_dir = HERE / "profiles"
    fig_dir = HERE / "figures"
    fig_dir.mkdir(parents=True, exist_ok=True)

    render_fig1_michels_v_curve_and_hydrodynamics(summary, prof_dir, fig_dir)
    render_fig2_morphology_transition_2to3(summary, prof_dir, fig_dir)
    render_fig3_speed_effect_on_ripples_2to3(summary, prof_dir, fig_dir)
    render_fig4_speed_ripple_phase_diagram(summary, prof_dir, fig_dir)
    print("ALL 4 SPEED-THICKNESS-RIPPLE PUBLICATION FIGURES RENDERED AND 1.5-PT ALIGNMENT VERIFIED!", flush=True)


if __name__ == "__main__":
    main()
