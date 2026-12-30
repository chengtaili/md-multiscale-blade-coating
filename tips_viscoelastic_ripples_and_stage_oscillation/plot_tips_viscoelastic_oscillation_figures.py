#!/usr/bin/env python3
"""
True-Aspect (`aspect='equal'`) & Continuous Diffuse-Interface Pure-Malus Stokes POM Publication Figure Suite
(Python / Matplotlib exclusive track) for `tips_viscoelastic_ripples_and_stage_oscillation`
(`TIPS-Pentacene : PS-192k / Toluene` @ 45 C, with cross-system comparison against `C8-BTBT : PS-192k / CB`).

Generates four 180-mm (7.087-in) 600-dpi multi-panel publication figures (.svg, .pdf, .png, .tiff)
with mandatory 1.5-pt render-time panel-alignment verification:
  1. tips_osc_fig1_mechanism_controls_and_c8_cross_system
  2. tips_osc_fig2_200x300_2to3_steady_vs_oscillating_pom_and_bilayer
  3. tips_osc_fig3_stage_oscillation_phase_diagram_and_ps4p5_smoothing
  4. tips_osc_fig4_4mm2_1to1_full_flow_jeffery_steady_vs_oscillating_atlas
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
        "axes.labelsize": 7.1,
        "axes.titlesize": 6.8,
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
    sup_digits = {"-": "⁻", "0": "⁰", "1": "¹", "2": "²", "3": "³", "4": "⁴", "5": "⁵", "6": "⁶", "7": "⁷", "8": "⁸", "9": "⁹"}
    sup = "".join(sup_digits[ch] for ch in str(exp))
    return f"10{sup}"


def style_unicode_log_yaxis(ax: plt.Axes, exp_ticks: List[int]) -> None:
    ax.yaxis.set_major_locator(LogLocator(base=10.0))
    ax.set_yticks([10.0 ** e for e in exp_ticks])
    ax.set_yticklabels([format_exp_unicode(e) for e in exp_ticks])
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


def render_fig1_mechanism_and_cross_system(summary: dict, c8_summary: dict, prof_dir: Path, fig_dir: Path) -> None:
    """Figure 1: TIPS-Pentacene : PS stick-slip stretch, dt/PS=0 controls, FFT PSD & C8-BTBT cross-system comparison."""
    fig = plt.figure(figsize=(7.087, 4.95))
    gs = fig.add_gridspec(2, 2, left=0.095, right=0.980, bottom=0.105, top=0.915, wspace=0.32, hspace=0.46)
    ax_a = fig.add_subplot(gs[0, 0])
    ax_b = fig.add_subplot(gs[0, 1])
    ax_c = fig.add_subplot(gs[1, 0])
    ax_d = fig.add_subplot(gs[1, 1])

    d2 = np.load(prof_dir / "tips_osc_200x300_maps_and_spectra.npz")
    agg_t = summary["n3_paired_200x300_summary"]
    agg_c = c8_summary["n3_paired_200x300_summary"]

    # Panel a: Viscoelastic contact-line elastic stretch xi_VE(t) in Toluene at 45 C (U = 320 um/s)
    t_s = d2["t1_200x300_steady_seed1_t_s"]
    xi_s = np.abs(d2["t1_200x300_steady_seed1_ve_stretch_um"])
    t_w = d2["t2_200x300_osc_A4_f20_t_s"]
    xi_w = np.abs(d2["t2_200x300_osc_A4_f20_ve_stretch_um"])
    t_o = d2["t2_200x300_osc_A16_f80_seed1_t_s"]
    xi_o = np.abs(d2["t2_200x300_osc_A16_f80_seed1_ve_stretch_um"])

    m_s = (t_s >= 0.14) & (t_s <= 1.20)
    m_w = (t_w >= 0.14) & (t_w <= 1.20)
    m_o = (t_o >= 0.14) & (t_o <= 1.20)
    ax_a.plot(t_s[m_s], xi_s[m_s], color=PAL["terra"], lw=1.4, label="Steady stage (A = 0, stick-slip)")
    ax_a.plot(t_w[m_w], xi_w[m_w], color=PAL["gold"], lw=1.1, ls="--", label="Weak oscillation (4 μm, 20 Hz)")
    ax_a.plot(t_o[m_o], xi_o[m_o], color=PAL["teal"], lw=1.35, label="Stage oscillation (16 μm, 80 Hz)")
    ax_a.set_xlim(0.14, 1.20)
    ymax_xi = max(5.8, float(xi_s.max()) * 1.42)
    ax_a.set_ylim(-0.30, ymax_xi)
    step_xi = 1 if ymax_xi <= 6.8 else 2
    ax_a.set_yticks(list(range(0, int(ymax_xi) + 1, step_xi)))
    ax_a.set_xlabel("Coating time t (s)")
    ax_a.set_ylabel("Meniscus stretch |ξ| (μm)")
    ax_a.set_title("TIPS : PS / Toluene contact-line stretch", pad=4.5)
    ax_a.legend(loc="upper right", handlelength=1.25, borderpad=0.06, labelspacing=0.14)
    add_panel_label(ax_a, "a")

    # Panel b: Longitudinal detrended TIPS-Pentacene ripple profiles (dt=2ms, dt=1ms, PS=0, Osc 15um/80Hz)
    xm_ref = d2["t1_200x300_dt2ms_ref_x_um"]
    bp_dt2 = d2["t1_200x300_dt2ms_ref_tips_bandpass_nm"]
    bp_dt1 = d2["t1_200x300_dt1ms_invariance_tips_bandpass_nm"]
    xm_f = d2["t1_200x300_steady_seed1_x_um"]
    bp_ps0 = d2["t1_200x300_PS0_newtonian_tips_bandpass_nm"]
    bp_osc = d2["t2_200x300_osc_A16_f80_seed1_tips_bandpass_nm"]

    off = 1.1
    ax_b.plot(xm_ref, bp_dt2 + 2.0 * off, color=PAL["terra"], lw=1.25, label="Steady PS-192k (dt = 2 ms, +2.2)")
    ax_b.plot(xm_ref, bp_dt1 + 1.0 * off, color=PAL["plum"], lw=1.15, ls="--", label="Halved step (dt = 1 ms, +1.1)")
    ax_b.plot(xm_f, bp_ps0, color=PAL["slate"], lw=1.15, label="Newtonian PS = 0 control (+0.0)")
    ax_b.plot(xm_f, bp_osc - 1.0 * off, color=PAL["teal"], lw=1.30, label="Oscillating 16 μm / 80 Hz (-1.1)")
    ax_b.set_xlim(35.0, 180.0)
    ax_b.set_ylim(-2.1, 4.9)
    ax_b.set_yticks([-2, -1, 0, 1, 2, 3, 4])
    ax_b.set_xlabel("Coating coordinate x (μm)")
    ax_b.set_ylabel("Ripple Δd + offset (nm)")
    ax_b.set_title("Timestep invariance & Newtonian PS = 0 control", pad=4.5)
    ax_b.legend(loc="upper right", handlelength=1.2, borderpad=0.06, labelspacing=0.12)
    add_panel_label(ax_b, "b")

    # Panel c: Spatial FFT Power Spectral Density
    fq_s = d2["t1_200x300_steady_seed1_fft_freqs_inv_um"]
    psd_s = np.maximum(d2["t1_200x300_steady_seed1_fft_psd"], 1e-4)
    psd_ps0 = np.maximum(d2["t1_200x300_PS0_newtonian_fft_psd"], 1e-4)
    psd_o = np.maximum(d2["t2_200x300_osc_A16_f80_seed1_fft_psd"], 1e-4)
    fq_dt1 = d2["t1_200x300_dt1ms_invariance_fft_freqs_inv_um"]
    psd_dt1 = np.maximum(d2["t1_200x300_dt1ms_invariance_fft_psd"], 1e-4)

    valid_s = (fq_s >= 0.015) & (fq_s <= 0.25)
    valid_1 = (fq_dt1 >= 0.015) & (fq_dt1 <= 0.25)
    ax_c.semilogy(fq_s[valid_s], psd_s[valid_s], color=PAL["terra"], lw=1.45, label="Steady PS-192k (280×420)")
    ax_c.semilogy(fq_dt1[valid_1], psd_dt1[valid_1], color=PAL["plum"], lw=1.15, ls="--", label="Halved flow step (dt = 1 ms)")
    ax_c.semilogy(fq_s[valid_s], psd_ps0[valid_s], color=PAL["slate"], lw=1.15, label="Newtonian PS = 0 control")
    ax_c.semilogy(fq_s[valid_s], psd_o[valid_s], color=PAL["teal"], lw=1.45, label="Stage oscillation (16 μm, 80 Hz)")
    ax_c.set_xlim(0.015, 0.24)
    ax_c.set_ylim(1e-4, max(float(psd_s[valid_s].max()), float(psd_dt1[valid_1].max())) * 45.0)
    style_unicode_log_yaxis(ax_c, [-4, -3, -2, -1, 0, 1, 2])
    ax_c.set_xlabel("Spatial frequency kx (μm⁻¹)")
    ax_c.set_ylabel("Thickness ripple PSD (nm²)")
    ax_c.set_title("Spatial FFT ripple spectrum suppression", pad=4.5)
    ax_c.legend(loc="upper right", handlelength=1.2, borderpad=0.06, labelspacing=0.12)
    add_panel_label(ax_c, "c")

    # Panel d: Cross-System Paired n = 3 Comparison (TIPS-Pentacene : PS / TOL vs C8-BTBT : PS / CB)
    cats = ["TIPS PSD\n× 100 (nm²)", "C8 PSD\n× 100 (nm²)", "TIPS cov.\n(%)", "C8 cov.\n(%)"]
    s_means = [
        agg_t["steady_peak_psd_mean_sd"][0] * 100.0,
        agg_c["steady_peak_psd_mean_sd"][0] * 100.0,
        agg_t["steady_coated_coverage_mean_sd"][0] * 100.0,
        agg_c["steady_coated_coverage_mean_sd"][0] * 100.0,
    ]
    s_sds = [
        agg_t["steady_peak_psd_mean_sd"][1] * 100.0,
        agg_c["steady_peak_psd_mean_sd"][1] * 100.0,
        agg_t["steady_coated_coverage_mean_sd"][1] * 100.0,
        agg_c["steady_coated_coverage_mean_sd"][1] * 100.0,
    ]
    o_means = [
        agg_t["osc_peak_psd_mean_sd"][0] * 100.0,
        agg_c["osc_peak_psd_mean_sd"][0] * 100.0,
        agg_t["osc_coated_coverage_mean_sd"][0] * 100.0,
        agg_c["osc_coated_coverage_mean_sd"][0] * 100.0,
    ]
    o_sds = [
        agg_t["osc_peak_psd_mean_sd"][1] * 100.0,
        agg_c["osc_peak_psd_mean_sd"][1] * 100.0,
        agg_t["osc_coated_coverage_mean_sd"][1] * 100.0,
        agg_c["osc_coated_coverage_mean_sd"][1] * 100.0,
    ]
    xd = np.arange(len(cats))
    wd = 0.34
    ax_d.bar(xd - 0.5 * wd, s_means, width=wd, color=PAL["terra"], alpha=0.86, label="Steady stage (mean ± SD, n = 3)")
    ax_d.errorbar(xd - 0.5 * wd, s_means, yerr=s_sds, fmt="none", ecolor="#222222", elinewidth=0.9, capsize=2.2)
    ax_d.bar(xd + 0.5 * wd, o_means, width=wd, color=PAL["teal"], alpha=0.88, label="Oscillating 80 Hz (mean ± SD, n = 3)")
    ax_d.errorbar(xd + 0.5 * wd, o_means, yerr=o_sds, fmt="none", ecolor="#222222", elinewidth=0.9, capsize=2.2)
    ax_d.set_xticks(xd)
    ax_d.set_xticklabels(cats, fontsize=5.9)
    ax_d.set_ylim(0.0, 132.0)
    ax_d.set_yticks([0, 20, 40, 60, 80, 100, 120])
    ax_d.set_ylabel("Scaled PSD or coverage")
    supp_t = agg_t["paired_psd_suppression_pct_mean_sd"][0]
    ax_d.set_title(f"TIPS vs C8-BTBT n = 3 ({supp_t:.1f}% PSD drop)", pad=4.5)
    ax_d.legend(loc="upper left", handlelength=1.15, borderpad=0.06, labelspacing=0.12)
    add_panel_label(ax_d, "d")

    save_pub_figure(fig, fig_dir / "tips_osc_fig1_mechanism_controls_and_c8_cross_system")
    plt.close(fig)


def render_fig2_200x300_2to3_comparison(summary: dict, prof_dir: Path, fig_dir: Path) -> None:
    """Figure 2: Exact 2:3 Portrait (200 x 300 um, 280 x 420, dx = 0.714 um) TIPS-Pentacene : PS Steady vs Stage Oscillation."""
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

    d2 = np.load(prof_dir / "tips_osc_200x300_maps_and_spectra.npz")
    rs = summary["runs"]["t1_200x300_steady_seed1"]
    ro = summary["runs"]["t2_200x300_osc_A16_f80_seed1"]

    row_specs = [
        (0, "t1_200x300_steady_seed1", "Steady (A = 0)", rs, ("a", "b", "c", "d")),
        (1, "t2_200x300_osc_A16_f80_seed1", "Osc 80 Hz", ro, ("e", "f", "g", "h")),
    ]

    im_pom_ref = None
    im_tips_ref = None
    im_ps_ref = None

    for r_idx, key, tag, meta, letters in row_specs:
        ax0 = fig.add_subplot(gs[r_idx, 0])
        ax1 = fig.add_subplot(gs[r_idx, 1])
        ax2 = fig.add_subplot(gs[r_idx, 2])
        ax3 = fig.add_subplot(gs[r_idx, 3])

        im_p = ax0.imshow(d2[f"{key}_pom0_malus"].astype(np.float32), origin="lower", extent=[0, 200, 0, 300], aspect="equal", cmap="gray", vmin=0, vmax=1, interpolation="bicubic")
        ax0.set_title(f"{tag} POM 0°/90°\nCov = {meta['coated_zone_coverage']*100:.1f}%", pad=4.0, fontsize=6.3)
        add_true_aspect_scale_bar(ax0, 200.0, 300.0, 50.0)
        add_panel_label(ax0, letters[0], dx_pt=-26.0, dy_pt=8.0)

        ax1.imshow(d2[f"{key}_pom45"].astype(np.float32), origin="lower", extent=[0, 200, 0, 300], aspect="equal", cmap="gray", vmin=0, vmax=1, interpolation="bicubic")
        ax1.set_title(f"{tag} POM 45°/135°\nS2 = {meta['orientation_S2']:.2f}", pad=4.0, fontsize=6.3)
        add_true_aspect_scale_bar(ax1, 200.0, 300.0, 50.0)
        add_panel_label(ax1, letters[1], dx_pt=-22.0, dy_pt=8.0)

        im_c = ax2.imshow(d2[f"{key}_top_tips_nm"].astype(np.float32), origin="lower", extent=[0, 200, 0, 300], aspect="equal", cmap="viridis", vmin=0, vmax=16.0, interpolation="bicubic")
        ax2.set_title(f"{tag} top TIPS (nm)\nRMS = {meta['tips_ripple_rms_nm']:.2f} nm", pad=4.0, fontsize=6.3)
        add_true_aspect_scale_bar(ax2, 200.0, 300.0, 50.0)
        add_panel_label(ax2, letters[2], dx_pt=-22.0, dy_pt=8.0)

        im_b = ax3.imshow(d2[f"{key}_bot_ps_nm"].astype(np.float32), origin="lower", extent=[0, 200, 0, 300], aspect="equal", cmap="Purples", vmin=0, vmax=7.0, interpolation="bicubic")
        ax3.set_title(f"{tag} bot PS (nm)\nMean = {meta['mean_bottom_PS_nm']:.2f} nm", pad=4.0, fontsize=6.3)
        add_true_aspect_scale_bar(ax3, 200.0, 300.0, 50.0)
        add_panel_label(ax3, letters[3], dx_pt=-22.0, dy_pt=8.0)

        for c_i, ax in enumerate((ax0, ax1, ax2, ax3)):
            ax.spines["top"].set_visible(True)
            ax.spines["right"].set_visible(True)
            ax.set_xticks([0, 100, 200])
            ax.set_yticks([0, 150, 300])
            ax.set_xlabel("x (μm)")
            if c_i == 0:
                ax.set_ylabel("Transverse y (μm)")

        im_pom_ref, im_tips_ref, im_ps_ref = im_p, im_c, im_b

    cax1 = fig.add_axes([0.08, 0.045, 0.25, 0.016])
    cb1 = fig.colorbar(im_pom_ref, cax=cax1, orientation="horizontal")
    cb1.set_label("Crossed-polarizer POM intensity (0–1)", fontsize=6.1)
    cb1.ax.tick_params(labelsize=5.8)

    cax2 = fig.add_axes([0.395, 0.045, 0.25, 0.016])
    cb2 = fig.colorbar(im_tips_ref, cax=cax2, orientation="horizontal")
    cb2.set_label("Top (001) TIPS-Pentacene (nm)", fontsize=6.1)
    cb2.ax.tick_params(labelsize=5.8)

    cax3 = fig.add_axes([0.71, 0.045, 0.25, 0.016])
    cb3 = fig.colorbar(im_ps_ref, cax=cax3, orientation="horizontal")
    cb3.set_label("Bottom SiO₂ PS layer (nm)", fontsize=6.1)
    cb3.ax.tick_params(labelsize=5.8)

    save_pub_figure(
        fig,
        fig_dir / "tips_osc_fig2_200x300_2to3_steady_vs_oscillating_pom_and_bilayer",
        exclude_axes=[cax1, cax2, cax3],
    )
    plt.close(fig)


def render_fig3_phase_diagram_and_ps4p5(summary: dict, c8_summary: dict, prof_dir: Path, fig_dir: Path) -> None:
    """Figure 3: Parametric (A_osc, f_osc) threshold map (TIPS vs C8) & elevated-PS 4.5 mg/mL buried dielectric smoothing."""
    w_fig = 7.087
    left, right, wspace = 0.084, 0.982, 0.41
    w_col = w_fig * (right - left) / (4.0 + 3.0 * wspace)
    h_row0 = w_col * 1.50
    h_row1 = 1.54
    h_mean = 0.5 * (h_row0 + h_row1)
    hspace = 0.52
    grid_h = h_row0 + h_row1 + hspace * h_mean
    h_fig = 5.08
    bottom = 0.115
    top = bottom + grid_h / h_fig

    fig = plt.figure(figsize=(w_fig, h_fig))
    gs = fig.add_gridspec(2, 4, left=left, right=right, bottom=bottom, top=top, wspace=wspace, hspace=hspace, height_ratios=[h_row0, h_row1])
    ax_a = fig.add_subplot(gs[0, 0])
    ax_b = fig.add_subplot(gs[0, 1])
    ax_c = fig.add_subplot(gs[0, 2])
    ax_d = fig.add_subplot(gs[0, 3])
    ax_e = fig.add_subplot(gs[1, 0:2])
    ax_f = fig.add_subplot(gs[1, 2:4])

    d2 = np.load(prof_dir / "tips_osc_200x300_maps_and_spectra.npz")
    runs = summary["runs"]
    c8_runs = c8_summary["runs"]

    top_specs = [
        (ax_a, "t2_200x300_osc_A4_f20", "4 μm, 20 Hz (0.50 mm/s)\nSub-threshold ripples", "a"),
        (ax_b, "t2_200x300_osc_A8_f40", "8 μm, 40 Hz (2.01 mm/s)\nTransition unpinning", "b"),
        (ax_c, "t2_200x300_osc_A16_f40", "16 μm, 40 Hz (4.02 mm/s)\nSmooth ribbon regime", "c"),
        (ax_d, "t2_200x300_osc_A8_f80", "8 μm, 80 Hz (4.02 mm/s)\nHigh-freq ripple-free", "d"),
    ]
    for ax, key, ttl, let in top_specs:
        ax.imshow(d2[f"{key}_top_tips_nm"].astype(np.float32), origin="lower", extent=[0, 200, 0, 300], aspect="equal", cmap="viridis", vmin=0, vmax=16.0, interpolation="bicubic")
        ax.spines["top"].set_visible(True)
        ax.spines["right"].set_visible(True)
        ax.set_xticks([0, 100, 200])
        ax.set_yticks([0, 150, 300])
        ax.set_xlabel("x (μm)")
        if let == "a":
            ax.set_ylabel("Transverse y (μm)")
        ax.set_title(ttl, pad=4.0, fontsize=6.2)
        add_true_aspect_scale_bar(ax, 200.0, 300.0, 50.0)
        add_panel_label(ax, let, dx_pt=-26.0, dy_pt=8.0)

    # Panel e: Universal 2*pi*f*A oscillatory shear-thinning threshold curve (TIPS-Pentacene : PS / TOL vs C8-BTBT : PS / CB)
    t_keys = [
        "t1_200x300_dt2ms_ref",
        "t2_200x300_osc_A4_f20",
        "t2_200x300_osc_A8_f40",
        "t2_200x300_osc_A16_f40",
        "t2_200x300_osc_A8_f80",
        "t2_200x300_osc_A16_f80_seed1",
    ]
    vt_mms = np.array([2.0 * np.pi * runs[k]["f_osc_Hz"] * runs[k]["A_osc_um"] / 1000.0 for k in t_keys])
    ot_idx = np.argsort(vt_mms)
    vt_mms = vt_mms[ot_idx]
    ref_t_coarse = max(runs["t1_200x300_dt2ms_ref"]["peak_psd"], 1e-6)
    ref_t_fine = max(runs["t1_200x300_steady_seed1"]["peak_psd"], 1e-6)
    rel_t_pct = np.array([
        100.0 * min(1.2, runs[t_keys[i]]["peak_psd"] / (ref_t_fine if runs[t_keys[i]]["fv_nx"] >= 260 else ref_t_coarse))
        for i in ot_idx
    ])
    cy_t_pct = np.array([100.0 * runs[t_keys[i]]["mean_cy_factor"] for i in ot_idx])

    c_keys = [
        "v1_200x300_dt2ms_ref",
        "v2_200x300_osc_A4_f20",
        "v2_200x300_osc_A8_f40",
        "v2_200x300_osc_A14_f40",
        "v2_200x300_osc_A8_f80",
        "v2_200x300_osc_A14_f80_seed1",
    ]
    vc_mms = np.array([2.0 * np.pi * c8_runs[k]["f_osc_Hz"] * c8_runs[k]["A_osc_um"] / 1000.0 for k in c_keys])
    oc_idx = np.argsort(vc_mms)
    vc_mms = vc_mms[oc_idx]
    ref_c_coarse = max(c8_runs["v1_200x300_dt2ms_ref"]["peak_psd"], 1e-6)
    ref_c_fine = max(c8_runs["v1_200x300_steady_seed1"]["peak_psd"], 1e-6)
    rel_c_pct = np.array([
        100.0 * min(1.2, c8_runs[c_keys[i]]["peak_psd"] / (ref_c_fine if c8_runs[c_keys[i]]["fv_nx"] >= 260 else ref_c_coarse))
        for i in oc_idx
    ])

    ax_e.plot(vt_mms, rel_t_pct, "-o", color=PAL["terra"], lw=1.55, ms=4.2, label="TIPS : PS residual PSD (% steady)")
    ax_e.plot(vc_mms, rel_c_pct, ":^", color=PAL["plum"], lw=1.25, ms=3.8, label="C8-BTBT : PS residual PSD (% steady)")
    ax_e.plot(vt_mms, cy_t_pct, "--s", color=PAL["blue"], lw=1.40, ms=3.8, label="TIPS : PS Carreau-Yasuda factor (%)")
    ax_e.set_ylim(0.0, 128.0)
    ax_e.set_xlabel("Peak oscillatory stage velocity 2πfA (mm/s)")
    ax_e.set_ylabel("Normalized PSD or CY factor (%)")
    ax_e.set_title("Universal 2πfA unpinning threshold (TIPS vs C8)", pad=4.5, fontsize=6.5)
    ax_e.legend(loc="upper right", handlelength=1.15, borderpad=0.05, labelspacing=0.10)
    add_panel_label(ax_e, "e", dx_pt=-26.0)

    # Panel f: Elevated-PS (4.5 mg/mL, U = 260 um/s) buried bottom-PS dielectric ripple suppression
    x_u0 = d2["t2_200x300_U260_PS4p5_steady_x_um"]
    ps_u0 = d2["t2_200x300_U260_PS4p5_steady_ps_bandpass_nm"]
    x_u1 = d2["t2_200x300_U260_PS4p5_osc_A18_f80Hz_x_um"]
    ps_u1 = d2["t2_200x300_U260_PS4p5_osc_A18_f80Hz_ps_bandpass_nm"]
    r_u0 = runs["t2_200x300_U260_PS4p5_steady"]
    r_u1 = runs["t2_200x300_U260_PS4p5_osc_A18_f80Hz"]
    m_u0 = (x_u0 >= 38.0) & (x_u0 <= 176.0)
    m_u1 = (x_u1 >= 38.0) & (x_u1 <= 176.0)

    ax_f.plot(x_u0[m_u0], ps_u0[m_u0], color=PAL["terra"], lw=1.35, label=f"Steady 260 μm/s PS 4.5 (RMS = {r_u0['ps_ripple_rms_nm']:.3f} nm)")
    ax_f.plot(x_u1[m_u1], ps_u1[m_u1], color=PAL["teal"], lw=1.45, label=f"Oscillating 18 μm / 80 Hz (RMS = {r_u1['ps_ripple_rms_nm']:.3f} nm)")
    ax_f.set_xlim(38.0, 176.0)
    ymax_ps = max(0.24, float(np.max(np.abs(ps_u0[m_u0]))) * 1.65)
    ymin_ps = min(-0.15, -float(np.max(np.abs(ps_u0[m_u0]))) * 1.25)
    ax_f.set_ylim(ymin_ps, ymax_ps)
    ax_f.set_yticks([-0.1, 0.0, 0.1, 0.2] if ymax_ps <= 0.28 else [-0.2, -0.1, 0.0, 0.1, 0.2, 0.3])
    ax_f.set_xlabel("Coating coordinate x (μm)")
    ax_f.set_ylabel("Bottom PS ripple Δd (nm)", labelpad=2.0)
    ax_f.set_title(f"Buried SiO₂/PS ripple smoothing (mean {r_u1['mean_bottom_PS_nm']:.2f} nm)", pad=4.5, fontsize=6.5)
    ax_f.legend(loc="upper right", handlelength=1.15, borderpad=0.06, labelspacing=0.11)
    add_panel_label(ax_f, "f", dx_pt=-26.0)

    save_pub_figure(fig, fig_dir / "tips_osc_fig3_stage_oscillation_phase_diagram_and_ps4p5_smoothing")
    plt.close(fig)


def render_fig4_4mm2_full_flow_jeffery_atlas(summary: dict, prof_dir: Path, fig_dir: Path) -> None:
    """Figure 4: Full 4.0 mm^2 (2,000 x 2,000 um, Exact 1:1) TIPS-Pentacene : PS Two-Layer + Flow + 3D Jeffery Atlas."""
    w_fig = 7.087
    left, right, wspace = 0.088, 0.982, 0.34
    w_col = w_fig * (right - left) / (3.0 + 2.0 * wspace)
    h_sq = w_col
    h_bot = 1.48
    h_mean = (h_sq + h_sq + h_bot) / 3.0
    hspace = 0.44
    grid_h = 2.0 * h_sq + h_bot + 2.0 * hspace * h_mean
    h_fig = 7.38
    bottom = 0.105
    top = bottom + grid_h / h_fig

    fig = plt.figure(figsize=(w_fig, h_fig))
    gs = fig.add_gridspec(3, 3, left=left, right=right, bottom=bottom, top=top, wspace=wspace, hspace=hspace, height_ratios=[h_sq, h_sq, h_bot])

    d4 = np.load(prof_dir / "tips_osc_4mm2_maps_and_spectra.npz")
    ms = summary["runs"]["t3_4mm2_full_steady_ripples"]
    mo = summary["runs"]["t3_4mm2_full_osc_A30_f80Hz"]
    comp4 = summary["mm2_4mm2_comparison"]

    # Row 0: 4.0 mm^2 Steady Stage (Rippled)
    ax_a = fig.add_subplot(gs[0, 0])
    ax_b = fig.add_subplot(gs[0, 1])
    ax_c = fig.add_subplot(gs[0, 2])

    im_pom = ax_a.imshow(d4["t3_4mm2_full_steady_ripples_pom0_malus"].astype(np.float32), origin="lower", extent=[0, 2000, 0, 2000], aspect="equal", cmap="gray", vmin=0, vmax=1, interpolation="bicubic")
    ax_a.set_title(f"4.0 mm² steady POM 0°/90° (1:1)\nCov = {ms['coated_zone_coverage']*100:.1f}% | S2 = {ms['orientation_S2']:.2f}", pad=4.0, fontsize=6.4)
    add_true_aspect_scale_bar(ax_a, 2000.0, 2000.0, 500.0)
    add_panel_label(ax_a, "a", dx_pt=-28.0)

    ax_b.imshow(d4["t3_4mm2_full_steady_ripples_pom45"].astype(np.float32), origin="lower", extent=[0, 2000, 0, 2000], aspect="equal", cmap="gray", vmin=0, vmax=1, interpolation="bicubic")
    ax_b.set_title("4.0 mm² steady POM 45°/135° (1:1)\n3D Jeffery brickwork alignment", pad=4.0, fontsize=6.4)
    add_true_aspect_scale_bar(ax_b, 2000.0, 2000.0, 500.0)
    add_panel_label(ax_b, "b", dx_pt=-26.0)

    im_tips = ax_c.imshow(d4["t3_4mm2_full_steady_ripples_top_tips_nm"].astype(np.float32), origin="lower", extent=[0, 2000, 0, 2000], aspect="equal", cmap="viridis", vmin=0, vmax=16.0, interpolation="bicubic")
    ax_c.set_title(f"4.0 mm² steady top TIPS (nm)\nPeriodic ripples (RMS = {ms['tips_ripple_rms_nm']:.2f} nm)", pad=4.0, fontsize=6.4)
    add_true_aspect_scale_bar(ax_c, 2000.0, 2000.0, 500.0)
    add_panel_label(ax_c, "c", dx_pt=-26.0)

    # Row 1: 4.0 mm^2 Oscillating Stage (Smooth)
    ax_d = fig.add_subplot(gs[1, 0])
    ax_e = fig.add_subplot(gs[1, 1])
    ax_f = fig.add_subplot(gs[1, 2])

    ax_d.imshow(d4["t3_4mm2_full_osc_A30_f80Hz_pom0_malus"].astype(np.float32), origin="lower", extent=[0, 2000, 0, 2000], aspect="equal", cmap="gray", vmin=0, vmax=1, interpolation="bicubic")
    ax_d.set_title(f"4.0 mm² oscillated POM 0°/90°\n30 μm / 80 Hz | Cov = {mo['coated_zone_coverage']*100:.1f}%", pad=4.0, fontsize=6.4)
    add_true_aspect_scale_bar(ax_d, 2000.0, 2000.0, 500.0)
    add_panel_label(ax_d, "d", dx_pt=-28.0)

    im_ps = ax_e.imshow(d4["t3_4mm2_full_osc_A30_f80Hz_bot_ps_nm"].astype(np.float32), origin="lower", extent=[0, 2000, 0, 2000], aspect="equal", cmap="Purples", vmin=0, vmax=7.0, interpolation="bicubic")
    ax_e.set_title(f"4.0 mm² oscillated bottom PS (nm)\nMean = {mo['mean_bottom_PS_nm']:.2f} nm [PS on BOTTOM]", pad=4.0, fontsize=6.4)
    add_true_aspect_scale_bar(ax_e, 2000.0, 2000.0, 500.0)
    add_panel_label(ax_e, "e", dx_pt=-26.0)

    ax_f.imshow(d4["t3_4mm2_full_osc_A30_f80Hz_top_tips_nm"].astype(np.float32), origin="lower", extent=[0, 2000, 0, 2000], aspect="equal", cmap="viridis", vmin=0, vmax=16.0, interpolation="bicubic")
    ax_f.set_title(f"4.0 mm² oscillated top TIPS (nm)\nSmooth film (RMS = {mo['tips_ripple_rms_nm']:.2f} nm)", pad=4.0, fontsize=6.4)
    add_true_aspect_scale_bar(ax_f, 2000.0, 2000.0, 500.0)
    add_panel_label(ax_f, "f", dx_pt=-26.0)

    for idx_a, ax in enumerate((ax_a, ax_b, ax_c, ax_d, ax_e, ax_f)):
        ax.spines["top"].set_visible(True)
        ax.spines["right"].set_visible(True)
        ax.set_xticks([0, 1000, 2000])
        ax.set_yticks([0, 1000, 2000])
        ax.set_xlabel("x (μm)")
        if idx_a in (0, 3):
            ax.set_ylabel("y (μm)")

    # Row 2: Quantitative 4.0 mm^2 longitudinal ripple profile (cols 0:2) + spatial FFT PSD (col 2)
    ax_g = fig.add_subplot(gs[2, 0:2])
    ax_h = fig.add_subplot(gs[2, 2])

    x4 = d4["t3_4mm2_full_steady_ripples_x_um"]
    bp_s4 = d4["t3_4mm2_full_steady_ripples_tips_bandpass_nm"]
    bp_o4 = d4["t3_4mm2_full_osc_A30_f80Hz_tips_bandpass_nm"]
    sec = (x4 >= 400.0) & (x4 <= 1200.0)
    ax_g.plot(x4[sec], bp_s4[sec], color=PAL["terra"], lw=1.35, label="Steady stage (4.0 mm², viscoelastic ripples)")
    ax_g.plot(x4[sec], bp_o4[sec], color=PAL["teal"], lw=1.45, label="Stage oscillation (30 μm, 80 Hz, smooth)")
    ax_g.set_xlim(400.0, 1200.0)
    amp_g = max(1.0, float(np.max(np.abs(bp_s4[sec]))) * 2.15)
    lim_g = 1.5 if amp_g <= 1.55 else float(np.ceil(amp_g))
    ax_g.set_ylim(-lim_g, lim_g)
    ax_g.set_xlabel("Millimeter coating coordinate x (μm)")
    ax_g.set_ylabel("Ripple Δd (nm)")
    ax_g.set_title("Millimeter-scale longitudinal TIPS-Pentacene ripple profile (400–1,200 μm)", pad=4.5, fontsize=6.6)
    ax_g.legend(loc="upper right", handlelength=1.2, borderpad=0.06, labelspacing=0.12)
    add_panel_label(ax_g, "g", dx_pt=-28.0)

    fq4 = d4["t3_4mm2_full_steady_ripples_fft_freqs_inv_um"]
    psd_s4 = np.maximum(d4["t3_4mm2_full_steady_ripples_fft_psd"], 1e-4)
    psd_o4 = np.maximum(d4["t3_4mm2_full_osc_A30_f80Hz_fft_psd"], 1e-4)
    v4 = (fq4 >= 0.008) & (fq4 <= 0.10)
    ax_h.semilogy(fq4[v4], psd_s4[v4], color=PAL["terra"], lw=1.35, label="Steady 4.0 mm²")
    ax_h.semilogy(fq4[v4], psd_o4[v4], color=PAL["teal"], lw=1.35, label="Oscillated 80 Hz")
    ax_h.set_xlim(0.008, 0.10)
    ax_h.set_ylim(1e-4, max(100.0, float(psd_s4[v4].max()) * 45.0))
    style_unicode_log_yaxis(ax_h, [-4, -3, -2, -1, 0, 1, 2])
    ax_h.set_xlabel("kx (μm⁻¹)")
    ax_h.set_ylabel("Ripple PSD (nm²)")
    ax_h.set_title(f"4.0 mm² FFT ({comp4['psd_suppression_pct']:.2f}% drop)", pad=4.5, fontsize=6.5)
    ax_h.legend(loc="upper right", handlelength=1.1, borderpad=0.05, labelspacing=0.10)
    add_panel_label(ax_h, "h", dx_pt=-26.0)

    cax1 = fig.add_axes([0.08, 0.036, 0.25, 0.013])
    cb1 = fig.colorbar(im_pom, cax=cax1, orientation="horizontal")
    cb1.set_label("Crossed-polarizer POM intensity (0–1)", fontsize=6.1)
    cb1.ax.tick_params(labelsize=5.8)

    cax2 = fig.add_axes([0.395, 0.036, 0.25, 0.013])
    cb2 = fig.colorbar(im_tips, cax=cax2, orientation="horizontal")
    cb2.set_label("Top TIPS-Pentacene (nm)", fontsize=6.1)
    cb2.ax.tick_params(labelsize=5.8)

    cax3 = fig.add_axes([0.71, 0.036, 0.25, 0.013])
    cb3 = fig.colorbar(im_ps, cax=cax3, orientation="horizontal")
    cb3.set_label("Bottom PS (nm)", fontsize=6.1)
    cb3.ax.tick_params(labelsize=5.8)

    save_pub_figure(
        fig,
        fig_dir / "tips_osc_fig4_4mm2_1to1_full_flow_jeffery_steady_vs_oscillating_atlas",
        exclude_axes=[cax1, cax2, cax3],
    )
    plt.close(fig)


def main() -> None:
    summary = json.loads((HERE / "tips_viscoelastic_osc_summary.json").read_text(encoding="utf-8"))
    c8_summary = json.loads((HERE.parent / "viscoelastic_ripples_and_stage_oscillation" / "viscoelastic_osc_summary.json").read_text(encoding="utf-8"))
    prof_dir = HERE / "profiles"
    fig_dir = HERE / "figures"
    fig_dir.mkdir(parents=True, exist_ok=True)

    render_fig1_mechanism_and_cross_system(summary, c8_summary, prof_dir, fig_dir)
    render_fig2_200x300_2to3_comparison(summary, prof_dir, fig_dir)
    render_fig3_phase_diagram_and_ps4p5(summary, c8_summary, prof_dir, fig_dir)
    render_fig4_4mm2_full_flow_jeffery_atlas(summary, prof_dir, fig_dir)
    print("ALL 4 TIPS-PENTACENE : PS PUBLICATION FIGURES RENDERED AND 1.5-PT ALIGNMENT VERIFIED!", flush=True)


if __name__ == "__main__":
    main()
