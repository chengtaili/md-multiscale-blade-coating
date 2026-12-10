#!/usr/bin/env python3
"""
Publication Figure Suite (Python / Matplotlib exclusive track) for First-Principles
MD -> MOOSE (v16 -> v17 -> v18) Re-Derivation & Verification of C8-BTBT : PS-192k
Vertical Phase Separation (PS Bottom / C8-BTBT Top) and Crossed-Polarizer POM.

Generates five 180-mm (7.087-in) 600-dpi multi-panel figures (.svg, .pdf, .png, .tiff)
with mandatory 1.5-pt render-time panel-alignment verification:
  1. c8_fig1_ps_bottom_c8_top_stratification
  2. c8_fig2_pom_extinction_and_underlayer
  3. c8_fig3_process_window_pom_regimes
  4. c8_fig4_ps_blend_and_gap_pom
  5. c8_fig5_tu_phase_map_and_ps_continuity
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import List

import matplotlib as mpl
import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import BoundaryNorm, ListedColormap

from audit_panel_alignment import require_matplotlib_panel_alignment


mpl.rcParams.update(
    {
        "font.family": "sans-serif",
        "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica", "sans-serif"],
        "svg.fonttype": "none",
        "pdf.fonttype": 42,
        "font.size": 7.2,
        "axes.labelsize": 7.8,
        "axes.titlesize": 7.6,
        "xtick.labelsize": 6.8,
        "ytick.labelsize": 6.8,
        "legend.fontsize": 6.2,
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
    "plum": "#7A4E78",
    "light_ps": "#DCE7F3",
    "light_c8": "#DCEEE8",
}


def add_panel_label(ax: plt.Axes, letter: str, dx_pt: float = -35.0, dy_pt: float = 8.0) -> None:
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


def save_pub_figure(
    fig: plt.Figure,
    out_stem: Path,
    exclude_axes: List[plt.Axes] | None = None,
    export_dpi: int = 600,
) -> None:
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


def add_scale_bar(ax: plt.Axes, length_um: float = 30.0) -> None:
    plate = mpatches.Rectangle(
        (146.0, 4.0),
        49.0,
        21.0,
        facecolor="#101216",
        edgecolor="none",
        alpha=0.82,
        zorder=4,
    )
    ax.add_patch(plate)
    x0 = 170.5 - 0.5 * length_um
    x1 = 170.5 + 0.5 * length_um
    ax.plot([x0, x1], [9.0, 9.0], color="#FFFFFF", lw=2.2, solid_capstyle="butt", zorder=5)
    ax.text(
        170.5,
        13.2,
        f"{int(length_um)} μm",
        color="#FFFFFF",
        fontsize=6.3,
        fontweight="bold",
        ha="center",
        va="bottom",
        zorder=5,
    )


def build_full_bilayer_profile(prof_npz: np.lib.npyio.NpzFile, rec: dict):
    """Construct complete dry-equivalent z = 0 .. 14.0 nm solid profile (PS bottom + C8-BTBT top)."""
    z_liq = np.asarray(prof_npz["z_nm"], dtype=float)
    phi_c8 = np.asarray(prof_npz["phi_C8"], dtype=float)
    phi_ps = np.asarray(prof_npz["phi_PS"], dtype=float)
    sol_tot = np.maximum(phi_c8 + phi_ps, 1e-12)
    c8_sol_frac = phi_c8 / sol_tot
    ps_sol_frac = phi_ps / sol_tot

    crystal_c8_nm = float(rec["crystal_C8_nm"])
    sub_dry_nm = float(rec["liquid_C8_nm"]) + float(rec["PS_nm"])
    z_sub = z_liq * (sub_dry_nm / max(float(z_liq[-1]), 1e-9)) if len(z_liq) > 0 else z_liq

    if crystal_c8_nm > 0.05:
        z_top_start = float(z_sub[-1])
        z_full = np.concatenate([z_sub, [z_top_start + 0.01, z_top_start + crystal_c8_nm]])
        c8_full = np.concatenate([c8_sol_frac, [1.0, 1.0]])
        ps_full = np.concatenate([ps_sol_frac, [0.0, 0.0]])
    else:
        z_full = z_sub
        c8_full = c8_sol_frac
        ps_full = ps_sol_frac
    return z_full, c8_full, ps_full


def render_fig1_ps_bottom_c8_top(summary: dict, prof_dir: Path, fig_dir: Path) -> None:
    """Figure 1: Vertical PS-bottom / (001) C8-BTBT-top phase separation (v16 -> v17)."""
    fig = plt.figure(figsize=(7.087, 5.35))
    gs = fig.add_gridspec(2, 2, left=0.095, right=0.980, bottom=0.095, top=0.940, wspace=0.33, hspace=0.41)
    ax_a = fig.add_subplot(gs[0, 0])
    ax_b = fig.add_subplot(gs[0, 1])
    ax_c = fig.add_subplot(gs[1, 0])
    ax_d = fig.add_subplot(gs[1, 1])

    v17_res = summary["v17_vertical_bilayer_results"]
    v17_abl = summary["v17_grid_and_mechanism_ablations"]
    b17 = v17_res["T40_U300_g10_ps3"]

    # Panel a: Drying & top-crystallization kinetics at 40 C, 300 um/s
    base_npz = np.load(prof_dir / "v17_baseline_OH_z_and_traj.npz")
    t_s = base_npz["traj_time"]
    c_t = base_npz["traj_crystal_C8_nm"]
    l_t = base_npz["traj_liquid_L_nm"]
    t_cryst = float(b17["cryst_onset_s"])
    t_win_min = max(0.0, t_cryst - 0.35)
    t_win_max = min(float(t_s[-1]), t_cryst + 0.95)
    mask_t = (t_s >= t_win_min) & (t_s <= t_win_max)

    l_plot = np.where(l_t <= 21.5, l_t, np.nan)
    ax_a.plot(t_s[mask_t], c_t[mask_t], "-", color=PAL["teal"], lw=1.8, label="Top (001) C8-BTBT crystal C(t)")
    ax_a.plot(t_s[mask_t], l_plot[mask_t], "--", color=PAL["blue"], lw=1.6, label="Bottom PS-rich layer L(t)")
    ax_a.vlines(t_cryst, 0.0, 21.5, colors=PAL["terra"], linestyles=":", lw=1.1, label=f"Top cryst. onset ({t_cryst:.2f} s)")
    ax_a.set_xlim(t_win_min, t_win_max)
    ax_a.set_ylim(0.0, 26.5)
    ax_a.set_xlabel("Evaporation time t (s)")
    ax_a.set_ylabel("Layer thickness (nm)")
    ax_a.set_title("Top crystallization & vitrification kinetics", pad=6.0)
    ax_a.legend(loc="upper right", handlelength=1.4, borderpad=0.12, labelspacing=0.18, fontsize=6.0)
    add_panel_label(ax_a, "a")

    # Panel b (Hero): Vertical z (nm) vs solid composition showing PS bottom (0-3.7 nm) / C8-BTBT top (3.7-14.0 nm)
    c_nm = float(b17["crystal_C8_nm"])
    l_nm = float(b17["liquid_C8_nm"]) + float(b17["PS_nm"])
    z_full, c8_full, ps_full = build_full_bilayer_profile(base_npz, b17)

    liq_npz = np.load(prof_dir / "v17_abl_liquid_only_no_cryst.npz")
    z_liq_ctrl, c8_liq_ctrl, _ = build_full_bilayer_profile(liq_npz, v17_abl["liquid_only_no_cryst"])

    skin_npz = np.load(prof_dir / "v17_abl_legacy_unscaled_ps_skin.npz")
    z_skin, c8_skin, _ = build_full_bilayer_profile(skin_npz, v17_abl["legacy_unscaled_ps_skin"])

    ax_b.axhspan(0.0, l_nm, color=PAL["light_ps"], alpha=0.55)
    ax_b.axhspan(l_nm, l_nm + c_nm, color=PAL["light_c8"], alpha=0.48)
    ax_b.axhline(l_nm, color=PAL["slate"], ls=":", lw=0.9)

    ax_b.plot(ps_full, z_full, "-", color=PAL["blue"], lw=1.8, label=f"Bottom PS fraction (0–{l_nm:.1f} nm)")
    ax_b.plot(c8_full, z_full, "-", color=PAL["teal"], lw=1.9, label=f"Top C8-BTBT fraction ({l_nm:.1f}–{l_nm+c_nm:.1f} nm)")
    ax_b.plot(c8_liq_ctrl, z_liq_ctrl, "--", color=PAL["gold"], lw=1.3, label="No-cryst. liquid C8 control")
    ax_b.plot(c8_skin, z_skin, "-.", color=PAL["terra"], lw=1.3, label="Unscaled top-PS-skin failure")

    ax_b.text(0.47, 0.5 * l_nm, f"Bottom PS ({b17['bottom_PS_purity']*100:.1f}%)", fontsize=6.1, fontweight="bold", color=PAL["blue"], ha="center", va="center")
    ax_b.text(0.47, l_nm + 0.48 * c_nm, f"Top (001) C8-BTBT ({c_nm:.1f} nm)", fontsize=6.2, fontweight="bold", color=PAL["teal"], ha="center", va="center")

    ax_b.set_xlim(-0.03, 1.04)
    ax_b.set_ylim(0.0, 21.8)
    ax_b.set_xlabel("Dry solid volume fraction")
    ax_b.set_ylabel("Height above SiO₂ substrate z (nm)")
    ax_b.set_title("PS-bottom / C8-BTBT-top phase separation", pad=6.0)
    ax_b.legend(loc="upper right", handlelength=1.3, borderpad=0.10, labelspacing=0.15, fontsize=5.9)
    add_panel_label(ax_b, "b")

    # Panel c: Speed scaling of dry PS-bottom & C8-BTBT-top bilayer (40 C, U = 100..1000 um/s)
    u_list = [100, 150, 200, 250, 300, 450, 600, 1000]
    tot_h = [v17_res[f"T40_U{u}_g10_ps3"]["total_height_nm"] for u in u_list]
    top_c8 = [v17_res[f"T40_U{u}_g10_ps3"]["crystal_C8_nm"] for u in u_list]
    bot_ps = [v17_res[f"T40_U{u}_g10_ps3"]["liquid_L_nm"] for u in u_list]

    ax_c.axvspan(200.0, 320.0, color="#EBF3F0", alpha=0.8, label="Single-crystal ribbon window")
    ax_c.plot(u_list, tot_h, "s-", color=PAL["slate"], lw=1.4, ms=3.8, label="Total dry bilayer (C8 + PS)")
    ax_c.plot(u_list, top_c8, "o-", color=PAL["teal"], lw=1.7, ms=4.2, label="Top (001) C8-BTBT crystal")
    ax_c.plot(u_list, bot_ps, "^--", color=PAL["blue"], lw=1.5, ms=4.0, label="Bottom vitrified PS layer")
    ax_c.set_xlim(70.0, 1040.0)
    ax_c.set_ylim(0.0, max(tot_h) * 1.30)
    ax_c.set_xlabel("Blade coating speed U (μm/s)")
    ax_c.set_ylabel("Dry layer thickness (nm)")
    ax_c.set_title("Bilayer thickness across coating speeds", pad=6.0)
    ax_c.legend(loc="upper right", handlelength=1.3, borderpad=0.12, labelspacing=0.16, fontsize=5.9)
    add_panel_label(ax_c, "c")

    # Panel d: Nz mesh convergence (16, 32, 64, 96) & substrate/MW ablations (zero-baseline bars)
    cases_d = [
        ("Nz16", "Nz=16\n(≡Si–OH)"),
        ("Nz32", "Nz=32\n(≡Si–OH)"),
        ("Nz64", "Nz=64\n(≡Si–OH)"),
        ("Nz96", "Nz=96\n(≡Si–OH)"),
        ("hydrophobic_Me", "PS-192k\n(≡Si–OCH₃)"),
        ("PS5_oligomer_inverted", "PS-5 olig.\n(inverted)"),
    ]
    xd = np.arange(len(cases_d))
    pur_d = [v17_abl[k]["bottom_PS_purity"] for k, _ in cases_d]
    cry_d = [v17_abl[k]["crystallized_C8_frac"] for k, _ in cases_d]
    wd = 0.35
    ax_d.bar(xd - 0.5 * wd, pur_d, width=wd, color=PAL["blue"], alpha=0.88, label="Bottom PS purity")
    ax_d.bar(xd + 0.5 * wd, cry_d, width=wd, color=PAL["teal"], alpha=0.88, label="Top crystallized C8 fraction")
    ax_d.set_xticks(xd)
    ax_d.set_xticklabels([lbl for _, lbl in cases_d], fontsize=6.0)
    ax_d.set_ylim(0.0, 1.25)
    ax_d.set_ylabel("Dimensionless bilayer metric")
    ax_d.set_title("Vertical mesh convergence & MD controls", pad=6.0)
    ax_d.legend(loc="upper right", handlelength=1.3, borderpad=0.12, labelspacing=0.18, fontsize=6.0)
    add_panel_label(ax_d, "d")

    save_pub_figure(fig, fig_dir / "c8_fig1_ps_bottom_c8_top_stratification")
    plt.close(fig)


def render_fig2_pom_extinction(summary: dict, prof_dir: Path, fig_dir: Path) -> None:
    """Figure 2 (POM Main Fig 1): Orientation, POM 0°/90° extinction, POM 45°/135° brightness & 1000 um/s breakup."""
    fig = plt.figure(figsize=(7.087, 5.45))
    gs = fig.add_gridspec(2, 2, left=0.085, right=0.980, bottom=0.155, top=0.940, wspace=0.28, hspace=0.40)
    axes = [fig.add_subplot(gs[r, c]) for r in range(2) for c in range(2)]

    v18 = summary["v18_2d_pom_and_underlayer_results"]
    b_rec = v18["rep_T40_U300_s3"]
    f_rec = v18["tu_T40_U1000"]

    u300_sxs = [v18[f"rep_T40_U300_s{i}"]["final"]["nematic_Sx"] for i in (1, 2, 3)]
    sx_mean, sx_sd = float(np.mean(u300_sxs)), float(np.std(u300_sxs, ddof=1))

    d300 = np.load(prof_dir / "v18_2d_rep_T40_U300_s3.npz")
    d1000 = np.load(prof_dir / "v18_2d_tu_T40_U1000.npz")

    # Panel a: [100] Orientation map theta (deg) wrapped to [-90, +90] under 2-fold symmetry
    ax_a = axes[0]
    eta300 = d300["eta"]
    theta_wrapped = ((np.asarray(d300["theta_deg"], dtype=float) + 90.0) % 180.0) - 90.0
    theta300 = np.ma.masked_where(eta300 < 0.5, theta_wrapped)
    cmap_th = plt.get_cmap("coolwarm").copy()
    cmap_th.set_bad(color="#15171C")
    im_th = ax_a.imshow(
        theta300,
        origin="lower",
        extent=[0.0, 200.0, 0.0, 100.0],
        aspect="auto",
        cmap=cmap_th,
        vmin=-35.0,
        vmax=35.0,
    )
    gid = d300["grain_id"]
    gb = np.zeros_like(gid, dtype=bool)
    gb[:, 1:] |= (gid[:, 1:] != gid[:, :-1]) & (eta300[:, 1:] >= 0.5) & (eta300[:, :-1] >= 0.5)
    gb[1:, :] |= (gid[1:, :] != gid[:-1, :]) & (eta300[1:, :] >= 0.5) & (eta300[:-1, :] >= 0.5)
    if np.any(gb):
        ys, xs = np.where(gb)
        ax_a.scatter((xs + 0.5) * 0.5, (ys + 0.5) * 0.5, s=0.18, c="#111111", alpha=0.65, linewidths=0)
    ps_u = b_rec["morphology"]["ps_under_crystal_mean_nm"]
    ax_a.set_title(f"300 μm/s [100] angle θ | PS under C8 = {ps_u:.2f} nm", pad=5.5)
    add_scale_bar(ax_a, 30.0)
    add_panel_label(ax_a, "a")

    # Shared POM normalization across Panels b, c, d so extinction vs brightness is strictly physical
    vmax_pom = max(
        float(np.percentile(d300["pom_45deg"], 99.5)),
        float(np.percentile(d1000["pom_45deg"], 99.5)),
        0.55,
    )

    # Panel b: 300 um/s POM 0°/90° (dark extinction)
    ax_b = axes[1]
    im_pom = ax_b.imshow(
        d300["pom_0deg"],
        origin="lower",
        extent=[0.0, 200.0, 0.0, 100.0],
        aspect="auto",
        cmap="inferno",
        vmin=0.0,
        vmax=vmax_pom,
    )
    ext_ratio = b_rec["morphology"]["pom45_over_pom0_extinction_ratio"]
    ax_b.set_title(f"300 μm/s POM 0°/90° (dark, {ext_ratio:.1f}× extinction)", pad=5.5)
    add_scale_bar(ax_b, 30.0)
    add_panel_label(ax_b, "b")

    # Panel c: 300 um/s POM 45°/135° (bright aligned ribbons)
    ax_c = axes[2]
    ax_c.imshow(
        d300["pom_45deg"],
        origin="lower",
        extent=[0.0, 200.0, 0.0, 100.0],
        aspect="auto",
        cmap="inferno",
        vmin=0.0,
        vmax=vmax_pom,
    )
    ax_c.set_title(f"300 μm/s POM 45°/135° | Sx = {sx_mean:+.2f} ± {sx_sd:.2f}", pad=5.5)
    add_scale_bar(ax_c, 30.0)
    add_panel_label(ax_c, "c")

    # Panel d: 1000 um/s POM 45°/135° (polycrystalline breakup)
    ax_d = axes[3]
    ax_d.imshow(
        d1000["pom_45deg"],
        origin="lower",
        extent=[0.0, 200.0, 0.0, 100.0],
        aspect="auto",
        cmap="inferno",
        vmin=0.0,
        vmax=vmax_pom,
    )
    sx1000 = f_rec["final"]["nematic_Sx"]
    ng1000 = f_rec["morphology"]["major_grain_count"]
    ax_d.set_title(f"1,000 μm/s POM 45°/135° | Sx = {sx1000:+.2f} ({ng1000} grains)", pad=5.5)
    add_scale_bar(ax_d, 30.0)
    add_panel_label(ax_d, "d")

    for ax in axes:
        ax.spines["top"].set_visible(True)
        ax.spines["right"].set_visible(True)
        ax.set_xticks([0, 50, 100, 150, 200])
        ax.set_yticks([0, 25, 50, 75, 100])
        ax.set_xlabel("Coating direction x (μm)")
        ax.set_ylabel("Transverse y (μm)")

    cax_th = fig.add_axes([0.115, 0.055, 0.345, 0.018])
    cb1 = fig.colorbar(im_th, cax=cax_th, orientation="horizontal")
    cb1.set_label("[100] orientation angle θ (deg)", fontsize=6.6)
    cb1.ax.tick_params(labelsize=6.2)

    cax_pm = fig.add_axes([0.585, 0.055, 0.355, 0.018])
    cb2 = fig.colorbar(im_pom, cax=cax_pm, orientation="horizontal")
    cb2.set_label("Crossed-polarizer POM intensity (a.u.)", fontsize=6.6)
    cb2.ax.tick_params(labelsize=6.2)

    save_pub_figure(fig, fig_dir / "c8_fig2_pom_extinction_and_underlayer", exclude_axes=[cax_th, cax_pm])
    plt.close(fig)


def render_fig3_process_window_pom(summary: dict, prof_dir: Path, fig_dir: Path) -> None:
    """Figure 3 (POM Main Fig 2): Four processing-window regimes in POM 45°/135° across (T, U)."""
    fig = plt.figure(figsize=(7.087, 5.45))
    gs = fig.add_gridspec(2, 2, left=0.085, right=0.980, bottom=0.155, top=0.940, wspace=0.28, hspace=0.40)
    axes = [fig.add_subplot(gs[r, c]) for r in range(2) for c in range(2)]

    v18 = summary["v18_2d_pom_and_underlayer_results"]
    specs = [
        ("tu_T30_U200", "a", "30 °C, 200 μm/s (low-T dense ribbons)"),
        ("rep_T40_U300_s3", "b", "40 °C, 300 μm/s (aligned bilayer window)"),
        ("tu_T40_U1000", "c", "40 °C, 1,000 μm/s (Landau–Levich mosaic)"),
        ("tu_T60_U300", "d", "60 °C, 300 μm/s (high-T thermal quench)"),
    ]
    arrays = {k: np.load(prof_dir / f"v18_2d_{k}.npz")["pom_45deg"] for k, _, _ in specs}
    vmax_all = max([float(np.percentile(arr, 99.5)) for arr in arrays.values()] + [0.55])

    im_last = None
    for ax, (jk, let, label_prefix) in zip(axes, specs):
        rec = v18[jk]
        sx_v = rec["final"]["nematic_Sx"]
        cov_v = rec["final"]["crystal_coverage"] * 100.0
        im_last = ax.imshow(
            arrays[jk],
            origin="lower",
            extent=[0.0, 200.0, 0.0, 100.0],
            aspect="auto",
            cmap="inferno",
            vmin=0.0,
            vmax=vmax_all,
        )
        ax.spines["top"].set_visible(True)
        ax.spines["right"].set_visible(True)
        ax.set_xticks([0, 50, 100, 150, 200])
        ax.set_yticks([0, 25, 50, 75, 100])
        ax.set_xlabel("Coating direction x (μm)")
        ax.set_ylabel("Transverse y (μm)")
        ax.set_title(f"{label_prefix}\nSx = {sx_v:+.2f}, cov = {cov_v:.0f}%", pad=4.5, fontsize=7.1)
        add_scale_bar(ax, 30.0)
        add_panel_label(ax, let, dy_pt=10.0)

    cax = fig.add_axes([0.28, 0.052, 0.48, 0.018])
    cb = fig.colorbar(im_last, cax=cax, orientation="horizontal")
    cb.set_label("Diagonal crossed-polarizer POM 45°/135° intensity (a.u.)", fontsize=6.7)
    cb.ax.tick_params(labelsize=6.2)

    save_pub_figure(fig, fig_dir / "c8_fig3_process_window_pom_regimes", exclude_axes=[cax])
    plt.close(fig)


def render_fig4_ps_blend_and_gap_pom(summary: dict, prof_dir: Path, fig_dir: Path) -> None:
    """Figure 4 (POM + PS-Blend Main Fig 3): PS blend phase separation curve + gap & high-PS POM 45°/135°."""
    fig = plt.figure(figsize=(7.087, 5.45))
    gs = fig.add_gridspec(2, 2, left=0.092, right=0.980, bottom=0.155, top=0.940, wspace=0.31, hspace=0.40)
    ax_a = fig.add_subplot(gs[0, 0])
    ax_b = fig.add_subplot(gs[0, 1])
    ax_c = fig.add_subplot(gs[1, 0])
    ax_d = fig.add_subplot(gs[1, 1])

    v17 = summary["v17_vertical_bilayer_results"]
    v18 = summary["v18_2d_pom_and_underlayer_results"]

    # Panel a: PS concentration sweep (0.25 .. 7.0 mg/mL PS with 10 mg/mL C8-BTBT)
    ps_concs = [0.25, 1.0, 2.0, 3.0, 5.0, 7.0]
    c8_v17 = []
    ps_v17 = []
    ps_under_v18 = []
    cov10_v18 = []
    for c in ps_concs:
        tag = str(c).replace(".", "p")
        r17 = v17[f"T40_U300_g10_ps{tag}"]
        r18 = v18[f"ps_{tag}"]
        c8_v17.append(r17["crystal_C8_nm"])
        ps_v17.append(r17["liquid_L_nm"])
        ps_under_v18.append(r18["morphology"]["ps_under_crystal_mean_nm"])
        cov10_v18.append(10.0 * r18["final"]["crystal_coverage"])

    ax_a.plot(ps_concs, c8_v17, "o-", color=PAL["teal"], lw=1.7, ms=4.2, label="Top (001) C8-BTBT (v17)")
    ax_a.plot(ps_concs, ps_v17, "s--", color=PAL["blue"], lw=1.5, ms=3.8, label="Bottom PS layer (v17)")
    ax_a.plot(ps_concs, ps_under_v18, "^-", color=PAL["plum"], lw=1.5, ms=4.0, label="2D PS under C8 (v18)")
    ax_a.plot(ps_concs, cov10_v18, "d:", color=PAL["terra"], lw=1.3, ms=3.8, label="10 × 2D crystal coverage")
    ax_a.set_xlim(0.0, 7.35)
    ax_a.set_ylim(0.0, 19.8)
    ax_a.set_xlabel("PS-192k concentration (mg/mL)")
    ax_a.set_ylabel("Thickness (nm) or 10 × coverage")
    ax_a.set_title("PS-bottom / C8-top blend scaling\n(40 °C, 300 μm/s, g = 10 μm)", pad=4.5, fontsize=7.0)
    ax_a.legend(loc="upper left", handlelength=1.25, borderpad=0.10, labelspacing=0.14, fontsize=5.8)
    add_panel_label(ax_a, "a", dy_pt=10.0)

    pom_specs = [
        (ax_b, "gap_5", "T40_U300_g5_ps3", "b", "Gap g = 5 μm POM 45°/135°"),
        (ax_c, "gap_50", "T40_U300_g50_ps3", "c", "Gap g = 50 μm POM 45°/135°"),
        (ax_d, "ps_7p0", "T40_U300_g10_ps7p0", "d", "High PS (7 mg/mL) POM 45°/135°"),
    ]
    pom_arrs = {jk: np.load(prof_dir / f"v18_2d_{jk}.npz")["pom_45deg"] for _, jk, _, _, _ in pom_specs}
    vmax_p = max([float(np.percentile(a, 99.5)) for a in pom_arrs.values()] + [0.55])

    im_last = None
    for ax, jk, k17, let, t_pref in pom_specs:
        r18 = v18[jk]
        r17 = v17[k17]
        im_last = ax.imshow(
            pom_arrs[jk],
            origin="lower",
            extent=[0.0, 200.0, 0.0, 100.0],
            aspect="auto",
            cmap="inferno",
            vmin=0.0,
            vmax=vmax_p,
        )
        ax.spines["top"].set_visible(True)
        ax.spines["right"].set_visible(True)
        ax.set_xticks([0, 50, 100, 150, 200])
        ax.set_yticks([0, 25, 50, 75, 100])
        ax.set_xlabel("Coating direction x (μm)")
        ax.set_ylabel("Transverse y (μm)")
        ps_u = r18["morphology"]["ps_under_crystal_mean_nm"]
        c8_t = r17["crystal_C8_nm"]
        ax.set_title(f"{t_pref}\nC8 = {c8_t:.1f} nm, PS under C8 = {ps_u:.1f} nm", pad=4.5, fontsize=7.0)
        add_scale_bar(ax, 30.0)
        add_panel_label(ax, let, dy_pt=10.0)

    cax = fig.add_axes([0.28, 0.052, 0.48, 0.018])
    cb = fig.colorbar(im_last, cax=cax, orientation="horizontal")
    cb.set_label("Diagonal crossed-polarizer POM 45°/135° intensity (a.u.)", fontsize=6.7)
    cb.ax.tick_params(labelsize=6.2)

    save_pub_figure(fig, fig_dir / "c8_fig4_ps_blend_and_gap_pom", exclude_axes=[cax])
    plt.close(fig)


def render_fig5_tu_phase_map(summary: dict, fig_dir: Path) -> None:
    """Figure 5 (Main Fig 4 / Phase Map): 25-point (T, U) regime map, Sx heatmap, scaling & PS continuity."""
    fig = plt.figure(figsize=(7.087, 5.45))
    gs = fig.add_gridspec(2, 2, left=0.095, right=0.980, bottom=0.150, top=0.940, wspace=0.33, hspace=0.41)
    ax_a = fig.add_subplot(gs[0, 0])
    ax_b = fig.add_subplot(gs[0, 1])
    ax_c = fig.add_subplot(gs[1, 0])
    ax_d = fig.add_subplot(gs[1, 1])

    v17 = summary["v17_vertical_bilayer_results"]
    v18 = summary["v18_2d_pom_and_underlayer_results"]
    t_grid = [30, 35, 40, 50, 60]
    u_grid = [100, 200, 300, 600, 1000]

    reg_code_map = {"aligned_ribbon_window": 2, "impinged_polycrystal": 1, "quenched_incomplete": 0}
    reg_mat = np.zeros((len(t_grid), len(u_grid)), dtype=int)
    sx_mat = np.zeros((len(t_grid), len(u_grid)), dtype=float)

    for it, tc in enumerate(t_grid):
        for iu, u in enumerate(u_grid):
            rec = v18[f"tu_T{tc}_U{u}"]
            reg_str = rec.get("ensemble_3seed_regime", rec["regime"])
            reg_mat[it, iu] = reg_code_map[reg_str]
            sx_val = rec.get("ensemble_3seed_mean_Sx", rec["final"]["nematic_Sx"])
            cov_val = float(np.mean([v18[f"rep_T40_U300_s{i}"]["final"]["crystal_coverage"] for i in (1, 2, 3)])) if (tc == 40 and u == 300) else rec["final"]["crystal_coverage"]
            sx_mat[it, iu] = cov_val * sx_val

    # Panel a: 25-point (T, U) mechanism regime map with unfilled top legend band
    cmap_reg = ListedColormap(["#F3DFD8", "#E6E8EC", "#D5ECE4"])
    norm_reg = BoundaryNorm([-0.5, 0.5, 1.5, 2.5], cmap_reg.N)
    ax_a.imshow(reg_mat, origin="lower", aspect="auto", extent=[-0.5, 4.5, -0.5, 4.5], cmap=cmap_reg, norm=norm_reg)
    ax_a.axhline(4.5, color="#CCCCCC", lw=0.6)
    markers = {
        2: ("o", PAL["teal"], "Aligned [100]"),
        1: ("s", PAL["slate"], "Polycrystal"),
        0: ("^", PAL["terra"], "Quenched"),
    }
    seen = set()
    for it in range(len(t_grid)):
        for iu in range(len(u_grid)):
            code = int(reg_mat[it, iu])
            mk, col, lbl = markers[code]
            ax_a.plot(iu, it, marker=mk, color=col, ms=5.2, linestyle="None", label=lbl if code not in seen else None)
            seen.add(code)
    ax_a.spines["top"].set_visible(True)
    ax_a.spines["right"].set_visible(True)
    ax_a.set_xlim(-0.5, 4.5)
    ax_a.set_ylim(-0.5, 5.85)
    ax_a.set_xticks(range(len(u_grid)))
    ax_a.set_xticklabels([str(u) for u in u_grid])
    ax_a.set_yticks(range(len(t_grid)))
    ax_a.set_yticklabels([str(t) for t in t_grid])
    ax_a.set_xlabel("Blade coating speed U (μm/s)")
    ax_a.set_ylabel("Stage temperature T (°C)")
    ax_a.set_title("Zero-tuning (T, U) phase diagram", pad=6.0)
    ax_a.legend(loc="upper center", ncol=3, handletextpad=0.25, columnspacing=0.65, borderpad=0.10, fontsize=5.8)
    add_panel_label(ax_a, "a")

    # Panel b: 25-point (T, U) effective crystalline [100] alignment (cov * Sx) heatmap
    im_sx = ax_b.imshow(sx_mat, origin="lower", aspect="auto", cmap="YlGnBu", vmin=0.0, vmax=0.85)
    for it in range(len(t_grid)):
        for iu in range(len(u_grid)):
            val = sx_mat[it, iu]
            txt_col = "#FFFFFF" if val >= 0.45 else "#111111"
            ax_b.text(iu, it, f"{val:.2f}", ha="center", va="center", fontsize=6.0, color=txt_col, fontweight="bold" if val >= 0.45 else "normal")
    ax_b.spines["top"].set_visible(True)
    ax_b.spines["right"].set_visible(True)
    ax_b.set_xticks(range(len(u_grid)))
    ax_b.set_xticklabels([str(u) for u in u_grid])
    ax_b.set_yticks(range(len(t_grid)))
    ax_b.set_yticklabels([str(t) for t in t_grid])
    ax_b.set_xlabel("Blade coating speed U (μm/s)")
    ax_b.set_ylabel("Stage temperature T (°C)")
    ax_b.set_title("Effective [100] ribbon order (cov × Sx)", pad=6.0)
    add_panel_label(ax_b, "b")

    # Panel c: Evaporative (U^-1) to Landau-Levich (U^2/3) bilayer thickness scaling
    for tc, col, mk in ((30, PAL["blue"], "o"), (40, PAL["teal"], "s"), (50, PAL["terra"], "^")):
        h_vals = [v17[f"T{tc}_U{u}_g10_ps3"]["total_height_nm"] for u in u_grid]
        ax_c.loglog(u_grid, h_vals, marker=mk, ls="-", color=col, lw=1.6, ms=4.2, label=f"T = {tc} °C bilayer")
    ax_c.set_ylim(9.2, 68.0)
    ax_c.set_xticks(u_grid)
    ax_c.set_yticks([10, 15, 20, 30, 45, 60])
    ax_c.xaxis.set_major_formatter(mpl.ticker.ScalarFormatter())
    ax_c.xaxis.set_minor_formatter(mpl.ticker.NullFormatter())
    ax_c.yaxis.set_major_formatter(mpl.ticker.ScalarFormatter())
    ax_c.yaxis.set_minor_formatter(mpl.ticker.NullFormatter())
    ax_c.set_xlabel("Blade coating speed U (μm/s)")
    ax_c.set_ylabel("Total dry bilayer thickness (nm)")
    ax_c.set_title("Evaporative to Landau–Levich crossover", pad=6.0)
    ax_c.legend(loc="upper center", handlelength=1.3, borderpad=0.12, labelspacing=0.16, fontsize=6.0)
    add_panel_label(ax_c, "c")

    # Panel d: Bottom PS dielectric passivation continuity at 40 C across U = 100..1000 um/s
    pur_40 = [v17[f"T40_U{u}_g10_ps3"]["bottom_PS_purity"] * 100.0 for u in u_grid]
    cov_40 = [v18[f"tu_T40_U{u}"]["final"]["crystal_coverage"] * 100.0 for u in u_grid]
    ps_ratio_40 = [
        min(100.0, v18[f"tu_T40_U{u}"]["morphology"]["ps_under_crystal_mean_nm"] / max(v17[f"T40_U{u}_g10_ps3"]["liquid_L_nm"], 1e-6) * 100.0)
        for u in u_grid
    ]
    ax_d.plot(u_grid, pur_40, "o-", color=PAL["blue"], lw=1.7, ms=4.2, label="1D bottom PS purity (%)")
    ax_d.plot(u_grid, ps_ratio_40, "s--", color=PAL["plum"], lw=1.5, ms=4.0, label="2D PS-under-C8 retention (%)")
    ax_d.plot(u_grid, cov_40, "^:", color=PAL["teal"], lw=1.5, ms=4.0, label="2D C8-BTBT coverage (%)")
    ax_d.set_xlim(70.0, 1040.0)
    ax_d.set_ylim(0.0, 126.0)
    ax_d.set_xlabel("Blade coating speed U (μm/s)")
    ax_d.set_ylabel("Passivation & coverage (%)")
    ax_d.set_title("Bottom PS dielectric continuity (40 °C)", pad=6.0)
    ax_d.legend(loc="lower right", handlelength=1.3, borderpad=0.14, labelspacing=0.16, fontsize=5.9)
    add_panel_label(ax_d, "d")

    cax_sx = fig.add_axes([0.585, 0.052, 0.355, 0.018])
    cb = fig.colorbar(im_sx, cax=cax_sx, orientation="horizontal")
    cb.set_label("Effective [100] ribbon order (cov × Sx)", fontsize=6.6)
    cb.ax.tick_params(labelsize=6.2)

    save_pub_figure(fig, fig_dir / "c8_fig5_tu_phase_map_and_ps_continuity", exclude_axes=[cax_sx])
    plt.close(fig)


def main() -> None:
    here = Path(__file__).resolve().parent
    summary = json.loads((here / "c8_pom_ps_summary.json").read_text(encoding="utf-8"))
    prof_dir = here / "profiles"
    fig_dir = here / "figures"

    render_fig1_ps_bottom_c8_top(summary, prof_dir, fig_dir)
    render_fig2_pom_extinction(summary, prof_dir, fig_dir)
    render_fig3_process_window_pom(summary, prof_dir, fig_dir)
    render_fig4_ps_blend_and_gap_pom(summary, prof_dir, fig_dir)
    render_fig5_tu_phase_map(summary, fig_dir)
    print("Successfully rendered all 5 C8-BTBT POM & PS-bottom/C8-top publication figures.", flush=True)


if __name__ == "__main__":
    main()
