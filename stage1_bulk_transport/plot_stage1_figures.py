#!/usr/bin/env python3
"""
Stage 1 Publication Figure Generator (Python / Matplotlib exclusive track).

Generates the 4-panel quantitative validation & multiscale transport figure
`md_stage1_bulk_and_zimm.{svg,pdf,png,tiff}` from `stage1_summary.json` and
`profiles/*.npz`, enforcing render-time multi-panel alignment (`tolerance_pt=1.5`).
"""

from __future__ import annotations

import json
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator, NullLocator
import numpy as np

from audit_panel_alignment import require_matplotlib_panel_alignment


mpl.rcParams.update(
    {
        "font.family": "sans-serif",
        "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica", "sans-serif"],
        "svg.fonttype": "none",
        "pdf.fonttype": 42,
        "font.size": 7.5,
        "axes.labelsize": 8.0,
        "axes.titlesize": 8.0,
        "xtick.labelsize": 7.0,
        "ytick.labelsize": 7.0,
        "legend.fontsize": 6.8,
        "axes.spines.right": False,
        "axes.spines.top": False,
        "axes.linewidth": 0.8,
        "xtick.major.width": 0.8,
        "ytick.major.width": 0.8,
        "xtick.major.pad": 5.0,
        "ytick.major.pad": 5.5,
        "legend.frameon": False,
    }
)

PAL = {
    "blue": "#2B5C8F",
    "terra": "#C85A32",
    "teal": "#3A7D6B",
    "gold": "#B5892E",
    "slate": "#555A64",
    "light_grey": "#D8DCE2",
}


def add_panel_label(ax: plt.Axes, letter: str, dx_pt: float = -34.0, dy_pt: float = 8.0) -> None:
    ax.annotate(
        letter,
        xy=(0.0, 1.0),
        xycoords="axes fraction",
        xytext=(dx_pt, dy_pt),
        textcoords="offset points",
        fontsize=9.5,
        fontweight="bold",
        ha="left",
        va="bottom",
        color="#111111",
    )


def save_publication_assets(fig: plt.Figure, out_stem: Path, export_dpi: int = 600) -> None:
    out_stem.parent.mkdir(parents=True, exist_ok=True)
    require_matplotlib_panel_alignment(
        fig,
        json_out=str(out_stem) + ".alignment.json",
        overlay_svg=str(out_stem) + ".alignment.svg",
        tolerance_pt=1.5,
        gutter_tolerance_pt=1.5,
        strict=True,
    )
    fig.savefig(str(out_stem) + ".svg", bbox_inches="tight")
    fig.savefig(str(out_stem) + ".pdf", bbox_inches="tight")
    fig.savefig(str(out_stem) + ".png", dpi=export_dpi, bbox_inches="tight")
    fig.savefig(str(out_stem) + ".tiff", dpi=export_dpi, bbox_inches="tight")


def main() -> None:
    base_dir = Path(__file__).resolve().parent
    summary = json.loads((base_dir / "stage1_summary.json").read_text(encoding="utf-8"))
    prof_dir = base_dir / "profiles"
    fig_dir = base_dir / "figures"

    # 180 mm double-column width = 7.087 in; height = 5.20 in
    fig = plt.figure(figsize=(7.087, 5.20))
    gs = fig.add_gridspec(
        2, 2, left=0.095, right=0.980, bottom=0.095, top=0.945, wspace=0.33, hspace=0.40
    )
    ax_a = fig.add_subplot(gs[0, 0])
    ax_b = fig.add_subplot(gs[0, 1])
    ax_c = fig.add_subplot(gs[1, 0])
    ax_d = fig.add_subplot(gs[1, 1])

    # --- Panel a: Liquid-Vapor Slab Density Profile & Surface Tension ---
    lv_40_npz = np.load(prof_dir / "cb_lv_slab_profile_40C.npz")
    lv_60_npz = np.load(prof_dir / "cb_lv_slab_profile_60C.npz")
    lv_40 = summary["liquid_vapor_surface_tension"]["40C"]
    lv_60 = summary["liquid_vapor_surface_tension"]["60C"]
    cb_40 = summary["pure_chlorobenzene"]["40C"]

    z40 = lv_40_npz["z_nm"]
    m40 = (z40 >= 1.65) & (z40 <= 12.35)
    z60 = lv_60_npz["z_nm"]
    m60 = (z60 >= 1.65) & (z60 <= 12.35)
    ax_a.plot(z40[m40], lv_40_npz["rho_g_cm3"][m40], color=PAL["blue"], lw=1.6, label="MD slab 40 °C")
    ax_a.plot(
        z60[m60], lv_60_npz["rho_g_cm3"][m60], color=PAL["terra"], lw=1.3, ls="--", label="MD slab 60 °C"
    )
    ax_a.axhline(
        cb_40["density_exp_g_cm3"],
        color=PAL["slate"],
        lw=0.9,
        ls=":",
        label=f"Exp. bulk 40 °C ({cb_40['density_exp_g_cm3']:.3f})",
    )
    ax_a.set_xlim(1.5, 12.5)
    ax_a.set_ylim(-0.04, 1.58)
    ax_a.set_xlabel("Slab normal coordinate z (nm)")
    ax_a.set_ylabel("Mass density (g/cm³)")
    ax_a.set_title("Chlorobenzene liquid–vapor slab", pad=6.0)
    ax_a.text(
        0.50,
        0.30,
        f"γLV,40 = {lv_40['gamma_LV_LJPME_mN_m_mean']:.1f} ± {lv_40['gamma_LV_LJPME_mN_m_sem']:.1f}\n"
        f"γLV,60 = {lv_60['gamma_LV_LJPME_mN_m_mean']:.1f} ± {lv_60['gamma_LV_LJPME_mN_m_sem']:.1f}\n"
        f"(Exp. {lv_40['gamma_LV_exp_mN_m']:.1f} mN/m)",
        transform=ax_a.transAxes,
        ha="center",
        va="center",
        fontsize=6.1,
        color="#222222",
    )
    ax_a.legend(loc="upper right", handlelength=1.5, borderpad=0.15, labelspacing=0.20, fontsize=6.4)
    add_panel_label(ax_a, "a", dx_pt=-36.0)

    # --- Panel b: Pure CB Shear Viscosity eta_0(T) across 30-60 C ---
    temps = [30, 40, 50, 60]
    eta_md = [summary["pure_chlorobenzene"][f"{t}C"]["viscosity_eta0_mPas_mean"] for t in temps]
    eta_sd = [summary["pure_chlorobenzene"][f"{t}C"]["viscosity_eta0_mPas_sd"] for t in temps]
    eta_exp = [summary["pure_chlorobenzene"][f"{t}C"]["viscosity_exp_mPas"] for t in temps]
    rho_errs = [abs(summary["pure_chlorobenzene"][f"{t}C"]["density_rel_error_pct"]) for t in temps]

    ax_b.errorbar(
        temps,
        eta_md,
        yerr=eta_sd,
        fmt="o-",
        color=PAL["blue"],
        lw=1.5,
        ms=4.8,
        capsize=2.8,
        label="NVE TCAF MD (mean ± SD, n = 3)",
    )
    ax_b.plot(temps, eta_exp, "s--", color=PAL["slate"], lw=1.2, ms=4.2, label="CRC experimental reference")
    ax_b.set_xlim(27.0, 63.0)
    ax_b.set_ylim(0.24, 0.90)
    ax_b.set_xticks(temps)
    ax_b.set_xlabel("Temperature (°C)")
    ax_b.set_ylabel("Shear viscosity η₀ (mPa·s)")
    ax_b.set_title("Zero-thermostat-bias solvent viscosity", pad=6.0)
    ax_b.text(
        0.04,
        0.05,
        f"Max |Δρ/ρexp|: {max(rho_errs):.2f}% | ΔHvap(40 °C): {cb_40['dH_vap_kJ_mol']:.1f} kJ/mol",
        transform=ax_b.transAxes,
        ha="left",
        va="bottom",
        fontsize=6.2,
        color="#222222",
    )
    ax_b.legend(loc="upper right", handlelength=1.5, borderpad=0.15, labelspacing=0.20, fontsize=6.4)
    add_panel_label(ax_b, "b", dx_pt=-36.0)

    # --- Panel c (Hero): Yeh-Hummer Transport & Good-Solvent Zimm Scaling to Mw = 192k ---
    zimm = summary["ps_zimm_scaling_40C"]
    dil = summary["dilute_transport_40C"]
    n_oli = np.array([5.0, 10.0, 20.0])
    d_pbc = np.array([dil[f"PS_{k}"]["D_PBC_um2_s_mean"] for k in (5, 10, 20)])
    d_yh = np.array([dil[f"PS_{k}"]["D_inf_MD_um2_s_mean"] for k in (5, 10, 20)])
    d_yh_sd = np.array([dil[f"PS_{k}"]["D_inf_MD_um2_s_sd"] for k in (5, 10, 20)])
    d_cal = np.array([dil[f"PS_{k}"]["D_inf_visc_calibrated_um2_s_mean"] for k in (5, 10, 20)])
    d_cal_sd = np.array([dil[f"PS_{k}"]["D_inf_visc_calibrated_um2_s_sd"] for k in (5, 10, 20)])

    n_target = float(zimm["target_N_monomers"])
    n_oli_grid = np.geomspace(4.5, 20.0, 40)
    d_oli_curve = zimm["D1_visc_calibrated_um2_s"] * (n_oli_grid ** (-zimm["sub_kuhn_nu_D_oligomer"]))
    n_coil_grid = np.geomspace(20.0, 2500.0, 80)
    d_coil_curve = d_cal[-1] * ((n_coil_grid / 20.0) ** (-zimm["asymptotic_nu_D_zimm_coil"]))

    # Positivity check required before log-scale plotting
    if np.any(n_oli <= 0) or np.any(d_pbc <= 0) or np.any(d_yh <= 0) or np.any(d_cal <= 0) or np.any(d_coil_curve <= 0):
        raise ValueError("All chain lengths and diffusivities must be strictly positive for log-scale axes")

    ax_c.set_xscale("log")
    ax_c.set_yscale("log")
    ax_c.plot(n_oli, d_pbc, "^:", color=PAL["slate"], lw=1.0, ms=4.2, label="PS raw PBC (uncorrected)")
    ax_c.errorbar(
        n_oli,
        d_cal,
        yerr=d_cal_sd,
        fmt="o",
        color=PAL["blue"],
        ms=5.0,
        capsize=2.6,
        label="PS Yeh–Hummer + η-cal (n = 3)",
    )
    ax_c.plot(
        n_oli_grid,
        d_oli_curve,
        "--",
        color=PAL["blue"],
        lw=1.2,
        label=f"Sub-Kuhn oligomer N^(−{zimm['sub_kuhn_nu_D_oligomer']:.2f})",
    )
    ax_c.plot(
        n_coil_grid,
        d_coil_curve,
        "-",
        color=PAL["blue"],
        lw=1.6,
        label=f"Kuhn–Zimm coil N^(−{zimm['asymptotic_nu_D_zimm_coil']:.2f})",
    )
    # Extrapolated Mw = 192,000 point & C8-BTBT monomer point (placed at equivalent M/M_sty = 4.46)
    d_192k = zimm["D_PS_192k_visc_calibrated_um2_s_mean"]
    d_192k_sd = zimm["D_PS_192k_visc_calibrated_um2_s_sd"]
    ax_c.errorbar(
        [n_target],
        [d_192k],
        yerr=[max(d_192k_sd, 0.5)],
        fmt="D",
        color=PAL["terra"],
        ms=5.4,
        capsize=2.8,
        label=f"PS 192k: {d_192k:.1f} ± {d_192k_sd:.1f} μm²/s",
    )
    c8_d = dil["C8_BTBT"]["D_inf_visc_calibrated_um2_s_mean"]
    c8_sd = dil["C8_BTBT"]["D_inf_visc_calibrated_um2_s_sd"]
    ax_c.errorbar(
        [4.46],
        [c8_d],
        yerr=[c8_sd],
        fmt="s",
        color=PAL["teal"],
        ms=5.2,
        capsize=2.8,
        label=f"C8-BTBT: {c8_d:.0f} ± {c8_sd:.0f} μm²/s",
    )

    # Explicit non-superscript tick labels so every glyph >= 7 pt
    x_ticks = [5, 10, 20, 100, 500, 1844]
    y_ticks = [10, 25, 50, 100, 250, 500, 1000]
    ax_c.set_xlim(3.2, 3200.0)
    ax_c.set_ylim(8.0, 1400.0)
    ax_c.xaxis.set_major_locator(FixedLocator(x_ticks))
    ax_c.xaxis.set_minor_locator(NullLocator())
    ax_c.set_xticklabels([str(v) for v in x_ticks])
    ax_c.yaxis.set_major_locator(FixedLocator(y_ticks))
    ax_c.yaxis.set_minor_locator(NullLocator())
    ax_c.set_yticklabels([str(v) for v in y_ticks])
    ax_c.set_xlabel("Styrene degree of polymerization N")
    ax_c.set_ylabel("Diffusivity D∞ at 40 °C (μm²/s)")
    ax_c.set_title("Yeh–Hummer transport & Zimm extrapolation", pad=6.0)
    ax_c.legend(loc="lower left", handlelength=1.4, borderpad=0.15, labelspacing=0.22, fontsize=6.3)
    add_panel_label(ax_c, "c", dx_pt=-36.0)

    # --- Panel d: Concentrated Solution Mobility Damping ---
    conc = summary["concentrated_mobility_damping_40C"]
    d0_c8 = dil["C8_BTBT"]["D_PBC_um2_s_mean"]
    d0_ps10 = dil["PS_10"]["D_PBC_um2_s_mean"]

    labels_mix = ["Dilute\n(ink)", "High C8\n(10 wt%)", "Mid PS\n(14 wt%)", "High PS\n(25 wt%)"]
    x_pos = np.arange(len(labels_mix))
    c8_ratios = [
        1.0,
        conc["high_C8"]["D_PBC_um2_s_mean"]["C8_BTBT"] / d0_c8,
        conc["mid_PS"]["D_PBC_um2_s_mean"]["C8_BTBT"] / d0_c8,
        conc["high_PS"]["D_PBC_um2_s_mean"]["C8_BTBT"] / d0_c8,
    ]
    c8_rep_sd = [
        0.0,
        float(np.std(conc["high_C8"]["D_PBC_um2_s_replicates"]["C8_BTBT"], ddof=1)) / d0_c8,
        float(np.std(conc["mid_PS"]["D_PBC_um2_s_replicates"]["C8_BTBT"], ddof=1)) / d0_c8,
        float(np.std(conc["high_PS"]["D_PBC_um2_s_replicates"]["C8_BTBT"], ddof=1)) / d0_c8,
    ]

    ps_x = np.array([0, 2, 3])
    ps_ratios = [
        1.0,
        conc["mid_PS"]["D_PBC_um2_s_mean"]["PS_10"] / d0_ps10,
        conc["high_PS"]["D_PBC_um2_s_mean"]["PS_10"] / d0_ps10,
    ]
    ps_rep_sd = [
        0.0,
        float(np.std(conc["mid_PS"]["D_PBC_um2_s_replicates"]["PS_10"], ddof=1)) / d0_ps10,
        float(np.std(conc["high_PS"]["D_PBC_um2_s_replicates"]["PS_10"], ddof=1)) / d0_ps10,
    ]

    w_bar = 0.34
    ax_d.bar(
        x_pos - 0.5 * w_bar,
        c8_ratios,
        width=w_bar,
        yerr=c8_rep_sd,
        capsize=2.4,
        color=PAL["teal"],
        alpha=0.88,
        label="C8-BTBT D / D₀ (n = 2)",
    )
    ax_d.bar(
        ps_x + 0.5 * w_bar,
        ps_ratios,
        width=w_bar,
        yerr=ps_rep_sd,
        capsize=2.4,
        color=PAL["blue"],
        alpha=0.88,
        label="PS-10 D / D₀ (n = 2)",
    )
    ax_d.set_xticks(x_pos)
    ax_d.set_xticklabels(labels_mix)
    ax_d.set_ylim(0.0, 1.28)
    ax_d.set_ylabel("Normalized mobility D / D₀")
    ax_d.set_title("Evaporative crowding damping (40 °C)", pad=6.0)
    ax_d.text(
        0.97,
        0.74,
        f"αB(MD) = {conc['alpha_B_MD']:.2f}\nαP(MD) = {conc['alpha_P_MD']:.2f}",
        transform=ax_d.transAxes,
        ha="right",
        va="top",
        fontsize=6.8,
        color="#222222",
    )
    ax_d.legend(loc="upper right", handlelength=1.4, borderpad=0.15, labelspacing=0.22)
    add_panel_label(ax_d, "d", dx_pt=-36.0)

    out_stem = fig_dir / "md_stage1_bulk_and_zimm"
    save_publication_assets(fig, out_stem, export_dpi=600)
    plt.close(fig)
    print(f"Saved Stage 1 publication assets to {out_stem}.{{svg,pdf,png,tiff}}", flush=True)


if __name__ == "__main__":
    main()
