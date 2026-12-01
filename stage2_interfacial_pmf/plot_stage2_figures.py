#!/usr/bin/env python3
"""
Stage 2 Publication Figure Generator (Python / Matplotlib exclusive track).

Renders the 4-panel multi-replica interfacial PMF & macromolecular wetting closure figure
`md_stage2_interfacial_pmfs.{svg,pdf,png,tiff}` from `stage2_summary.json` and
`profiles/*.npz`, enforcing render-time panel alignment (`tolerance_pt=1.5`).
"""

from __future__ import annotations

import json
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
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
        "legend.fontsize": 6.4,
        "axes.spines.right": False,
        "axes.spines.top": False,
        "axes.linewidth": 0.8,
        "xtick.major.width": 0.8,
        "ytick.major.width": 0.8,
        "legend.frameon": False,
    }
)

PAL = {
    "c8": "#3A7D6B",
    "ps": "#2B5C8F",
    "terra": "#C85A32",
    "gold": "#B5892E",
    "slate": "#555A64",
}


def add_panel_label(ax: plt.Axes, letter: str, dx_pt: float = -36.0, dy_pt: float = 8.0) -> None:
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


def plot_pmf_curve(
    ax: plt.Axes,
    x: np.ndarray,
    y: np.ndarray,
    sd: np.ndarray,
    color: str,
    label: str,
    x_bounds: tuple[float, float],
    ls: str = "-",
) -> None:
    mask = (x >= x_bounds[0]) & (x <= x_bounds[1])
    xm, ym, sm = x[mask], y[mask], sd[mask]
    ax.plot(xm, ym, ls=ls, color=color, lw=1.6, label=label)
    ax.fill_between(xm, ym - sm, ym + sm, color=color, alpha=0.18, lw=0)


def main() -> None:
    base_dir = Path(__file__).resolve().parent
    summary = json.loads((base_dir / "stage2_summary.json").read_text(encoding="utf-8"))
    prof_dir = base_dir / "profiles"
    fig_dir = base_dir / "figures"

    fig = plt.figure(figsize=(7.087, 5.30))
    gs = fig.add_gridspec(
        2, 2, left=0.095, right=0.980, bottom=0.095, top=0.945, wspace=0.33, hspace=0.42
    )
    ax_a = fig.add_subplot(gs[0, 0])
    ax_b = fig.add_subplot(gs[0, 1])
    ax_c = fig.add_subplot(gs[1, 0])
    ax_d = fig.add_subplot(gs[1, 1])

    # --- Panel a: Chlorobenzene-Vacuum Free Meniscus PMF (n = 3 replicas) ---
    lv_c8_npz = np.load(prof_dir / "2A_lv_C8_BTBT_pmf.npz")
    lv_ps_npz = np.load(prof_dir / "2A_lv_PS_5_pmf.npz")
    ax_a.axhline(0.0, color=PAL["slate"], lw=0.7, ls=":")
    ax_a.axvline(0.0, color=PAL["slate"], lw=0.8, ls="--", label="Gibbs dividing surface")
    plot_pmf_curve(
        ax_a,
        lv_c8_npz["xi_rel_gds_nm"],
        lv_c8_npz["pmf_kT"],
        lv_c8_npz["pmf_sd_kT"],
        PAL["c8"],
        "C8-BTBT (MBAR ± SD, n = 3)",
        (-1.62, 0.50),
    )
    plot_pmf_curve(
        ax_a,
        lv_ps_npz["xi_rel_gds_nm"],
        lv_ps_npz["pmf_kT"],
        lv_ps_npz["pmf_sd_kT"],
        PAL["ps"],
        "PS-5 (MBAR ± SD, n = 3)",
        (-1.62, 0.50),
    )
    ax_a.set_xlim(-1.70, 0.58)
    ax_a.set_ylim(-2.4, 16.5)
    ax_a.set_xlabel("Position z − zGDS across meniscus (nm)")
    ax_a.set_ylabel("Free energy W (kBT)")
    ax_a.set_title("Top chlorobenzene–vapor interface", pad=6.0)
    cos_lv = summary["tracks"]["lv_C8_BTBT"]["interfacial_max_abs_cos_z"]
    ax_a.text(
        0.04,
        0.54,
        f"Homeotropic C8 tilt:\n⟨|cos θz|⟩LV = {cos_lv:.2f}",
        transform=ax_a.transAxes,
        ha="left",
        va="center",
        fontsize=6.3,
        color="#222222",
    )
    ax_a.legend(loc="upper left", handlelength=1.4, borderpad=0.15, labelspacing=0.20)
    add_panel_label(ax_a, "a")

    # --- Panel b: Hydrophilic O2-Plasma SiO2 (≡Si-OH) PMF ---
    oh_c8_npz = np.load(prof_dir / "2B_sio2_hydrophilic_oh_C8_BTBT_pmf.npz")
    oh_ps_npz = np.load(prof_dir / "2B_sio2_hydrophilic_oh_PS_5_pmf.npz")
    ax_b.axhline(0.0, color=PAL["slate"], lw=0.7, ls=":")
    plot_pmf_curve(
        ax_b,
        oh_ps_npz["xi_nm"],
        oh_ps_npz["pmf_kT"],
        oh_ps_npz["pmf_sd_kT"],
        PAL["ps"],
        "PS-5 on ≡Si–OH (O₂-plasma)",
        (0.46, 2.16),
    )
    plot_pmf_curve(
        ax_b,
        oh_c8_npz["xi_nm"],
        oh_c8_npz["pmf_kT"],
        oh_c8_npz["pmf_sd_kT"],
        PAL["c8"],
        "C8-BTBT on ≡Si–OH",
        (0.46, 2.16),
    )
    ax_b.set_xlim(0.38, 2.24)
    ax_b.set_ylim(-2.2, 8.8)
    ax_b.set_xlabel("Height above surface oxygen z − zsurf (nm)")
    ax_b.set_ylabel("Free energy W (kBT)")
    ax_b.set_title("Hydrophilic O₂-plasma SiO₂ (4.54 OH/nm²)", pad=6.0)
    ax_b.legend(loc="upper right", handlelength=1.4, borderpad=0.15, labelspacing=0.20)
    add_panel_label(ax_b, "b")

    # --- Panel c: Hydrophobic Methylated SiO2 (≡Si-OCH3) Control PMF ---
    me_c8_npz = np.load(prof_dir / "2B_sio2_hydrophobic_me_C8_BTBT_pmf.npz")
    me_ps_npz = np.load(prof_dir / "2B_sio2_hydrophobic_me_PS_5_pmf.npz")
    ax_c.axhline(0.0, color=PAL["slate"], lw=0.7, ls=":")
    plot_pmf_curve(
        ax_c,
        me_ps_npz["xi_nm"],
        me_ps_npz["pmf_kT"],
        me_ps_npz["pmf_sd_kT"],
        PAL["ps"],
        "PS-5 on ≡Si–OCH₃ (hydrophobic)",
        (0.50, 2.16),
    )
    plot_pmf_curve(
        ax_c,
        me_c8_npz["xi_nm"],
        me_c8_npz["pmf_kT"],
        me_c8_npz["pmf_sd_kT"],
        PAL["c8"],
        "C8-BTBT on ≡Si–OCH₃",
        (0.50, 2.16),
    )
    ax_c.set_xlim(0.38, 2.24)
    ax_c.set_ylim(-2.2, 9.8)
    ax_c.set_xlabel("Height above surface oxygen z − zsurf (nm)")
    ax_c.set_ylabel("Free energy W (kBT)")
    ax_c.set_title("Hydrophobic methylated SiO₂ control", pad=6.0)
    ax_c.legend(loc="upper right", handlelength=1.4, borderpad=0.15, labelspacing=0.20)
    add_panel_label(ax_c, "c")

    # --- Panel d (Hero): Macromolecular vs Oligomeric Wetting Closure ---
    up = summary["upscaled_continuum_wetting_parameters"]
    oli = summary["dilute_oligomer_wetting_parameters_N5"]
    tr = summary["tracks"]
    cats = [
        "Top meniscus\n(PS-192k)",
        "≡Si–OH\n(PS-192k)",
        "≡Si–OCH₃\n(PS-192k)",
        "≡Si–OH\n(PS-5 olig.)",
    ]
    vals = [
        up["w_top_MD_kT"],
        up["w_sub_hydrophilic_OH_MD_kT"],
        up["w_sub_hydrophobic_Me_MD_kT"],
        oli["w_sub_hydrophilic_OH_oligomer_MD_kT"],
    ]
    sd_lv = float(np.hypot(tr["lv_C8_BTBT"]["median_pmf_sd_kT"], tr["lv_PS_5"]["median_pmf_sd_kT"]))
    sd_oh = float(np.hypot(tr["sio2_oh_PS_5"]["median_pmf_sd_kT"], tr["sio2_oh_C8_BTBT"]["median_pmf_sd_kT"]))
    sd_me = float(np.hypot(tr["sio2_me_PS_5"]["median_pmf_sd_kT"], tr["sio2_me_C8_BTBT"]["median_pmf_sd_kT"]))
    errs = [sd_lv, sd_oh, sd_me, sd_oh]
    colors_d = [PAL["c8"], PAL["ps"], PAL["terra"], PAL["gold"]]
    x_d = np.arange(len(cats))
    ax_d.axhline(0.0, color=PAL["slate"], lw=0.8, ls=":")
    ax_d.axhline(2.5, color=PAL["slate"], lw=0.9, ls="--", label="Stage 2 continuum prior (2.5 kBT)")
    ax_d.bar(x_d, vals, width=0.50, yerr=errs, capsize=2.8, color=colors_d, alpha=0.88, label="First-principles MD ± SD")
    ax_d.set_xticks(x_d)
    ax_d.set_xticklabels(cats, fontsize=6.2)
    ax_d.set_ylim(-1.35, 3.85)
    ax_d.set_ylabel("Selective wetting coupling (kBT)")
    ax_d.set_title("Macromolecular vs oligomeric wetting closure", pad=6.0)
    min_ov = min(t["min_adjacent_overlap"] for t in tr.values())
    ax_d.text(
        0.97,
        0.05,
        f"288 windows (n = 3) | min overlap = {min_ov:.2f}",
        transform=ax_d.transAxes,
        ha="right",
        va="bottom",
        fontsize=6.1,
        color="#222222",
    )
    ax_d.legend(loc="upper right", handlelength=1.4, borderpad=0.15, labelspacing=0.18, fontsize=6.1)
    add_panel_label(ax_d, "d")

    out_stem = fig_dir / "md_stage2_interfacial_pmfs"
    save_publication_assets(fig, out_stem, export_dpi=600)
    plt.close(fig)
    print(f"Saved Stage 2 publication assets to {out_stem}.{{svg,pdf,png,tiff}}", flush=True)


if __name__ == "__main__":
    main()
