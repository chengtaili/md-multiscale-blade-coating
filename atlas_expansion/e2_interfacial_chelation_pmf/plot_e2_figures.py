#!/usr/bin/env python3
"""
Stage E2 Publication Figure Generator (Python / Matplotlib exclusive track).

Renders the 4-panel cross-symmetry coordination, chelation & interfacial PMF figure
`md_e2_cross_symmetry_pmfs.{svg,pdf,png,tiff}` from `e2_summary.json`, `p2_summary.json`,
and `profiles/*.npz`, enforcing render-time panel alignment (`1.5 pt`).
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
        "xtick.labelsize": 6.6,
        "ytick.labelsize": 7.0,
        "legend.fontsize": 5.9,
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
    "teal": "#3A7D6B",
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


def plot_curve_band(
    ax: plt.Axes, x: np.ndarray, y: np.ndarray, sd: np.ndarray, col: str, lbl: str, xb: tuple[float, float], ls: str = "-"
) -> None:
    m = (x >= xb[0]) & (x <= xb[1])
    xm, ym, sm = x[m], y[m], sd[m]
    ax.plot(xm, ym, ls=ls, color=col, lw=1.5, label=lbl)
    ax.fill_between(xm, ym - sm, ym + sm, color=col, alpha=0.17, lw=0)


def main() -> None:
    base_dir = Path(__file__).resolve().parent
    project_root = base_dir.parent.parent
    summary = json.loads((base_dir / "e2_summary.json").read_text(encoding="utf-8"))
    p2_sum = json.loads((project_root / "perovskite_unification" / "p2_adduct_interfacial_pmf" / "p2_summary.json").read_text(encoding="utf-8"))
    prof_dir = base_dir / "profiles"
    fig_dir = base_dir / "figures"

    fig = plt.figure(figsize=(7.087, 5.30))
    gs = fig.add_gridspec(2, 2, left=0.095, right=0.980, bottom=0.095, top=0.945, wspace=0.33, hspace=0.42)
    ax_a = fig.add_subplot(gs[0, 0])
    ax_b = fig.add_subplot(gs[0, 1])
    ax_c = fig.add_subplot(gs[1, 0])
    ax_d = fig.add_subplot(gs[1, 1])

    # --- Panel a: CsPbBr3 & ZnO Sol-Gel Radial Coordination PMFs ---
    ax_a.axhline(0.0, color=PAL["slate"], lw=0.7, ls=":")
    vals_a = []
    for tag, col, lbl, xb, ls in (
        ("E2C_chelate_Zn_MEA", PAL["teal"], "Zn²⁺···N(MEA) in 2-ME (n = 3)", (0.19, 0.92), "-"),
        ("E2B_coord_DMSO_CsPbBr3", PAL["terra"], "Pb²⁺···O(DMSO) CsPbBr₃ (n = 3)", (0.225, 0.95), "--"),
        ("E2B_coord_Br_CsPbBr3", PAL["blue"], "Pb²⁺···Br⁻ in DMSO (n = 3)", (0.275, 0.98), "-."),
    ):
        d = np.load(prof_dir / f"{tag}_pmf.npz")
        m_v = (d["r_nm"] >= xb[0]) & (d["r_nm"] <= xb[1])
        vals_a.extend(d["pmf_kT"][m_v].tolist())
        plot_curve_band(ax_a, d["r_nm"], d["pmf_kT"], d["pmf_sd_kT"], col, lbl, xb, ls=ls)

    ylo_a = min(min(vals_a), -4.0) * 1.18
    yhi_a = max(max(vals_a), 5.5) * 2.65
    ax_a.set_xlim(0.17, 1.02)
    ax_a.set_ylim(ylo_a, yhi_a)
    ax_a.set_xlabel("Radial coordination distance r (nm)")
    ax_a.set_ylabel("Free energy W(r) (kBT)")
    ax_a.set_title("Bromoplumbate & Zn–MEA chelation PMFs", pad=6.0)
    ax_a.legend(loc="upper right", handlelength=1.3, borderpad=0.10, labelspacing=0.15)
    add_panel_label(ax_a, "a")

    # --- Panel b: TIPS-Pentacene Meniscus & SiO2 Substrate PMFs ---
    d_men = np.load(prof_dir / "E2A_meniscus_TIPS_pmf.npz")
    d_sio = np.load(prof_dir / "E2A_sio2_oh_TIPS_pmf.npz")
    ax_b.axhline(0.0, color=PAL["slate"], lw=0.7, ls=":")
    plot_curve_band(ax_b, d_men["xi_nm"], d_men["pmf_kT"], d_men["pmf_sd_kT"], PAL["gold"], "TIPS-Pent at toluene meniscus", (0.42, 2.38), ls="-")
    plot_curve_band(ax_b, d_sio["xi_nm"], d_sio["pmf_kT"], d_sio["pmf_sd_kT"], PAL["blue"], "TIPS-Pent at ≡Si–OH SiO₂", (0.48, 2.02), ls="--")
    vals_b = np.concatenate([
        d_men["pmf_kT"][(d_men["xi_nm"] >= 0.42) & (d_men["xi_nm"] <= 2.38)],
        d_sio["pmf_kT"][(d_sio["xi_nm"] >= 0.48) & (d_sio["xi_nm"] <= 2.02)],
    ])
    ax_b.set_xlim(0.36, 2.46)
    ax_b.set_ylim(min(float(np.min(vals_b)), -2.0) * 1.24, max(float(np.max(vals_b)), 3.5) * 1.42)
    ax_b.set_xlabel("Interface coordinate ξ (nm)")
    ax_b.set_ylabel("Free energy W(ξ) (kBT)")
    ax_b.set_title("TIPS-Pentacene meniscus & SiO₂ wetting", pad=6.0)
    ax_b.legend(loc="upper right", handlelength=1.3, borderpad=0.10, labelspacing=0.16)
    add_panel_label(ax_b, "b")

    # --- Panel c: ZnO Sol-Gel Precursor at Hydrophilic ≡Si-OH SiO2 (MBAR vs UI) ---
    d_zn_s = np.load(prof_dir / "E2C_sio2_oh_ZnSolGel_pmf.npz")
    ax_c.axhline(0.0, color=PAL["slate"], lw=0.7, ls=":")
    plot_curve_band(ax_c, d_zn_s["xi_nm"], d_zn_s["pmf_kT"], d_zn_s["pmf_sd_kT"], PAL["teal"], "PyMBAR ± SD on ≡Si–OH (n = 3)", (0.42, 2.04), ls="-")
    m_z = (d_zn_s["xi_nm"] >= 0.42) & (d_zn_s["xi_nm"] <= 2.04)
    ax_c.plot(d_zn_s["xi_nm"][m_z], d_zn_s["pmf_ui_kT"][m_z], "--", color=PAL["terra"], lw=1.2, label="Umbrella Integration check")
    vals_c = np.concatenate([d_zn_s["pmf_kT"][m_z], d_zn_s["pmf_ui_kT"][m_z]])
    ax_c.set_xlim(0.36, 2.10)
    ax_c.set_ylim(min(float(np.min(vals_c)), -1.5) - 0.9, max(float(np.max(vals_c)), 3.5) * 1.40)
    ax_c.set_xlabel("Height above surface oxygen z − zsurf (nm)")
    ax_c.set_ylabel("Free energy W (kBT)")
    ax_c.set_title("Zn sol-gel precursor on ≡Si–OH SiO₂", pad=6.0)
    ax_c.legend(loc="upper right", handlelength=1.3, borderpad=0.10, labelspacing=0.16)
    add_panel_label(ax_c, "c")

    # --- Panel d (Hero): Cross-Family Single-Ligand Desolvation / Chelation Barriers ---
    tr_e = summary["tracks"]
    tr_p = p2_sum["tracks"]
    bars_d = [
        ("Zn–MEA\n(2-ME)", tr_e["chelate_Zn_MEA"]["dG_desolv_barrier_kJ_mol"], tr_e["chelate_Zn_MEA"]["median_pmf_sd_kJ_mol"] * 1.414, PAL["teal"]),
        ("CsPbBr₃\n(DMSO)", tr_e["coord_DMSO_CsPbBr3"]["dG_desolv_barrier_kJ_mol"], tr_e["coord_DMSO_CsPbBr3"]["median_pmf_sd_kJ_mol"] * 1.414, PAL["terra"]),
        ("MAPbI₃\n(DMSO)", tr_p["coord_DMSO"]["dG_desolv_barrier_kJ_mol"], tr_p["coord_DMSO"]["median_pmf_sd_kJ_mol"] * 1.414, PAL["gold"]),
        ("MAPbI₃\n(DMF)", tr_p["coord_DMF"]["dG_desolv_barrier_kJ_mol"], tr_p["coord_DMF"]["median_pmf_sd_kJ_mol"] * 1.414, PAL["blue"]),
        ("Pb–Br⁻\n(DMSO)", tr_e["coord_Br_CsPbBr3"]["dG_desolv_barrier_kJ_mol"], tr_e["coord_Br_CsPbBr3"]["median_pmf_sd_kJ_mol"] * 1.414, PAL["slate"]),
    ]
    xd = np.arange(len(bars_d))
    bv = [b[1] for b in bars_d]
    bs = [b[2] for b in bars_d]
    ax_d.bar(xd, bv, width=0.52, yerr=bs, capsize=2.5, color=[b[3] for b in bars_d], alpha=0.88, label="Inner-sphere ΔG‡ ± SD (n = 3)")
    ax_d.set_xticks(xd)
    ax_d.set_xticklabels([b[0] for b in bars_d], fontsize=6.0)
    ax_d.set_ylim(0.0, max(v + s for v, s in zip(bv, bs)) * 1.38)
    ax_d.set_ylabel("Single-ligand barrier ΔG‡ (kJ/mol)")
    ax_d.set_title("Unified coordination & chelation barriers", pad=6.0)
    ax_d.legend(loc="upper right", handlelength=1.2, borderpad=0.10)
    add_panel_label(ax_d, "d")

    out_stem = fig_dir / "md_e2_cross_symmetry_pmfs"
    save_publication_assets(fig, out_stem, export_dpi=600)
    plt.close(fig)
    print(f"Saved Stage E2 publication assets to {out_stem}.{{svg,pdf,png,tiff}}", flush=True)


if __name__ == "__main__":
    main()
