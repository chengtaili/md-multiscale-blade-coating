#!/usr/bin/env python3
"""
Stage P2 Publication Figure Generator (Python / Matplotlib exclusive track).

Renders the 4-panel perovskite adduct coordination & SiO2 substrate PMF figure
`md_p2_adduct_and_sio2_pmfs.{svg,pdf,png,tiff}` from `p2_summary.json` and `profiles/*.npz`,
enforcing render-time panel alignment (`1.5 pt`).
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
        "legend.fontsize": 6.1,
        "axes.spines.right": False,
        "axes.spines.top": False,
        "axes.linewidth": 0.8,
        "xtick.major.width": 0.8,
        "ytick.major.width": 0.8,
        "legend.frameon": False,
    }
)

PAL = {
    "dmso": "#C85A32",
    "dmf": "#2B5C8F",
    "gbl": "#B5892E",
    "iod": "#3A7D6B",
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
    summary = json.loads((base_dir / "p2_summary.json").read_text(encoding="utf-8"))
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

    # --- Panel a (Hero): Pb2+ ... O(Solvent) Inner-Sphere Coordination PMFs ---
    ax_a.axhline(0.0, color=PAL["slate"], lw=0.7, ls=":")
    vals_a = []
    for tag, col, lbl, ls in (
        ("P2A_coord_DMSO", PAL["dmso"], "Pb²⁺···O(DMSO) (n = 3)", "-"),
        ("P2A_coord_DMF", PAL["dmf"], "Pb²⁺···O(DMF) (n = 3)", "--"),
        ("P2A_coord_GBL", PAL["gbl"], "Pb²⁺···O(GBL) (n = 3)", "-."),
    ):
        d = np.load(prof_dir / f"{tag}_pmf.npz")
        m_v = (d["r_nm"] >= 0.225) & (d["r_nm"] <= 0.96)
        vals_a.extend(d["pmf_kT"][m_v].tolist())
        plot_curve_band(ax_a, d["r_nm"], d["pmf_kT"], d["pmf_sd_kT"], col, lbl, (0.225, 0.96), ls=ls)

    ylo_a = min(min(vals_a), -4.0) * 1.18
    yhi_a = max(max(vals_a), 4.0) * 1.42
    ax_a.set_xlim(0.20, 1.00)
    ax_a.set_ylim(ylo_a, yhi_a)
    ax_a.set_xlabel("Radial distance r(Pb–O) (nm)")
    ax_a.set_ylabel("Free energy W(r) (kBT)")
    ax_a.set_title("Competitive Pb²⁺–solvent adduct PMFs", pad=6.0)
    ax_a.legend(loc="upper right", handlelength=1.4, borderpad=0.12, labelspacing=0.16)
    add_panel_label(ax_a, "a")

    # --- Panel b: Pb2+ ... I- Inner-Sphere Halide Substitution PMF ---
    d_iod = np.load(prof_dir / "P2A_coord_Iodide_pmf.npz")
    ax_b.axhline(0.0, color=PAL["slate"], lw=0.7, ls=":")
    plot_curve_band(ax_b, d_iod["r_nm"], d_iod["pmf_kT"], d_iod["pmf_sd_kT"], PAL["iod"], "Pb²⁺···I⁻ in 4:1 DMF:DMSO (n = 3)", (0.295, 1.03))
    m_i = (d_iod["r_nm"] >= 0.295) & (d_iod["r_nm"] <= 1.03)
    ylo_b = min(float(np.min(d_iod["pmf_kT"][m_i])), -2.5) * 1.22
    yhi_b = max(float(np.max(d_iod["pmf_kT"][m_i])), 3.5) * 1.38
    ax_b.set_xlim(0.27, 1.07)
    ax_b.set_ylim(ylo_b, yhi_b)
    ax_b.set_xlabel("Radial distance r(Pb–I) (nm)")
    ax_b.set_ylabel("Free energy W(r) (kBT)")
    ax_b.set_title("Halide inner-sphere iodoplumbate pairing", pad=6.0)
    ax_b.legend(loc="upper right", handlelength=1.4, borderpad=0.12)
    add_panel_label(ax_b, "b")

    # --- Panel c: Hydrophilic (≡Si-OH) vs Hydrophobic (≡Si-OCH3) SiO2 Substrate PMFs ---
    d_oh = np.load(prof_dir / "P2B_sio2_hydrophilic_oh_PbI3_pmf.npz")
    d_me = np.load(prof_dir / "P2B_sio2_hydrophobic_me_PbI3_pmf.npz")
    ax_c.axhline(0.0, color=PAL["slate"], lw=0.7, ls=":")
    plot_curve_band(ax_c, d_oh["xi_nm"], d_oh["pmf_kT"], d_oh["pmf_sd_kT"], PAL["dmf"], "MAPbI₃ on ≡Si–OH (O₂-plasma)", (0.44, 2.04), ls="-")
    plot_curve_band(ax_c, d_me["xi_nm"], d_me["pmf_kT"], d_me["pmf_sd_kT"], PAL["dmso"], "MAPbI₃ on ≡Si–OCH₃ (hydrophobic)", (0.48, 2.04), ls="--")
    m_oh = (d_oh["xi_nm"] >= 0.44) & (d_oh["xi_nm"] <= 2.04)
    m_me = (d_me["xi_nm"] >= 0.48) & (d_me["xi_nm"] <= 2.04)
    ylo_c = min(float(np.min(d_oh["pmf_kT"][m_oh])), float(np.min(d_me["pmf_kT"][m_me])), -1.5) - 0.9
    yhi_c = max(float(np.max(d_oh["pmf_kT"][m_oh])), float(np.max(d_me["pmf_kT"][m_me])), 4.0) * 1.34
    ax_c.set_xlim(0.38, 2.10)
    ax_c.set_ylim(ylo_c, yhi_c)
    ax_c.set_xlabel("Height above surface oxygen z − zsurf (nm)")
    ax_c.set_ylabel("Free energy W (kBT)")
    ax_c.set_title("Perovskite precursor–SiO₂ substrate PMFs", pad=6.0)
    ax_c.legend(loc="upper right", handlelength=1.4, borderpad=0.12, labelspacing=0.16)
    add_panel_label(ax_c, "c")

    # --- Panel d: Desolvation Activation Barrier Summary (E_adduct / R) ---
    tr = summary["tracks"]
    lig_keys = ["coord_DMSO", "coord_DMF", "coord_GBL", "coord_Iodide"]
    lig_lbls = ["DMSO\n(S=O)", "DMF\n(C=O)", "GBL\n(lactone)", "Iodide\n(I⁻)"]
    bar_vals = [tr[k]["dG_desolv_barrier_kJ_mol"] for k in lig_keys]
    bar_sds = [tr[k]["median_pmf_sd_kJ_mol"] * 1.414 for k in lig_keys]
    cols_d = [PAL["dmso"], PAL["dmf"], PAL["gbl"], PAL["iod"]]
    xd = np.arange(len(lig_keys))

    ax_d.bar(xd, bar_vals, width=0.50, yerr=bar_sds, capsize=2.8, color=cols_d, alpha=0.88, label="Desolvation ΔG‡ ± SD (n = 3)")
    ax_d.set_xticks(xd)
    ax_d.set_xticklabels(lig_lbls, fontsize=6.4)
    yhi_d = max(v + s for v, s in zip(bar_vals, bar_sds)) * 1.34
    ax_d.set_ylim(0.0, yhi_d)
    ax_d.set_ylabel("Activation barrier ΔG‡ (kJ/mol)")
    ax_d.set_title("First-principles adduct release barriers", pad=6.0)
    ax_d.legend(loc="upper right", handlelength=1.3, borderpad=0.12)
    add_panel_label(ax_d, "d")

    out_stem = fig_dir / "md_p2_adduct_and_sio2_pmfs"
    save_publication_assets(fig, out_stem, export_dpi=600)
    plt.close(fig)
    print(f"Saved Stage P2 publication assets to {out_stem}.{{svg,pdf,png,tiff}}", flush=True)


if __name__ == "__main__":
    main()
