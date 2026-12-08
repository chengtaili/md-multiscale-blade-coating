#!/usr/bin/env python3
"""
Stage E1 Publication Figure Generator (Python / Matplotlib exclusive track).

Renders the 4-panel multi-solvent expansion (`Toluene`, `2-Methoxyethanol`, `2-ME + MEA`, `Hot DMSO`),
exact `LJPME` surface tension, and cross-family solute/polymer transport figure
`md_e1_expansion_solvents_and_transport.{svg,pdf,png,tiff}` from `e1_summary.json` and `profiles/*.npz`.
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
    "tol": "#2B5C8F",
    "me2": "#3A7D6B",
    "mea": "#C85A32",
    "dmso": "#B5892E",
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


def main() -> None:
    base_dir = Path(__file__).resolve().parent
    summary = json.loads((base_dir / "e1_summary.json").read_text(encoding="utf-8"))
    prof_dir = base_dir / "profiles"
    fig_dir = base_dir / "figures"

    fig = plt.figure(figsize=(7.087, 5.30))
    gs = fig.add_gridspec(2, 2, left=0.095, right=0.980, bottom=0.095, top=0.945, wspace=0.33, hspace=0.42)
    ax_a = fig.add_subplot(gs[0, 0])
    ax_b = fig.add_subplot(gs[0, 1])
    ax_c = fig.add_subplot(gs[1, 0])
    ax_d = fig.add_subplot(gs[1, 1])

    bulk = summary["bulk_solvents"]

    # --- Panel a: Liquid Density & NVE Viscosity Benchmark ---
    items_a = [
        ("TOL", "45C", "Toluene\n45 °C"),
        ("TOL", "80C", "Toluene\n80 °C"),
        ("ME2", "55C", "2-ME\n55 °C"),
        ("ME2_MEA_9to1", "55C", "2-ME+MEA\n55 °C"),
        ("DMSO_hot", "125C", "DMSO\n125 °C"),
    ]
    xa = np.arange(len(items_a))
    rho_md = [bulk[s][t]["density_g_cm3_mean"] for s, t, _ in items_a]
    rho_ex = [bulk[s][t]["density_exp_g_cm3"] for s, t, _ in items_a]
    ax_a.bar(xa, rho_md, width=0.50, color=[PAL["tol"], PAL["tol"], PAL["me2"], PAL["mea"], PAL["dmso"]], alpha=0.86, label="MD NPT liquid density")
    ax_a.plot(xa, rho_ex, "o", color="#111111", ms=4.3, fillstyle="none", mew=1.1, label="Experimental benchmark")
    ax_a.set_xticks(xa)
    ax_a.set_xticklabels([lbl for _, _, lbl in items_a], fontsize=6.1)
    ax_a.set_ylim(0.0, 1.38)
    ax_a.set_ylabel("Liquid density ρ (g/cm³)")
    ax_a.set_title("Aromatic, alkoxyethanol & hot-DMSO densities", pad=6.0)
    ax_a.legend(loc="upper right", handlelength=1.3, borderpad=0.12)
    add_panel_label(ax_a, "a")

    # --- Panel b: Exact LJPME Liquid-Vapor Surface Tension Slabs ---
    slabs = summary["liquid_vapor_slabs"]
    for npz_name, col, lbl, ls in (
        ("slab_ME2_MEA_9to1_55C.npz", PAL["mea"], f"2-ME+MEA 55 °C ({slabs['ME2_MEA_9to1_55C']['gamma_LV_LJPME_mN_m_mean']:.1f} mN/m)", "-"),
        ("slab_ME2_55C.npz", PAL["me2"], f"2-ME 55 °C ({slabs['ME2_55C']['gamma_LV_LJPME_mN_m_mean']:.1f} mN/m)", "--"),
        ("slab_TOL_45C.npz", PAL["tol"], f"Toluene 45 °C ({slabs['TOL_45C']['gamma_LV_LJPME_mN_m_mean']:.1f} mN/m)", "-."),
    ):
        d_s = np.load(prof_dir / npz_name)
        z_arr = d_s["z_nm"]
        m_z = (z_arr >= 2.0) & (z_arr <= 11.5)
        ax_b.plot(z_arr[m_z], d_s["rho_total_g_cm3"][m_z], ls=ls, color=col, lw=1.4, label=lbl)

    ax_b.set_xlim(1.7, 11.8)
    ax_b.set_ylim(-0.06, 1.48)
    ax_b.set_xlabel("Slab normal coordinate z (nm)")
    ax_b.set_ylabel("Slab density ρ(z) (g/cm³)")
    ax_b.set_title("Exact LJPME meniscus surface tension", pad=6.0)
    ax_b.legend(loc="upper right", handlelength=1.3, borderpad=0.12, labelspacing=0.15)
    add_panel_label(ax_b, "b")

    # --- Panel c: Microcanonical NVE TCAF Shear Viscosity ---
    eta_m = [bulk[s][t]["viscosity_eta0_mPas_mean"] for s, t, _ in items_a]
    eta_s = [bulk[s][t]["viscosity_eta0_mPas_sd"] for s, t, _ in items_a]
    eta_ex = [bulk[s][t]["viscosity_exp_mPas"] for s, t, _ in items_a]
    ax_c.bar(xa, eta_m, width=0.50, yerr=eta_s, capsize=2.5, color=[PAL["tol"], PAL["tol"], PAL["me2"], PAL["mea"], PAL["dmso"]], alpha=0.86, label="NVE TCAF η₀ ± SD (n = 3)")
    ax_c.plot(xa, eta_ex, "s", color="#111111", ms=4.0, fillstyle="none", mew=1.0, label="Experimental η₀")
    ax_c.set_xticks(xa)
    ax_c.set_xticklabels([lbl for _, _, lbl in items_a], fontsize=6.1)
    yhi_c = max(max(v + s for v, s in zip(eta_m, eta_s)), max(eta_ex)) * 1.38
    ax_c.set_ylim(0.0, yhi_c)
    ax_c.set_ylabel("Shear viscosity η₀ (mPa·s)")
    ax_c.set_title("MEA chelation H-bonding raises ink viscosity", pad=6.0)
    ax_c.legend(loc="upper right", handlelength=1.3, borderpad=0.12)
    add_panel_label(ax_c, "c")

    # --- Panel d (Hero): Cross-Family Solute & Polymer Diffusivity ---
    tr = summary["solute_and_polymer_transport"]
    ps_z = summary["ps_zimm_extrapolation_toluene_45C"]
    t_items = [
        ("TIPS_PENT_TOL_45C", "TIPS-Pent\n45 °C", PAL["tol"]),
        ("CsPbBr3_DMSO_55C", "CsPbBr₃\n55 °C", PAL["dmso"]),
        ("CsPbBr3_DMSO_125C", "CsPbBr₃\n125 °C", PAL["mea"]),
        ("ZnOAc2_MEA_2ME_55C", "Zn sol-gel\n55 °C", PAL["me2"]),
        ("ZnOAc2_MEA_2ME_95C", "Zn sol-gel\n95 °C", PAL["slate"]),
    ]
    xd = np.arange(len(t_items))
    dv = [tr[k]["D_visc_calibrated_um2_s_mean"] for k, _, _ in t_items]
    ds = [tr[k]["D_visc_calibrated_um2_s_sd"] for k, _, _ in t_items]
    ax_d.bar(
        xd,
        dv,
        width=0.50,
        yerr=ds,
        capsize=2.6,
        color=[c for _, _, c in t_items],
        alpha=0.88,
        label=f"Calibrated D ± SD (PS-192k: {ps_z['D_PS192k_visc_calibrated_um2_s']:.1f} μm²/s)",
    )
    ax_d.set_xticks(xd)
    ax_d.set_xticklabels([lbl for _, lbl, _ in t_items], fontsize=6.0)
    ax_d.set_ylim(0.0, max(v + s for v, s in zip(dv, ds)) * 1.38)
    ax_d.set_ylabel("Solute diffusivity D (μm²/s)")
    ax_d.set_title("Cross-symmetry precursor transport (m = 2, 4, 6)", pad=6.0)
    ax_d.legend(loc="upper right", handlelength=1.2, borderpad=0.10, fontsize=5.8)
    add_panel_label(ax_d, "d")

    out_stem = fig_dir / "md_e1_expansion_solvents_and_transport"
    save_publication_assets(fig, out_stem, export_dpi=600)
    plt.close(fig)
    print(f"Saved Stage E1 publication assets to {out_stem}.{{svg,pdf,png,tiff}}", flush=True)


if __name__ == "__main__":
    main()
