#!/usr/bin/env python3
"""
Stage P1 Publication Figure Generator (Python / Matplotlib exclusive track).

Renders the 4-panel halide perovskite cosolvent thermodynamics, LJPME surface tension,
and solvated iodoplumbate transport figure `md_p1_cosolvent_and_transport.{svg,pdf,png,tiff}`
from `p1_summary.json` and `profiles/*.npz`, enforcing render-time panel alignment (`1.5 pt`).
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
        "xtick.labelsize": 6.8,
        "ytick.labelsize": 7.0,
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
    "dmf": "#2B5C8F",
    "dmso": "#C85A32",
    "mix": "#3A7D6B",
    "gbl": "#B5892E",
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
    summary = json.loads((base_dir / "p1_summary.json").read_text(encoding="utf-8"))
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

    bulk = summary["bulk_solvents"]
    solv_keys = ["DMF", "DMSO", "DMF_DMSO_4to1", "GBL"]
    solv_labels = ["DMF", "DMSO", "4:1 DMF:DMSO", "GBL"]

    # --- Panel a: Liquid Density & Volatility Contrast (55 C vs 100 C) ---
    xa = np.arange(len(solv_keys))
    w_a = 0.34
    rho_55 = [bulk[k]["55C"]["density_g_cm3_mean"] for k in solv_keys]
    rho_100 = [bulk[k]["100C"]["density_g_cm3_mean"] for k in solv_keys]
    exp_55 = [bulk[k]["55C"]["density_exp_g_cm3"] for k in solv_keys]

    ax_a.bar(xa - 0.5 * w_a, rho_55, width=w_a, color=PAL["dmf"], alpha=0.88, label="MD 55 °C")
    ax_a.bar(xa + 0.5 * w_a, rho_100, width=w_a, color=PAL["mix"], alpha=0.88, label="MD 100 °C")
    ax_a.plot(xa - 0.5 * w_a, exp_55, "o", color="#111111", ms=4.2, fillstyle="none", mew=1.1, label="Exp. 55 °C")
    ax_a.set_xticks(xa)
    ax_a.set_xticklabels(solv_labels, fontsize=6.5)
    ax_a.set_ylim(0.0, 1.56)
    ax_a.set_ylabel("Liquid density ρ (g/cm³)")
    ax_a.set_title("Cosolvent density & volatility benchmark", pad=6.0)
    dh_dmf = bulk["DMF"]["55C"]["dH_vap_kJ_mol"]
    dh_dmso = bulk["DMSO"]["55C"]["dH_vap_kJ_mol"]
    dh_mix = bulk["DMF_DMSO_4to1"]["55C"]["dH_vap_kJ_mol"]
    dh_gbl = bulk["GBL"]["55C"]["dH_vap_kJ_mol"]
    ax_a.text(
        0.03,
        0.95,
        f"ΔHvap (55 °C, kJ/mol):\nDMF {dh_dmf:.1f} | DMSO {dh_dmso:.1f}\n4:1 {dh_mix:.1f} | GBL {dh_gbl:.1f}",
        transform=ax_a.transAxes,
        ha="left",
        va="top",
        fontsize=5.8,
        color="#222222",
    )
    ax_a.legend(loc="upper right", handlelength=1.2, borderpad=0.12, labelspacing=0.15, fontsize=6.0)
    add_panel_label(ax_a, "a")

    # --- Panel b: LJPME Liquid-Vapor Slab Profiles & Surface Tension ---
    slabs = summary["liquid_vapor_slabs"]
    for npz_name, col, lbl, ls in (
        ("slab_DMSO_55C.npz", PAL["dmso"], f"DMSO 55 °C ({slabs['DMSO_55C']['gamma_LV_LJPME_mN_m_mean']:.1f} mN/m)", "-"),
        ("slab_DMF_DMSO_4to1_55C.npz", PAL["mix"], f"4:1 mix 55 °C ({slabs['DMF_DMSO_4to1_55C']['gamma_LV_LJPME_mN_m_mean']:.1f} mN/m)", "--"),
        ("slab_DMF_55C.npz", PAL["dmf"], f"DMF 55 °C ({slabs['DMF_55C']['gamma_LV_LJPME_mN_m_mean']:.1f} mN/m)", "-."),
    ):
        d_s = np.load(prof_dir / npz_name)
        z_arr = d_s["z_nm"]
        rho_z = d_s["rho_total_g_cm3"]
        m_z = (z_arr >= 2.0) & (z_arr <= 11.5)
        ax_b.plot(z_arr[m_z], rho_z[m_z], ls=ls, color=col, lw=1.4, label=lbl)

    ax_b.set_xlim(1.7, 11.8)
    ax_b.set_ylim(-0.06, 1.56)
    ax_b.set_xlabel("Slab normal coordinate z (nm)")
    ax_b.set_ylabel("Slab density ρ(z) (g/cm³)")
    ax_b.set_title("Exact LJPME meniscus surface tension", pad=6.0)
    ax_b.legend(loc="upper right", handlelength=1.4, borderpad=0.12, labelspacing=0.15, fontsize=6.0)
    add_panel_label(ax_b, "b")

    # --- Panel c: Microcanonical NVE TCAF Shear Viscosity ---
    eta_55 = [bulk[k]["55C"]["viscosity_eta0_mPas_mean"] for k in solv_keys]
    eta_55_sd = [bulk[k]["55C"]["viscosity_eta0_mPas_sd"] for k in solv_keys]
    eta_100 = [bulk[k]["100C"]["viscosity_eta0_mPas_mean"] for k in solv_keys]
    eta_100_sd = [bulk[k]["100C"]["viscosity_eta0_mPas_sd"] for k in solv_keys]

    ax_c.bar(xa - 0.5 * w_a, eta_55, width=w_a, yerr=eta_55_sd, capsize=2.4, color=PAL["dmso"], alpha=0.86, label="NVE TCAF 55 °C (n = 3)")
    ax_c.bar(xa + 0.5 * w_a, eta_100, width=w_a, yerr=eta_100_sd, capsize=2.4, color=PAL["gbl"], alpha=0.86, label="NVE TCAF 100 °C (n = 3)")
    ax_c.set_xticks(xa)
    ax_c.set_xticklabels(solv_labels, fontsize=6.5)
    yhi_c = max(max(v + s for v, s in zip(eta_55, eta_55_sd)), 1.0) * 1.34
    ax_c.set_ylim(0.0, yhi_c)
    ax_c.set_ylabel("Shear viscosity η₀ (mPa·s)")
    ax_c.set_title("Zero-thermostat-bias NVE viscosity", pad=6.0)
    ax_c.legend(loc="upper right", handlelength=1.3, borderpad=0.12, labelspacing=0.16, fontsize=6.0)
    add_panel_label(ax_c, "c")

    # --- Panel d (Hero): Solvated MAPbI3 Precursor Diffusivity ---
    tr = summary["dilute_mapbi3_transport"]
    t_keys = ["DMF_DMSO_4to1_55C", "DMF_DMSO_4to1_100C", "DMF_55C", "GBL_55C"]
    t_lbls = ["4:1 mix\n55 °C", "4:1 mix\n100 °C", "DMF\n55 °C", "GBL\n55 °C"]
    d_vals = [tr[k]["D_Pb_visc_calibrated_um2_s_mean"] for k in t_keys]
    d_sds = [tr[k]["D_Pb_visc_calibrated_um2_s_sd"] for k in t_keys]
    cols_d = [PAL["mix"], PAL["dmso"], PAL["dmf"], PAL["gbl"]]
    xd = np.arange(len(t_keys))

    ax_d.bar(xd, d_vals, width=0.50, yerr=d_sds, capsize=2.8, color=cols_d, alpha=0.88, label="Calibrated DPb ± SD (n = 3)")
    ax_d.set_xticks(xd)
    ax_d.set_xticklabels(t_lbls, fontsize=6.4)
    yhi_d = max(v + s for v, s in zip(d_vals, d_sds)) * 1.32
    ax_d.set_ylim(0.0, yhi_d)
    ax_d.set_ylabel("Iodoplumbate diffusivity DPb (μm²/s)")
    ax_d.set_title("Yeh–Hummer solvated Pb precursor transport", pad=6.0)
    ax_d.legend(loc="upper right", handlelength=1.3, borderpad=0.12, fontsize=6.0)
    add_panel_label(ax_d, "d")

    out_stem = fig_dir / "md_p1_cosolvent_and_transport"
    save_publication_assets(fig, out_stem, export_dpi=600)
    plt.close(fig)
    print(f"Saved Stage P1 publication assets to {out_stem}.{{svg,pdf,png,tiff}}", flush=True)


if __name__ == "__main__":
    main()
