#!/usr/bin/env python3
"""
Stage P3 Publication Figure Generator (Python / Matplotlib exclusive track).

Renders the 4-panel concentrated iodoplumbate clustering & Couette shear comparison figure
`md_p3_iodoplumbate_and_shear.{svg,pdf,png,tiff}` from `p3_summary.json`, `profiles/*.npz`,
and Organic `stage3_summary.json`, enforcing render-time panel alignment (`1.5 pt`).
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
    "pbi": "#2B5C8F",
    "pbpb": "#C85A32",
    "mix": "#3A7D6B",
    "org": "#B5892E",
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
    project_root = base_dir.parent.parent
    summary = json.loads((base_dir / "p3_summary.json").read_text(encoding="utf-8"))
    prof_dir = base_dir / "profiles"
    fig_dir = base_dir / "figures"

    org_s3_path = project_root / "stage3_cluster_shear" / "stage3_summary.json"
    org_s3 = json.loads(org_s3_path.read_text(encoding="utf-8")) if org_s3_path.exists() else None

    fig = plt.figure(figsize=(7.087, 5.30))
    gs = fig.add_gridspec(
        2, 2, left=0.095, right=0.980, bottom=0.095, top=0.945, wspace=0.33, hspace=0.42
    )
    ax_a = fig.add_subplot(gs[0, 0])
    ax_b = fig.add_subplot(gs[0, 1])
    ax_c = fig.add_subplot(gs[1, 0])
    ax_d = fig.add_subplot(gs[1, 1])

    # --- Panel a: Concentrated MAPbI3 Pb-I & Pb-Pb Pair Correlations ---
    reps_npz = [np.load(prof_dir / f"P3A_assembly_rep{r}.npz") for r in range(3)]
    r_nm = reps_npz[0]["r_nm"]
    g_pbi_mat = np.vstack([d["g_pbi"] for d in reps_npz])
    g_pbpb_mat = np.vstack([d["g_pbpb"] for d in reps_npz])

    g_pbi_m = np.mean(g_pbi_mat, axis=0)
    g_pbi_s = np.std(g_pbi_mat, axis=0, ddof=1)
    g_pbpb_m = np.mean(g_pbpb_mat, axis=0)
    g_pbpb_s = np.std(g_pbpb_mat, axis=0, ddof=1)

    m_r = (r_nm >= 0.25) & (r_nm <= 1.62)
    ax_a.axhline(1.0, color=PAL["slate"], lw=0.7, ls=":")
    ax_a.plot(r_nm[m_r], g_pbi_m[m_r], color=PAL["pbi"], lw=1.5, label="Pb²⁺···I⁻ SSIP g(r) (n = 3)")
    ax_a.fill_between(r_nm[m_r], g_pbi_m[m_r] - g_pbi_s[m_r], g_pbi_m[m_r] + g_pbi_s[m_r], color=PAL["pbi"], alpha=0.18, lw=0)
    ax_a.plot(r_nm[m_r], g_pbpb_m[m_r], "--", color=PAL["pbpb"], lw=1.5, label="Pb²⁺···Pb²⁺ g(r) (n = 3)")
    ax_a.fill_between(r_nm[m_r], g_pbpb_m[m_r] - g_pbpb_s[m_r], g_pbpb_m[m_r] + g_pbpb_s[m_r], color=PAL["pbpb"], alpha=0.18, lw=0)

    yhi_a = max(float(np.max(g_pbi_m[m_r] + g_pbi_s[m_r])), float(np.max(g_pbpb_m[m_r] + g_pbpb_s[m_r])), 3.0) * 1.38
    ax_a.set_xlim(0.21, 1.66)
    ax_a.set_ylim(0.0, yhi_a)
    ax_a.set_xlabel("Pair separation r (nm)")
    ax_a.set_ylabel("Radial distribution g(r)")
    ax_a.set_title("Iodoplumbate coordination & Pb–I–Pb bridges", pad=6.0)
    ax_a.legend(loc="upper right", handlelength=1.4, borderpad=0.12, labelspacing=0.16)
    add_panel_label(ax_a, "a")

    # --- Panel b: Halide-Bridged Cluster Size Distribution P(s_Pb) ---
    bins_s = ["1\n(mono)", "2\n(dimer)", "3\n(trimer)", "≥4\n(chain)"]
    rep_fracs = np.zeros((3, 4), dtype=float)
    for r_i, rep_d in enumerate(summary["self_assembly_replicates"]):
        mf = rep_d["mass_fraction_by_size"]
        for k_str, val in mf.items():
            s_int = int(k_str)
            idx_b = min(s_int - 1, 3)
            rep_fracs[r_i, idx_b] += float(val)

    f_mean = np.mean(rep_fracs, axis=0)
    f_sd = np.std(rep_fracs, axis=0, ddof=1)
    xb = np.arange(4)
    up = summary["upscaled_cluster_and_alignment_parameters"]
    rp_perov = up["rp_iodoplumbate_ensemble_MD_mean"]
    beta_perov = up["beta_Jeffery_MD"]
    rp_org = up["organic_C8_BTBT_comparison"]["rp_C8_BTBT"]

    ax_b.bar(
        xb,
        f_mean,
        width=0.52,
        yerr=f_sd,
        capsize=2.8,
        color=[PAL["pbi"], PAL["mix"], PAL["pbpb"], PAL["org"]],
        alpha=0.88,
        label=f"MAPbI₃ rp = {rp_perov:.2f} (β = {beta_perov:.2f} vs C8 {rp_org:.2f})",
    )
    ax_b.set_xticks(xb)
    ax_b.set_xticklabels(bins_s, fontsize=6.4)
    ax_b.set_ylim(0.0, max(float(np.max(f_mean + f_sd)), 0.65) * 1.36)
    ax_b.set_ylabel("Pb mass fraction w(sPb)")
    ax_b.set_title("Polynuclear [PbsIk] cluster statistics", pad=6.0)
    ax_b.legend(loc="upper right", handlelength=1.2, borderpad=0.12, fontsize=5.9)
    add_panel_label(ax_b, "b")

    # --- Panel c: Laminar Couette Cosolvent Velocity Profiles v_x(z) ---
    d_vel = np.load(prof_dir / "P3B_couette_shear_profiles.npz")
    z_nm = d_vel["z_nm"]
    m_z = (z_nm >= 1.68) & (z_nm <= 4.44)
    for gd_key, col, lbl, ls in (
        ("gd_0.0000", PAL["slate"], "γ̇ = 0 ns⁻¹", ":"),
        ("gd_0.0030", PAL["mix"], "γ̇ = 3 ns⁻¹", "-."),
        ("gd_0.0090", PAL["pbi"], "γ̇ = 9 ns⁻¹", "--"),
        ("gd_0.0200", PAL["pbpb"], "γ̇ = 20 ns⁻¹", "-"),
    ):
        vx_m_s = d_vel[gd_key][m_z] * 1000.0  # nm/ps -> m/s
        ax_c.plot(z_nm[m_z], vx_m_s, ls=ls, color=col, lw=1.4, label=lbl)

    vmax_c = max(float(np.max(np.abs(d_vel["gd_0.0200"][m_z] * 1000.0))), 20.0)
    ax_c.set_xlim(1.50, 4.62)
    ax_c.set_ylim(-vmax_c * 1.25, vmax_c * 1.48)
    ax_c.set_xlabel("Channel height z (nm)")
    ax_c.set_ylabel("Cosolvent velocity vx (m/s)")
    ax_c.set_title("Laminar Couette shear in 4:1 DMF:DMSO", pad=6.0)
    ax_c.legend(loc="upper left", ncol=2, handlelength=1.2, columnspacing=0.7, borderpad=0.10, fontsize=5.9)
    add_panel_label(ax_c, "c")

    # --- Panel d (Hero): Head-to-Head Shear Alignment (C8-BTBT vs MAPbI3) ---
    sw_p = summary["couette_shear_nemd"]["shear_sweep"]
    gd_ns = np.array([row["imposed_gamma_dot_ps_inv"] * 1000.0 for row in sw_p])
    s2_p = np.array([row["S2x_mean"] for row in sw_p])
    s2_p_sem = np.array([row["S2x_sem"] for row in sw_p])
    s4_p = np.array([row["S4x_mean"] for row in sw_p])
    s4_p_sem = np.array([row["S4x_sem"] for row in sw_p])

    ax_d.axhline(0.0, color=PAL["slate"], lw=0.7, ls=":")
    if org_s3 is not None:
        sw_o = org_s3["couette_shear_nemd"]["shear_sweep"]
        gd_o = np.array([row["imposed_gamma_dot_ps_inv"] * 1000.0 for row in sw_o])
        s2_o = np.array([row["Sx_mean"] for row in sw_o])
        s2_o_sem = np.array([row["Sx_sem"] for row in sw_o])
        ax_d.errorbar(
            gd_o, s2_o, yerr=s2_o_sem, fmt="s-", color=PAL["org"], lw=1.5, ms=4.3, capsize=2.5,
            label="Organic C8-BTBT S2x (rod/plate)",
        )

    ax_d.errorbar(
        gd_ns, s2_p, yerr=s2_p_sem, fmt="o-", color=PAL["pbi"], lw=1.5, ms=4.3, capsize=2.5,
        label="Perovskite [PbIxOy] S2x (octahedral)",
    )
    ax_d.errorbar(
        gd_ns, s4_p, yerr=s4_p_sem, fmt="^--", color=PAL["pbpb"], lw=1.3, ms=4.1, capsize=2.4,
        label="Perovskite 4-fold bond S4x",
    )

    ax_d.set_xlim(-1.5, 21.8)
    ax_d.set_ylim(-0.28, 0.68)
    ax_d.set_xlabel("Imposed Couette shear rate γ̇ (ns⁻¹)")
    ax_d.set_ylabel("In-plane orientational order Sx")
    ax_d.set_title("Why isotropic iodoplumbates resist shear", pad=6.0)
    ax_d.legend(loc="upper left", handlelength=1.4, borderpad=0.10, labelspacing=0.16, fontsize=5.9)
    add_panel_label(ax_d, "d")

    out_stem = fig_dir / "md_p3_iodoplumbate_and_shear"
    save_publication_assets(fig, out_stem, export_dpi=600)
    plt.close(fig)
    print(f"Saved Stage P3 publication assets to {out_stem}.{{svg,pdf,png,tiff}}", flush=True)


if __name__ == "__main__":
    main()
