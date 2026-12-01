#!/usr/bin/env python3
"""
Stage 3 Publication Figure Generator (Python / Matplotlib exclusive track).

Renders the 4-panel pre-nucleation self-assembly & Couette shear alignment figure
`md_stage3_clusters_and_shear.{svg,pdf,png,tiff}` from `stage3_summary.json` and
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
        "legend.fontsize": 6.6,
        "axes.spines.right": False,
        "axes.spines.top": False,
        "axes.linewidth": 0.8,
        "xtick.major.width": 0.8,
        "ytick.major.width": 0.8,
        "legend.frameon": False,
    }
)

PAL = {
    "teal": "#3A7D6B",
    "blue": "#2B5C8F",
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


def main() -> None:
    base_dir = Path(__file__).resolve().parent
    summary = json.loads((base_dir / "stage3_summary.json").read_text(encoding="utf-8"))
    prof_dir = base_dir / "profiles"
    fig_dir = base_dir / "figures"

    fig = plt.figure(figsize=(7.087, 5.20))
    gs = fig.add_gridspec(
        2, 2, left=0.095, right=0.980, bottom=0.095, top=0.945, wspace=0.33, hspace=0.40
    )
    ax_a = fig.add_subplot(gs[0, 0])
    ax_b = fig.add_subplot(gs[0, 1])
    ax_c = fig.add_subplot(gs[1, 0])
    ax_d = fig.add_subplot(gs[1, 1])

    # --- Panel a: Supersaturated BTBT Core-Core & S...S Radial Distribution Functions ---
    reps_npz = [np.load(prof_dir / f"3A_self_assembly_rep{r}.npz") for r in range(3)]
    r_nm = reps_npz[0]["r_nm"]
    g_core_mean = np.mean([d["g_core"] for d in reps_npz], axis=0)
    g_core_sd = np.std([d["g_core"] for d in reps_npz], axis=0, ddof=1)
    g_ss_mean = np.mean([d["g_ss"] for d in reps_npz], axis=0)
    g_ss_sd = np.std([d["g_ss"] for d in reps_npz], axis=0, ddof=1)

    m_r = (r_nm >= 0.28) & (r_nm <= 1.92)
    rm = r_nm[m_r]
    gc_m, gc_s = g_core_mean[m_r], g_core_sd[m_r]
    gs_m, gs_s = g_ss_mean[m_r], g_ss_sd[m_r]

    ax_a.axhline(1.0, color=PAL["slate"], lw=0.7, ls=":")
    ax_a.axvline(0.72, color=PAL["slate"], lw=0.8, ls="--", label="Cluster shell cutoff (0.72 nm)")
    ax_a.plot(rm, gc_m, color=PAL["teal"], lw=1.6, label="BTBT core–core g(r) (n = 3)")
    ax_a.fill_between(rm, gc_m - gc_s, gc_m + gc_s, color=PAL["teal"], alpha=0.18, lw=0)
    ax_a.plot(rm, gs_m, color=PAL["terra"], lw=1.3, ls="-.", label="Intermolecular S···S g(r)")
    ax_a.fill_between(rm, gs_m - gs_s, gs_m + gs_s, color=PAL["terra"], alpha=0.15, lw=0)
    ax_a.set_xlim(0.24, 1.96)
    ax_a.set_ylim(-0.08, 2.35)
    ax_a.set_xlabel("Pair separation r (nm)")
    ax_a.set_ylabel("Radial distribution g(r)")
    ax_a.set_title("Supersaturated π–π & S···S packing", pad=6.0)
    ax_a.legend(loc="upper right", handlelength=1.5, borderpad=0.15, labelspacing=0.22)
    add_panel_label(ax_a, "a")

    # --- Panel b: Pre-Nucleation Cluster Size Distribution & Aspect Ratio ---
    reps_json = summary["self_assembly_replicates"]
    max_s = min(6, max(int(k) for r in reps_json for k in r["mass_fraction_by_size"]))
    s_bins = list(range(1, max_s + 1))
    s_labels = [str(s) if s < max_s else f"≥{max_s}" for s in s_bins]
    frac_mat = np.zeros((3, len(s_bins)), dtype=float)
    for r_i, r_obj in enumerate(reps_json):
        for k_str, val in r_obj["mass_fraction_by_size"].items():
            s_val = int(k_str)
            idx_b = min(s_val, max_s) - 1
            frac_mat[r_i, idx_b] += float(val)
    frac_mean = np.mean(frac_mat, axis=0)
    frac_sd = np.std(frac_mat, axis=0, ddof=1)

    up3 = summary["upscaled_cluster_and_alignment_parameters"]
    x_s = np.arange(len(s_bins))
    ax_b.bar(x_s, frac_mean, width=0.56, yerr=frac_sd, capsize=2.8, color=PAL["blue"], alpha=0.88, label="Mass fraction w(s) (n = 3)")
    ax_b.set_xticks(x_s)
    ax_b.set_xticklabels(s_labels)
    ax_b.set_ylim(0.0, max(float(np.max(frac_mean + frac_sd)), 0.5) * 1.25)
    ax_b.set_xlabel("Pre-nucleation cluster aggregation number s")
    ax_b.set_ylabel("Mass-weighted fraction w(s)")
    ax_b.set_title("Oligomer population & Jeffery shape", pad=6.0)
    ax_b.text(
        0.97,
        0.74,
        f"rp(MD) = {up3['rp_oligomer_MD_mean']:.2f} ± {up3['rp_oligomer_MD_sd']:.2f}\n"
        f"βJeffery(MD) = {up3['beta_Jeffery_MD']:.3f}\n"
        f"R(Pe=1) = {up3['perrin_critical_platelet_radius_Pe1_nm']:.1f} nm",
        transform=ax_b.transAxes,
        ha="right",
        va="top",
        fontsize=6.6,
        color="#222222",
    )
    ax_b.legend(loc="upper right", handlelength=1.4, borderpad=0.15)
    add_panel_label(ax_b, "b")

    # --- Panel c: Explicit Couette Channel Solvent Velocity Profiles v_x(z) ---
    cou_npz = np.load(prof_dir / "3B_couette_shear_profiles.npz")
    z_nm = cou_npz["z_nm"]
    sweep = summary["couette_shear_nemd"]["shear_sweep"]
    cols_c = [PAL["slate"], PAL["blue"], PAL["teal"], PAL["terra"]]
    for item, col in zip(sweep, cols_c):
        gd_imp = item["imposed_gamma_dot_ps_inv"]
        gd_act_ns = item["measured_interior_gamma_dot_ps_inv"] * 1000.0
        key = f"gd_{gd_imp:.4f}"
        if key in cou_npz:
            ax_c.plot(
                z_nm,
                cou_npz[key] * 1000.0,
                "o-",
                color=col,
                lw=1.3,
                ms=3.5,
                label=f"γ̇wall = {gd_imp * 1000.0:.0f} ns⁻¹ (fluid {gd_act_ns:.1f})",
            )
    ax_c.axhline(0.0, color=PAL["slate"], lw=0.7, ls=":")
    ax_c.set_ylim(-26.0, 32.0)
    ax_c.set_xlabel("Channel height z (nm)")
    ax_c.set_ylabel("Solvent flow velocity vx (m/s)")
    ax_c.set_title("Atomistic laminar Couette velocity profiles", pad=6.0)
    ax_c.legend(loc="upper left", handlelength=1.4, borderpad=0.15, labelspacing=0.18, fontsize=6.1)
    add_panel_label(ax_c, "c")

    # --- Panel d (Hero): In-Plane Nematic Flow Alignment S_x vs Wall Shear Rate ---
    gd_imp_ns = np.array([item["imposed_gamma_dot_ps_inv"] * 1000.0 for item in sweep], dtype=float)
    sx_mean = np.array([item["Sx_mean"] for item in sweep], dtype=float)
    sx_sem = np.array([item["Sx_sem"] for item in sweep], dtype=float)

    ax_d.axhline(0.0, color=PAL["slate"], lw=0.7, ls=":")
    ax_d.errorbar(
        gd_imp_ns,
        sx_mean,
        yerr=sx_sem,
        fmt="o-",
        color=PAL["terra"],
        lw=1.6,
        ms=5.2,
        capsize=3.0,
        label="Explicit-wall NEMD Sx ± SEM",
    )
    ax_d.set_xlim(-1.2, 22.0)
    ax_d.set_ylim(-0.34, 0.42)
    ax_d.set_xlabel("Imposed Couette wall shear rate γ̇wall (ns⁻¹)")
    ax_d.set_ylabel("In-plane alignment Sx = ⟨cos 2θ⟩")
    ax_d.set_title("Shear-induced C8-BTBT axial alignment", pad=6.0)
    ax_d.legend(loc="upper left", handlelength=1.5, borderpad=0.15)
    add_panel_label(ax_d, "d")

    out_stem = fig_dir / "md_stage3_clusters_and_shear"
    save_publication_assets(fig, out_stem, export_dpi=600)
    plt.close(fig)
    print(f"Saved Stage 3 publication assets to {out_stem}.{{svg,pdf,png,tiff}}", flush=True)


if __name__ == "__main__":
    main()
