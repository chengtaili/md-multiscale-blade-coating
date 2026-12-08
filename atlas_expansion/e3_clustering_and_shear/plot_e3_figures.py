#!/usr/bin/env python3
"""
Stage E3 Publication Figure Generator (Python / Matplotlib exclusive track).

Renders the 4-panel cross-symmetry concentrated clustering & Couette shear alignment figure
`md_e3_cross_symmetry_shear.{svg,pdf,png,tiff}` across `TIPS-Pentacene` (`m = 2`),
`CsPbBr3` (`m = 4`), `ZnO Sol-Gel` (`m = 6`), and reference `C8-BTBT` / `MAPbI3`.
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
    "tips": "#2B5C8F",
    "zno": "#3A7D6B",
    "cs": "#C85A32",
    "c8": "#B5892E",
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
    summary = json.loads((base_dir / "e3_summary.json").read_text(encoding="utf-8"))
    s3_org = json.loads((project_root / "stage3_cluster_shear" / "stage3_summary.json").read_text(encoding="utf-8"))
    p3_per = json.loads((project_root / "perovskite_unification" / "p3_iodoplumbate_shear" / "p3_summary.json").read_text(encoding="utf-8"))
    prof_dir = base_dir / "profiles"
    fig_dir = base_dir / "figures"

    fig = plt.figure(figsize=(7.087, 5.30))
    gs = fig.add_gridspec(2, 2, left=0.095, right=0.980, bottom=0.095, top=0.945, wspace=0.33, hspace=0.42)
    ax_a = fig.add_subplot(gs[0, 0])
    ax_b = fig.add_subplot(gs[0, 1])
    ax_c = fig.add_subplot(gs[1, 0])
    ax_d = fig.add_subplot(gs[1, 1])

    # --- Panel a: TIPS-Pentacene Brickwork Core RDF vs ZnO Acetate-Bridge RDF ---
    d_tips = [np.load(prof_dir / f"E3A_TIPS_rep{r}.npz") for r in range(3)]
    r_t = d_tips[0]["r_nm"]
    gt_m = np.mean([d["g_core"] for d in d_tips], axis=0)
    gt_s = np.std([d["g_core"] for d in d_tips], axis=0, ddof=1)

    d_zn = [np.load(prof_dir / f"E3A_ZnO_SolGel_rep{r}.npz") for r in range(3)]
    r_z = d_zn[0]["r_nm"]
    gz_m = np.mean([d["g_mm"] for d in d_zn], axis=0)
    gz_s = np.std([d["g_mm"] for d in d_zn], axis=0, ddof=1)

    mt = (r_t >= 0.36) & (r_t <= 1.65)
    mz = (r_z >= 0.28) & (r_z <= 1.65)
    ax_a.axhline(1.0, color=PAL["slate"], lw=0.7, ls=":")
    ax_a.plot(r_t[mt], gt_m[mt], color=PAL["tips"], lw=1.5, label="TIPS-Pentacene core g(r) (n = 3)")
    ax_a.fill_between(r_t[mt], np.maximum(0.02, gt_m[mt] - gt_s[mt]), gt_m[mt] + gt_s[mt], color=PAL["tips"], alpha=0.17, lw=0)
    ax_a.plot(r_z[mz], gz_m[mz], "--", color=PAL["zno"], lw=1.5, label="Zn²⁺···Zn²⁺ acetate bridge (n = 3)")
    ax_a.fill_between(r_z[mz], np.maximum(0.02, gz_m[mz] - gz_s[mz]), gz_m[mz] + gz_s[mz], color=PAL["zno"], alpha=0.17, lw=0)

    yhi_a = max(float(np.max(gt_m[mt] + gt_s[mt])), float(np.max(gz_m[mz] + gz_s[mz])), 2.5) * 1.38
    ax_a.set_xlim(0.24, 1.70)
    ax_a.set_ylim(0.0, yhi_a)
    ax_a.set_xlabel("Pair separation r (nm)")
    ax_a.set_ylabel("Radial distribution g(r)")
    ax_a.set_title("Brickwork π-stacking & Zn–OAc–Zn bridges", pad=6.0)
    ax_a.legend(loc="upper right", handlelength=1.3, borderpad=0.10, labelspacing=0.15)
    add_panel_label(ax_a, "a")

    # --- Panel b: Five-System Precursor Jeffery Shape Factor Comparison ---
    up_e = summary["upscaled_anisotropy_parameters"]
    up_o = s3_org["upscaled_cluster_and_alignment_parameters"]
    up_p = p3_per["upscaled_cluster_and_alignment_parameters"]

    sys_b = [
        ("C8-BTBT\n(m = 2)", float(up_o["beta_Jeffery_MD"]), PAL["c8"]),
        ("TIPS-Pent\n(m = 2)", float(up_e["TIPS_Pentacene"]["beta_Jeffery_MD"]), PAL["tips"]),
        ("MAPbI₃\n(m = 4)", float(up_p["beta_Jeffery_MD"]), PAL["slate"]),
        ("CsPbBr₃\n(m = 4)", float(up_e["CsPbBr3"]["beta_Jeffery_MD"]), PAL["cs"]),
        ("ZnO sol-gel\n(m = 6)", float(up_e["ZnO_SolGel"]["beta_Jeffery_MD"]), PAL["zno"]),
    ]
    xb = np.arange(len(sys_b))
    bvals = [x[1] for x in sys_b]
    ax_b.bar(xb, bvals, width=0.52, color=[x[2] for x in sys_b], alpha=0.88, label="MD Jeffery shape factor βJeffery")
    ax_b.set_xticks(xb)
    ax_b.set_xticklabels([x[0] for x in sys_b], fontsize=6.0)
    ax_b.set_ylim(0.0, 1.05)
    ax_b.set_ylabel("Jeffery shape factor βJeffery")
    ax_b.set_title("Universal m = 2 vs m = 4, 6 anisotropy split", pad=6.0)
    ax_b.legend(loc="upper right", handlelength=1.2, borderpad=0.10)
    add_panel_label(ax_b, "b")

    # --- Panel c: Profile-Unbiased Couette Velocity Profiles at 20 ns^-1 ---
    for fn, col, lbl, ls in (
        ("E3B_couette_TIPS_Toluene.npz", PAL["tips"], "Toluene + TIPS-Pent (45 °C)", "-"),
        ("E3B_couette_ZnO_2ME.npz", PAL["zno"], "2-ME + Zn sol-gel (55 °C)", "--"),
        ("E3B_couette_CsPbBr3_DMSO.npz", PAL["cs"], "DMSO + CsPbBr₃ (55 °C)", "-."),
    ):
        dv = np.load(prof_dir / fn)
        z_arr = dv["z_nm"]
        # Normalize z to [0, 1] channel fraction (z - z_min)/(z_max - z_min) for overlay across liquid-matched gaps
        z_norm = (z_arr - z_arr[0]) / max(z_arr[-1] - z_arr[0], 1e-6)
        m_i = (z_norm >= 0.08) & (z_norm <= 0.92)
        ax_c.plot(z_norm[m_i], dv["gd_0.0200"][m_i] * 1000.0, ls=ls, color=col, lw=1.4, label=lbl)

    ax_c.axhline(0.0, color=PAL["slate"], lw=0.7, ls=":")
    ax_c.set_xlim(0.0, 1.0)
    ax_c.set_ylim(-42.0, 52.0)
    ax_c.set_xlabel("Normalized channel height (z − zbot) / H")
    ax_c.set_ylabel("Solvent velocity vx at 20 ns⁻¹ (m/s)")
    ax_c.set_title("Profile-unbiased linear Couette transfer", pad=6.0)
    ax_c.legend(loc="upper left", handlelength=1.3, borderpad=0.10, labelspacing=0.15)
    add_panel_label(ax_c, "c")

    # --- Panel d (Hero): Shear Alignment Across C8-BTBT & TIPS-Pentacene (m=2) vs CsPbBr3 (m=4) & ZnO (m=6) ---
    ax_d.axhline(0.0, color=PAL["slate"], lw=0.7, ls=":")
    sw_c8 = s3_org["couette_shear_nemd"]["shear_sweep"]
    ax_d.errorbar(
        np.array([r["imposed_gamma_dot_ps_inv"] * 1000.0 for r in sw_c8]),
        np.array([r["Sx_mean"] for r in sw_c8]),
        yerr=np.array([r["Sx_sem"] for r in sw_c8]),
        fmt="D-", color=PAL["c8"], lw=1.4, ms=3.8, capsize=2.2, label="C8-BTBT 1D lath S2x (m = 2)"
    )
    for key, col, mk, lbl in (
        ("TIPS_Toluene", PAL["tips"], "s-", "TIPS-Pent 2D tile S2x (m = 2)"),
        ("CsPbBr3_DMSO", PAL["cs"], "o--", "CsPbBr₃ S4x (m = 4)"),
        ("ZnO_2ME", PAL["zno"], "^-.", "ZnO sol-gel S6x (m = 6)"),
    ):
        sw = summary["couette_shear"][key]["shear_sweep"]
        gd_ns = np.array([r["imposed_gamma_dot_ps_inv"] * 1000.0 for r in sw])
        ym = np.array([r["Sm_x_mean"] for r in sw])
        ys = np.array([r["Sm_x_sem"] for r in sw])
        ax_d.errorbar(gd_ns, ym, yerr=ys, fmt=mk, color=col, lw=1.5, ms=4.0, capsize=2.2, label=lbl)

    ax_d.set_xlim(-1.5, 21.8)
    ax_d.set_ylim(-0.33, 0.56)
    ax_d.set_xlabel("Imposed Couette shear rate γ̇ (ns⁻¹)")
    ax_d.set_ylabel("In-plane orientational order")
    ax_d.set_title("Brickwork acenes align; m = 4, 6 tumble", pad=6.0)
    ax_d.legend(loc="upper left", handlelength=1.3, borderpad=0.10, labelspacing=0.16)
    add_panel_label(ax_d, "d")

    out_stem = fig_dir / "md_e3_cross_symmetry_shear"
    save_publication_assets(fig, out_stem, export_dpi=600)
    plt.close(fig)
    print(f"Saved Stage E3 publication assets to {out_stem}.{{svg,pdf,png,tiff}}", flush=True)


if __name__ == "__main__":
    main()
