#!/usr/bin/env python3
"""
Stage E4 Publication Figure Generator (Python / Matplotlib exclusive track).

Renders the 4-panel Complete Six-Family Solution-Shearing Grand Unification Atlas figure
`md_e4_six_family_grand_atlas.{svg,pdf,png,tiff}` across `m = 2` (`C8-BTBT`, `TIPS-Pentacene`),
`m = 4` (`MAPbI3`, `CsPbBr3`), and `m = 6` (`ZnO Sol-Gel`), enforcing `1.5 pt` panel alignment.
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
        "xtick.labelsize": 6.4,
        "ytick.labelsize": 7.0,
        "legend.fontsize": 5.7,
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
    "violet": "#6D5ACF",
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


def grain_boundary_mask(gid: np.ndarray) -> np.ndarray:
    gb = np.zeros_like(gid, dtype=bool)
    gb[:, :-1] |= (gid[:, :-1] != gid[:, 1:]) & (gid[:, :-1] > 0) & (gid[:, 1:] > 0)
    gb[:-1, :] |= (gid[:-1, :] != gid[1:, :]) & (gid[:-1, :] > 0) & (gid[1:, :] > 0)
    return gb


def render_mfold_orientation_rgb(theta_deg: np.ndarray, c_nm: np.ndarray, gid: np.ndarray, m_fold: int = 6, c_scale: float = 45.0) -> np.ndarray:
    period = 360.0 / float(m_fold)
    half_p = 0.5 * period
    wrapped = np.mod(np.maximum(theta_deg, 0.0), period)
    dev = np.minimum(wrapped, period - wrapped) / half_p
    c_norm = np.clip(c_nm / max(1.0, c_scale), 0.0, 1.0)

    c0 = np.array([0.14, 0.48, 0.42])
    c1 = np.array([0.22, 0.42, 0.65])
    c2 = np.array([0.78, 0.42, 0.22])

    rgb = np.ones((*theta_deg.shape, 3), dtype=float) * 0.95
    m1 = dev <= 0.5
    w1 = dev / 0.5
    w2 = (dev - 0.5) / 0.5
    for ch in range(3):
        col = np.where(m1, (1.0 - w1) * c0[ch] + w1 * c1[ch], (1.0 - w2) * c1[ch] + w2 * c2[ch])
        rgb[..., ch] = (1.0 - c_norm) * 0.95 + c_norm * col

    gid_int = np.rint(gid).astype(int)
    rgb[grain_boundary_mask(gid_int)] = np.array([0.10, 0.10, 0.10])
    return np.clip(rgb, 0.0, 1.0)


def main() -> None:
    base_dir = Path(__file__).resolve().parent
    project_root = base_dir.parent.parent
    summary = json.loads((base_dir / "e4_summary.json").read_text(encoding="utf-8"))
    s4_org = json.loads((project_root / "stage4_upscaling" / "stage4_summary.json").read_text(encoding="utf-8"))
    prof_dir = base_dir / "profiles"
    fig_dir = base_dir / "figures"

    fig = plt.figure(figsize=(7.087, 5.30))
    gs = fig.add_gridspec(2, 2, left=0.095, right=0.980, bottom=0.095, top=0.945, wspace=0.33, hspace=0.42)
    ax_a = fig.add_subplot(gs[0, 0])
    ax_b = fig.add_subplot(gs[0, 1])
    ax_c = fig.add_subplot(gs[1, 0])
    ax_d = fig.add_subplot(gs[1, 1])

    v19 = summary["v19_expansion_results"]
    v17_tips = summary["v17_tips_pentacene_bilayer"]

    # --- Panel a: Two Organic Blends Coating Speed Window (TIPS-Pent/Toluene vs C8-BTBT/CB) ---
    u_tips = [120.0, 240.0, 320.0, 500.0]
    s2_tips = [v19[f"e4_v19_TIPS_U{int(u)}"]["order_S2x"] for u in u_tips]
    cov_tips = [v19[f"e4_v19_TIPS_U{int(u)}"]["crystal_coverage"] for u in u_tips]

    u_c8 = [100.0, 200.0, 250.0, 300.0, 500.0]
    s2_c8 = [s4_org["v19_2d_ribbon_results"][f"v19_md_OH_U{int(u)}"]["order_S2x"] for u in u_c8]

    ax_a.fill_between([220.0, 380.0], -0.04, 1.02, color="#E8F1EE", alpha=0.80, lw=0, label="Toluene optimal window")
    ax_a.plot(
        u_tips, s2_tips, "s-", color=PAL["blue"], lw=1.6, ms=4.5,
        label=f"TIPS-Pent S2x (PS pur. {v17_tips['bottom_PS_purity']*100:.0f}%)",
    )
    ax_a.plot(u_c8, s2_c8, "o--", color=PAL["gold"], lw=1.3, ms=4.0, label="C8-BTBT in CB S2x (40 °C)")
    ax_a.plot(u_tips, cov_tips, "^:", color=PAL["teal"], lw=1.2, ms=3.8, label="TIPS-Pent coverage")

    ax_a.set_xlim(80.0, 530.0)
    ax_a.set_ylim(-0.04, 1.68)
    ax_a.set_xlabel("Blade coating speed U (μm/s)")
    ax_a.set_ylabel("Order S2x / crystal coverage")
    ax_a.set_title("Toluene volatility shifts organic window", pad=6.0)
    ax_a.legend(loc="upper right", handlelength=1.2, borderpad=0.08, labelspacing=0.14)
    add_panel_label(ax_a, "a")

    # --- Panel b: CsPbBr3 (m = 4) & ZnO Sol-Gel (m = 6) Pinhole & Necking Control ---
    cases_b = [
        ("e4_v19_CsPbBr3_T65_flat", "Cs 65°C\nflat"),
        ("e4_v19_CsPbBr3_T125_flat", "Cs 125°C\nflat"),
        ("e4_v19_CsPbBr3_T125_necking", "Cs 125°C\nneck"),
        ("e4_v19_ZnO_T60_flat", "Zn 60°C\nflat"),
        ("e4_v19_ZnO_T95_flat", "Zn 95°C\nflat"),
        ("e4_v19_ZnO_T95_necking", "Zn 95°C\nneck"),
    ]
    xb = np.arange(len(cases_b))
    wb = 0.36
    dom_b = [1.0 / max(1.0, float(v19[k]["nucleated_grains"])) for k, _ in cases_b]
    pin_b = [min(1.05, float(v19[k]["mean_pinhole_risk"]) * 8.0) for k, _ in cases_b]

    ax_b.bar(xb - 0.5 * wb, dom_b, width=wb, color=PAL["teal"], alpha=0.88, label="Single-domain 1/Ng")
    ax_b.bar(xb + 0.5 * wb, pin_b, width=wb, color=PAL["terra"], alpha=0.88, label="Pinhole index (×8)")
    ax_b.set_xticks(xb)
    ax_b.set_xticklabels([lbl for _, lbl in cases_b], fontsize=5.6)
    ax_b.set_ylim(0.0, 1.46)
    ax_b.set_ylabel("Dimensionless quality / defect index")
    ax_b.set_title("CsPbBr₃ (m = 4) & ZnO (m = 6) closure", pad=6.0)
    ax_b.legend(loc="upper left", handlelength=1.2, borderpad=0.10, labelspacing=0.15)
    add_panel_label(ax_b, "b")

    # --- Panel c: Complete 6-Family Atomistic-to-Continuum Grand Unification Map ---
    atlas = summary["six_family_master_atlas"]
    pts_c = [
        ("1_C8BTBT_PS_CB", "s", PAL["gold"], "C8-BTBT:PS / CB (m = 2)"),
        ("2_TIPS_Pentacene_PS_Toluene", "P", PAL["blue"], "TIPS-Pent:PS / TOL (m = 2)"),
        ("3_MAPbI3_DMF_DMSO", "D", PAL["terra"], "MAPbI₃ / DMF:DMSO (m = 4)"),
        ("4_MAPbI3_GBL_ITC", "^", PAL["slate"], "MAPbI₃ / GBL ITC (m = 4)"),
        ("5_CsPbBr3_DMSO", "v", PAL["violet"], "CsPbBr₃ / DMSO (m = 4)"),
        ("6_ZnO_SolGel_2ME_MEA", "o", PAL["teal"], "ZnO sol-gel / 2-ME (m = 6)"),
    ]
    e_max_kK = max(float(atlas[k]["E_adduct_over_R_K_MD"]) / 1000.0 for k, _, _, _ in pts_c)
    yz_top = max(e_max_kK, 6.5) * 1.12

    ax_c.fill_between([0.38, 0.90], -0.45, yz_top, color="#E8F1EE", alpha=0.72, lw=0)
    ax_c.fill_between([0.00, 0.38], -0.45, yz_top, color="#F9EFE8", alpha=0.65, lw=0)
    ax_c.plot([0.38, 0.38], [-0.45, yz_top], "--", color=PAL["slate"], lw=0.75)

    for idx_p, (akey, mk, col, lbl) in enumerate(pts_c):
        bx = float(atlas[akey]["beta_Jeffery_MD"])
        ey = float(atlas[akey]["E_adduct_over_R_K_MD"]) / 1000.0
        # Slight horizontal visual offset only if two inorganic points coincide within 0.015
        if akey == "4_MAPbI3_GBL_ITC":
            bx += 0.025
        elif akey == "5_CsPbBr3_DMSO":
            bx -= 0.020
        ax_c.scatter([bx], [ey], marker=mk, s=44, color=col, edgecolors="#111111", lw=0.65, zorder=5, label=lbl)

    ax_c.set_xlim(0.0, 0.88)
    ax_c.set_ylim(-0.45, yz_top * 2.02)
    ax_c.set_xlabel("MD Jeffery shape factor βJeffery")
    ax_c.set_ylabel("MD desolvation barrier Eadduct/R (10³ K)")
    ax_c.set_title("Six-family cross-symmetry master atlas", pad=6.0)
    ax_c.legend(loc="upper right", ncol=1, handlelength=1.0, borderpad=0.06, labelspacing=0.12, fontsize=5.5)
    add_panel_label(ax_c, "c")

    # --- Panel d (Hero): Split m = 6 Hexagonal ZnO Micrograph (Top: Flat Mosaic vs Bottom: 40 um Necking Single Crystal) ---
    maps = np.load(prof_dir / "e4_v19_maps.npz")
    rgb_flat = render_mfold_orientation_rgb(maps["zno_flat_theta_deg"], maps["zno_flat_crystal_nm"], maps["zno_flat_grain_id"], m_fold=6)
    rgb_neck = render_mfold_orientation_rgb(maps["zno_necking_theta_deg"], maps["zno_necking_crystal_nm"], maps["zno_necking_grain_id"], m_fold=6)

    ny_m = rgb_flat.shape[0]
    half_ny = ny_m // 2
    q1 = ny_m // 4
    comp_rgb = np.zeros_like(rgb_flat)
    comp_rgb[:half_ny, :, :] = rgb_neck[q1 : q1 + half_ny, :, :]
    comp_rgb[half_ny:, :, :] = rgb_flat[half_ny:, :, :]

    ax_d.imshow(comp_rgb, origin="lower", extent=[0.0, 200.0, 0.0, 100.0], aspect="auto")
    ax_d.axhline(50.0, color="#111111", lw=1.0, ls="--")
    ax_d.text(
        6.0, 88.0, "ZnO flat blade (95 °C m = 6 mosaic)", color="#111111", fontsize=5.8, fontweight="bold", ha="left", va="top",
        bbox={"facecolor": "#FFFFFF", "alpha": 0.80, "edgecolor": "none", "pad": 1.0},
    )
    ax_d.text(
        6.0, 43.0, "40 μm necking (m = 6 single crystal)", color="#111111", fontsize=5.8, fontweight="bold", ha="left", va="top",
        bbox={"facecolor": "#FFFFFF", "alpha": 0.80, "edgecolor": "none", "pad": 1.0},
    )
    ax_d.plot([158.0, 188.0], [9.0, 9.0], color="#111111", lw=2.2, solid_capstyle="butt")
    ax_d.text(
        173.0, 13.0, "30 μm", color="#111111", fontsize=6.2, fontweight="bold", ha="center", va="bottom",
        bbox={"facecolor": "#FFFFFF", "alpha": 0.78, "edgecolor": "none", "pad": 0.8},
    )
    ax_d.spines["top"].set_visible(True)
    ax_d.spines["right"].set_visible(True)
    ax_d.set_xlabel("Coating direction x (μm)")
    ax_d.set_ylabel("Split y (μm)")
    ax_d.set_title("Zero-tuning m = 6 hexagonal ZnO single crystal", pad=6.0)
    add_panel_label(ax_d, "d")

    out_stem = fig_dir / "md_e4_six_family_grand_atlas"
    save_publication_assets(fig, out_stem, export_dpi=600)
    plt.close(fig)
    print(f"Saved Stage E4 publication assets to {out_stem}.{{svg,pdf,png,tiff}}", flush=True)


if __name__ == "__main__":
    main()
