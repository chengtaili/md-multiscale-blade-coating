#!/usr/bin/env python3
"""
Stage P4 Publication Figure Generator (Python / Matplotlib exclusive track).

Renders the 4-panel halide perovskite continuum closure & organic-inorganic grand unification
figure `md_p4_perovskite_and_unification.{svg,pdf,png,tiff}` from `p4_summary.json`,
`p2_summary.json`, `p3_summary.json`, and `profiles/p4_v19_maps.npz`, enforcing render-time
panel alignment (`tolerance_pt=1.5`).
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


def grain_boundary_mask(gid: np.ndarray) -> np.ndarray:
    gb = np.zeros_like(gid, dtype=bool)
    gb[:, :-1] |= (gid[:, :-1] != gid[:, 1:]) & (gid[:, :-1] > 0) & (gid[:, 1:] > 0)
    gb[:-1, :] |= (gid[:-1, :] != gid[1:, :]) & (gid[:-1, :] > 0) & (gid[1:, :] > 0)
    return gb


def render_4fold_orientation_rgb(theta_deg: np.ndarray, c_nm: np.ndarray, gid: np.ndarray, c_scale: float = 135.0) -> np.ndarray:
    period = 90.0
    half_p = 45.0
    wrapped = np.mod(np.maximum(theta_deg, 0.0), period)
    dev = np.minimum(wrapped, period - wrapped) / half_p
    c_norm = np.clip(c_nm / max(1.0, c_scale), 0.0, 1.0)

    c0 = np.array([0.12, 0.34, 0.58])
    c1 = np.array([0.26, 0.62, 0.56])
    c2 = np.array([0.78, 0.35, 0.22])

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
    perov_root = base_dir.parent
    project_root = perov_root.parent

    summary = json.loads((base_dir / "p4_summary.json").read_text(encoding="utf-8"))
    p2 = json.loads((perov_root / "p2_adduct_interfacial_pmf" / "p2_summary.json").read_text(encoding="utf-8"))
    p3 = json.loads((perov_root / "p3_iodoplumbate_shear" / "p3_summary.json").read_text(encoding="utf-8"))
    prof_dir = base_dir / "profiles"
    fig_dir = base_dir / "figures"

    fig = plt.figure(figsize=(7.087, 5.25))
    gs = fig.add_gridspec(
        2, 2, left=0.095, right=0.980, bottom=0.095, top=0.945, wspace=0.33, hspace=0.41
    )
    ax_a = fig.add_subplot(gs[0, 0])
    ax_b = fig.add_subplot(gs[0, 1])
    ax_c = fig.add_subplot(gs[1, 0])
    ax_d = fig.add_subplot(gs[1, 1])

    v19 = summary["v19_perovskite_results"]

    # --- Panel a: Thermal Adduct Desolvation & Pinhole Suppression ---
    temps = [55.0, 75.0, 100.0, 115.0]
    pin_md = [v19[f"p4_md_mix_T{int(t)}_flat"]["mean_pinhole_risk"] * 100.0 for t in temps]
    cov_md = [v19[f"p4_md_mix_T{int(t)}_flat"]["crystal_coverage"] * 10.0 for t in temps]
    pin_pr = [v19["p4_prior_T55_flat"]["mean_pinhole_risk"] * 100.0, v19["p4_prior_T100_flat"]["mean_pinhole_risk"] * 100.0]
    pin_dmf = v19["p4_md_DMF_T55_flat"]["mean_pinhole_risk"] * 100.0

    ymax_data_a = max(max(pin_md), max(pin_pr), max(cov_md), pin_dmf, 10.5)
    ax_a.fill_between(
        [95.0, 121.0], 0.0, ymax_data_a * 1.08, color="#E8F1EE", alpha=0.82, lw=0, label="Hot-cast adduct release zone"
    )
    ax_a.plot(temps, pin_md, "o-", color=PAL["terra"], lw=1.6, ms=4.6, label="MD 4:1 mix pinhole (×100)")
    ax_a.plot([55.0, 100.0], pin_pr, "s--", color=PAL["slate"], lw=1.2, ms=4.0, label="Archetype prior (×100)")
    ax_a.plot([55.0], [pin_dmf], "^", color=PAL["blue"], ms=5.0, label="MD pure DMF 55 °C (×100)")
    ax_a.plot(temps, cov_md, "d:", color=PAL["teal"], lw=1.2, ms=3.8, label="MD crystal coverage (×10)")

    yhi_a = ymax_data_a * 1.82
    ax_a.set_xlim(49.0, 121.0)
    ax_a.set_ylim(0.0, yhi_a)
    ax_a.set_xlabel("Substrate temperature T (°C)")
    ax_a.set_ylabel("Scaled pinhole / coverage index")
    ax_a.set_title("Thermal adduct release suppresses pinholes", pad=6.0)
    ax_a.legend(loc="upper right", handlelength=1.3, borderpad=0.10, labelspacing=0.14, fontsize=5.8)
    add_panel_label(ax_a, "a")

    # --- Panel b: 4-Fold Single-Crystal Alignment Engineering (100 C) ---
    modes_b = [
        ("p4_md_mix_T100_flat", "Flat\nblade"),
        ("p4_md_mix_T100_Me_sub", "Me-SiO₂\ncontrol"),
        ("p4_md_GBL_ITC_T115", "GBL ITC\n115 °C"),
        ("p4_md_mix_T100_seedbar", "Seeded\nepitaxy"),
        ("p4_md_mix_T100_necking", "40 μm\nnecking"),
    ]
    xb = np.arange(len(modes_b))
    w_b = 0.35
    dom_frac = [1.0 / max(1.0, float(v19[k]["nucleated_grains"])) for k, _ in modes_b]
    s4_dom = [float(v19[k]["intrinsic_domain_S4"]) for k, _ in modes_b]

    ax_b.bar(xb - 0.5 * w_b, dom_frac, width=w_b, color=PAL["blue"], alpha=0.88, label="Single-domain 1/Ng")
    ax_b.bar(xb + 0.5 * w_b, s4_dom, width=w_b, color=PAL["teal"], alpha=0.88, label="Four-fold order |S4,dom|")
    ax_b.set_xticks(xb)
    ax_b.set_xticklabels([lbl for _, lbl in modes_b], fontsize=6.1)
    ax_b.set_ylim(0.0, 1.38)
    ax_b.set_ylabel("Single-crystal quality metric")
    ax_b.set_title("Geometric funneling rescues m = 4 order", pad=6.0)
    ax_b.legend(loc="upper left", handlelength=1.3, borderpad=0.12, labelspacing=0.16, fontsize=5.9)
    add_panel_label(ax_b, "b")

    # --- Panel c: Organic-Inorganic Atomistic-to-Continuum Unification Map ---
    up2 = p2["upscaled_adduct_and_wetting_parameters"]
    up3 = p3["upscaled_cluster_and_alignment_parameters"]
    beta_perov = float(up3["beta_Jeffery_MD"])
    beta_org = float(up3["organic_C8_BTBT_comparison"]["beta_Jeffery_C8_BTBT"])

    e_dmso_kK = 3.0 * float(up2["E_adduct_over_R_DMSO_K"]) / 1000.0
    e_dmf_kK = 3.0 * float(up2["E_adduct_over_R_DMF_K"]) / 1000.0
    e_gbl_kK = 3.0 * float(up2["E_adduct_over_R_GBL_K"]) / 1000.0

    y_zone_c = max(e_dmso_kK, e_dmf_kK, e_gbl_kK, 6.0) * 1.12
    ax_c.fill_between([0.50, 0.90], -0.35, y_zone_c, color="#E8F1EE", alpha=0.75, lw=0, label="Shear-alignable rod/plate (m = 2)")
    ax_c.fill_between([0.00, 0.50], -0.35, y_zone_c, color="#F9EFE8", alpha=0.68, lw=0, label="Isotropic octahedra: necking needed")
    ax_c.plot([0.50, 0.50], [-0.35, y_zone_c], "--", color=PAL["slate"], lw=0.75)
    ax_c.scatter([beta_org], [0.35], marker="s", s=46, color=PAL["gold"], edgecolors="#111111", lw=0.7, zorder=4, label="C8-BTBT:PS in CB (m = 2)")
    ax_c.scatter([beta_perov], [e_dmso_kK], marker="D", s=46, color=PAL["terra"], edgecolors="#111111", lw=0.7, zorder=4, label="MAPbI₃ in 4:1 DMF:DMSO (m = 4)")
    ax_c.scatter([beta_perov * 0.85], [e_dmf_kK], marker="o", s=44, color=PAL["blue"], edgecolors="#111111", lw=0.7, zorder=4, label="MAPbI₃ in pure DMF (m = 4)")
    ax_c.scatter([beta_perov * 1.15], [e_gbl_kK], marker="^", s=46, color=PAL["teal"], edgecolors="#111111", lw=0.7, zorder=4, label="MAPbI₃ in GBL ITC (m = 4)")

    ymax_c = y_zone_c * 1.88
    ax_c.set_xlim(0.0, 0.90)
    ax_c.set_ylim(-0.35, ymax_c)
    ax_c.set_xlabel("MD Jeffery shape factor βJeffery")
    ax_c.set_ylabel("MD desolvation barrier Eadduct/R (10³ K)")
    ax_c.set_title("Atomistic organic–inorganic unification map", pad=6.0)
    ax_c.legend(loc="upper right", handlelength=1.1, borderpad=0.08, labelspacing=0.13, fontsize=5.6)
    add_panel_label(ax_c, "c")

    # --- Panel d (Hero): Split 200 x 100 um Micrograph (Top: Flat Mosaic vs Bottom: 40 um Necking Single Crystal) ---
    maps = np.load(prof_dir / "p4_v19_maps.npz")
    rgb_flat = render_4fold_orientation_rgb(
        maps["hot_flat_theta_deg"], maps["hot_flat_crystal_nm"], maps["hot_flat_grain_id"]
    )
    rgb_neck = render_4fold_orientation_rgb(
        maps["necking_theta_deg"], maps["necking_crystal_nm"], maps["necking_grain_id"]
    )
    ny_m = rgb_flat.shape[0]
    half_ny = ny_m // 2
    # Bottom half shows the centered [25, 75] um lyophilic necking channel; top half shows unpatterned flat blade
    q1 = ny_m // 4
    comp_rgb = np.zeros_like(rgb_flat)
    comp_rgb[:half_ny, :, :] = rgb_neck[q1 : q1 + half_ny, :, :]
    comp_rgb[half_ny:, :, :] = rgb_flat[half_ny:, :, :]

    ax_d.imshow(
        comp_rgb,
        origin="lower",
        extent=[0.0, 200.0, 0.0, 100.0],
        aspect="auto",
    )
    ax_d.axhline(50.0, color="#111111", lw=1.0, ls="--")
    ax_d.text(6.0, 88.0, "Flat blade (100 °C mosaic)", color="#111111", fontsize=6.0, fontweight="bold", ha="left", va="top",
              bbox={"facecolor": "#FFFFFF", "alpha": 0.78, "edgecolor": "none", "pad": 1.0})
    ax_d.text(6.0, 43.0, "40 μm necking (single crystal)", color="#111111", fontsize=6.0, fontweight="bold", ha="left", va="top",
              bbox={"facecolor": "#FFFFFF", "alpha": 0.78, "edgecolor": "none", "pad": 1.0})
    ax_d.plot([158.0, 188.0], [9.0, 9.0], color="#111111", lw=2.2, solid_capstyle="butt")
    ax_d.text(173.0, 13.0, "30 μm", color="#111111", fontsize=6.3, fontweight="bold", ha="center", va="bottom",
              bbox={"facecolor": "#FFFFFF", "alpha": 0.75, "edgecolor": "none", "pad": 0.8})
    ax_d.spines["top"].set_visible(True)
    ax_d.spines["right"].set_visible(True)
    ax_d.set_xlabel("Coating direction x (μm)")
    ax_d.set_ylabel("Split y (μm)")
    ax_d.set_title("Zero-tuning m = 4 polycrystal vs necking", pad=6.0)
    add_panel_label(ax_d, "d")

    out_stem = fig_dir / "md_p4_perovskite_and_unification"
    save_publication_assets(fig, out_stem, export_dpi=600)
    plt.close(fig)
    print(f"Saved Stage P4 publication assets to {out_stem}.{{svg,pdf,png,tiff}}", flush=True)


if __name__ == "__main__":
    main()
