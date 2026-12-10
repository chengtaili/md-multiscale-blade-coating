#!/usr/bin/env python3
"""
Stage 4 Publication Figure Generator (Python / Matplotlib exclusive track).

Renders the 4-panel parameter-free atomistic-to-continuum closure figure
`md_stage4_zero_tuning_closure.{svg,pdf,png,tiff}` from `stage4_summary.json`
and `profiles/*.npz`, explicitly resolving vertical PS-bottom (0-3.7 nm) /
(001) C8-BTBT-top (3.7-14.0 nm) phase separation and crossed-polarizer POM
(0°/90° extinction vs 45°/135° bright ribbons) with 1.5-pt panel alignment.
"""

from __future__ import annotations

import json
from pathlib import Path

import matplotlib as mpl
import matplotlib.patches as mpatches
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
        "axes.titlesize": 7.8,
        "xtick.labelsize": 7.0,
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
    "blue": "#2B5C8F",
    "teal": "#2F7B68",
    "terra": "#C85A32",
    "gold": "#B5892E",
    "slate": "#555A64",
    "light_ps": "#DCE7F3",
    "light_c8": "#DCEEE8",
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


def save_publication_assets(fig: plt.Figure, out_stem: Path) -> None:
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
    fig.savefig(str(out_stem) + ".png", dpi=600, bbox_inches="tight")
    fig.savefig(str(out_stem) + ".tiff", dpi=600, bbox_inches="tight")


def build_bilayer_solid_curve(v17_npz: np.lib.npyio.NpzFile, key: str, rec: dict):
    z_liq = np.asarray(v17_npz[f"{key}__f_z_nm"], dtype=float)
    phi_c8 = np.asarray(v17_npz[f"{key}__f_phi_C8"], dtype=float)
    phi_ps = np.asarray(v17_npz[f"{key}__f_phi_PS"], dtype=float)
    sol = np.maximum(phi_c8 + phi_ps, 1e-12)
    c8_sol = phi_c8 / sol
    ps_sol = phi_ps / sol
    c_nm = float(rec["crystal_C8_nm"])
    sub_dry_nm = float(rec["liquid_C8_nm"]) + float(rec["PS_nm"])
    z_sub = z_liq * (sub_dry_nm / max(float(z_liq[-1]), 1e-9)) if len(z_liq) > 0 else z_liq
    if c_nm > 0.05:
        z0 = float(z_sub[-1])
        z_full = np.concatenate([z_sub, [z0 + 0.01, z0 + c_nm]])
        c8_full = np.concatenate([c8_sol, [1.0, 1.0]])
        ps_full = np.concatenate([ps_sol, [0.0, 0.0]])
    else:
        z_full, c8_full, ps_full = z_sub, c8_sol, ps_sol
    return z_full, c8_full, ps_full


def main() -> None:
    base_dir = Path(__file__).resolve().parent
    summary = json.loads((base_dir / "stage4_summary.json").read_text(encoding="utf-8"))
    prof_dir = base_dir / "profiles"
    fig_dir = base_dir / "figures"

    fig = plt.figure(figsize=(7.087, 5.25))
    gs = fig.add_gridspec(
        2, 2, left=0.095, right=0.980, bottom=0.095, top=0.945, wspace=0.33, hspace=0.40
    )
    ax_a = fig.add_subplot(gs[0, 0])
    ax_b = fig.add_subplot(gs[0, 1])
    ax_c = fig.add_subplot(gs[1, 0])
    ax_d = fig.add_subplot(gs[1, 1])

    # --- Panel a: Explicit Vertical PS-Bottom / C8-BTBT-Top Bilayer Depth Profile (v17) ---
    v17_npz = np.load(prof_dir / "stage4_v17_profiles.npz")
    v17_res = summary["v17_vertical_bilayer_results"]
    oh_m = v17_res["v17_md_zero_tune_OH"]
    l_oh = float(oh_m["liquid_C8_nm"]) + float(oh_m["PS_nm"])
    c_oh = float(oh_m["crystal_C8_nm"])

    z_oh, c8_oh, ps_oh = build_bilayer_solid_curve(v17_npz, "v17_md_zero_tune_OH", oh_m)
    z_pr, c8_pr, _ = build_bilayer_solid_curve(v17_npz, "v17_phenom_prior", v17_res["v17_phenom_prior"])
    z_ps5, c8_ps5, _ = build_bilayer_solid_curve(v17_npz, "v17_md_oligomer_PS5_OH", v17_res["v17_md_oligomer_PS5_OH"])

    ax_a.axhspan(0.0, l_oh, color=PAL["light_ps"], alpha=0.55)
    ax_a.axhspan(l_oh, l_oh + c_oh, color=PAL["light_c8"], alpha=0.48)
    ax_a.axhline(l_oh, color=PAL["slate"], ls=":", lw=0.9)

    ax_a.plot(ps_oh, z_oh, "-", color=PAL["blue"], lw=1.8, label=f"MD bottom PS (0–{l_oh:.1f} nm)")
    ax_a.plot(c8_oh, z_oh, "-", color=PAL["teal"], lw=1.9, label=f"MD top C8-BTBT ({l_oh:.1f}–{l_oh+c_oh:.1f} nm)")
    ax_a.plot(c8_pr, z_pr, "--", color=PAL["slate"], lw=1.2, label="Continuum prior C8")
    ax_a.plot(c8_ps5, z_ps5, ":", color=PAL["gold"], lw=1.4, label="PS-5 oligomer C8 (inverted)")

    ax_a.text(0.47, 0.50 * l_oh, f"Bottom PS ({oh_m['bottom_PS_purity']*100:.1f}%)", fontsize=6.0, fontweight="bold", color=PAL["blue"], ha="center", va="center")
    ax_a.text(0.47, l_oh + 0.48 * c_oh, f"Top (001) C8-BTBT ({c_oh:.1f} nm)", fontsize=6.1, fontweight="bold", color=PAL["teal"], ha="center", va="center")

    ax_a.set_xlim(-0.03, 1.04)
    ax_a.set_ylim(0.0, 21.5)
    ax_a.set_xlabel("Dry solid volume fraction")
    ax_a.set_ylabel("Height above SiO₂ substrate z (nm)")
    ax_a.set_title("PS-bottom / C8-BTBT-top stratification (v17)", pad=6.0)
    ax_a.legend(loc="upper right", handlelength=1.25, borderpad=0.10, labelspacing=0.15, fontsize=5.8)
    add_panel_label(ax_a, "a")

    # --- Panel b: Molecular-Weight & Substrate Chemistry Ablation ---
    models_b = [
        ("v17_md_zero_tune_OH", "PS-192k\n(≡Si–OH)"),
        ("v17_phenom_prior", "Continuum\nprior"),
        ("v17_md_zero_tune_Me", "PS-192k\n(≡Si–OCH₃)"),
        ("v17_md_oligomer_PS5_OH", "PS-5 olig.\n(≡Si–OH)"),
    ]
    xb = np.arange(len(models_b))
    ps_pur = [v17_res[k]["bottom_PS_purity"] for k, _ in models_b]
    c8_frac = [v17_res[k]["crystallized_C8_frac"] for k, _ in models_b]
    w_b = 0.34
    ax_b.bar(xb - 0.5 * w_b, ps_pur, width=w_b, color=PAL["blue"], alpha=0.88, label="Bottom PS purity")
    ax_b.bar(xb + 0.5 * w_b, c8_frac, width=w_b, color=PAL["teal"], alpha=0.88, label="Top crystallized C8 fraction")
    ax_b.set_xticks(xb)
    ax_b.set_xticklabels([lbl for _, lbl in models_b], fontsize=6.4)
    ax_b.set_ylim(0.0, 1.24)
    ax_b.set_ylabel("Dimensionless metric")
    ax_b.set_title("Substrate chemistry & viscosity ablation", pad=6.0)
    ax_b.legend(loc="upper right", handlelength=1.4, borderpad=0.15, labelspacing=0.20)
    add_panel_label(ax_b, "b")

    # --- Panel c (Hero): Wide-Domain 2D Blade-Speed Window Closure (v19) ---
    v19_res = summary["v19_2d_ribbon_results"]
    speeds = [100, 200, 250, 300, 500]
    s2_md = [v19_res[f"v19_md_OH_U{u}"]["order_S2x"] for u in speeds]
    s2_pr = [v19_res[f"v19_prior_U{u}"]["order_S2x"] for u in speeds]
    cov_md = [v19_res[f"v19_md_OH_U{u}"]["crystal_coverage"] for u in speeds]

    ax_c.axvspan(200.0, 320.0, color="#E8F1EE", alpha=0.8, label="Exp. single-crystal window")
    ax_c.plot(speeds, s2_md, "o-", color=PAL["teal"], lw=1.6, ms=4.8, label="MD zero-tune S₂x (≡Si–OH)")
    ax_c.plot(speeds, s2_pr, "s--", color=PAL["slate"], lw=1.2, ms=4.0, label="Continuum prior S₂x")
    ax_c.plot(speeds, cov_md, "^:", color=PAL["blue"], lw=1.2, ms=4.2, label="MD crystal coverage")
    ax_c.set_xlim(75.0, 525.0)
    ax_c.set_ylim(-0.04, 1.34)
    ax_c.set_xlabel("Blade coating speed U (μm/s)")
    ax_c.set_ylabel("Order parameter S₂x / coverage")
    ax_c.set_title("Zero-tuning 2D coating window closure", pad=6.0)
    ax_c.legend(loc="upper right", handlelength=1.3, borderpad=0.12, labelspacing=0.16, fontsize=6.0)
    add_panel_label(ax_c, "c")

    # --- Panel d: Split Crossed-Polarizer POM 0°/90° Extinction vs POM 45°/135° Brightness ---
    maps_npz = np.load(prof_dir / "stage4_v19_maps_U300.npz")
    pom45 = np.asarray(maps_npz["md_oh_pom_diag"], dtype=float)
    theta_rad = np.deg2rad(np.asarray(maps_npz["md_oh_theta_deg"], dtype=float))
    cryst_nm = np.asarray(maps_npz["md_oh_crystal_nm"], dtype=float)
    ret_factor = np.where(np.cos(2.0 * theta_rad) ** 2 > 0.05, pom45 / np.maximum(np.cos(2.0 * theta_rad) ** 2, 0.05), np.clip(cryst_nm / 12.0, 0.0, 1.0))
    pom0 = np.clip((np.sin(2.0 * theta_rad) ** 2) * ret_factor, 0.0, 1.0)

    ny, nx = pom45.shape
    mid_y = ny // 2
    split_pom = np.vstack([pom45[:mid_y, :], pom0[mid_y:, :]])

    ax_d.imshow(
        split_pom,
        origin="lower",
        extent=[0.0, 200.0, 0.0, 100.0],
        aspect="auto",
        cmap="inferno",
        vmin=0.0,
        vmax=max(float(np.percentile(pom45, 99.5)), 0.55),
    )
    ax_d.axhline(50.0, color="#FFFFFF", ls="--", lw=1.0)

    top_badge = mpatches.Rectangle((8.0, 76.0), 86.0, 17.0, facecolor="#101216", edgecolor="none", alpha=0.82, zorder=4)
    bot_badge = mpatches.Rectangle((8.0, 7.0), 86.0, 17.0, facecolor="#101216", edgecolor="none", alpha=0.82, zorder=4)
    scale_plate = mpatches.Rectangle((146.0, 4.0), 49.0, 21.0, facecolor="#101216", edgecolor="none", alpha=0.82, zorder=4)
    ax_d.add_patch(top_badge)
    ax_d.add_patch(bot_badge)
    ax_d.add_patch(scale_plate)

    ax_d.text(51.0, 84.5, "POM 0°/90° (dark)", color="#FFFFFF", fontsize=6.1, fontweight="bold", ha="center", va="center", zorder=5)
    ax_d.text(51.0, 15.5, "POM 45°/135° (bright)", color="#FFFFFF", fontsize=6.1, fontweight="bold", ha="center", va="center", zorder=5)
    ax_d.plot([155.5, 185.5], [9.0, 9.0], color="#FFFFFF", lw=2.2, solid_capstyle="butt", zorder=5)
    ax_d.text(170.5, 13.2, "30 μm", color="#FFFFFF", fontsize=6.3, fontweight="bold", ha="center", va="bottom", zorder=5)

    ax_d.spines["top"].set_visible(True)
    ax_d.spines["right"].set_visible(True)
    ax_d.set_xlabel("Coating direction x (μm)")
    ax_d.set_ylabel("Transverse y (μm)")
    ax_d.set_title("Crossed-polarizer POM (U = 300 μm/s)", pad=6.0)
    add_panel_label(ax_d, "d")

    out_stem = fig_dir / "md_stage4_zero_tuning_closure"
    save_publication_assets(fig, out_stem)
    plt.close(fig)
    print(f"Saved Stage 4 publication assets to {out_stem}.{{svg,pdf,png,tiff}}", flush=True)


if __name__ == "__main__":
    main()
