#!/usr/bin/env python3
"""
Stage 4 Publication Figure Generator (Python / Matplotlib exclusive track).

Renders the 4-panel parameter-free atomistic-to-continuum closure figure
`md_stage4_zero_tuning_closure.{svg,pdf,png,tiff}` from `stage4_summary.json`
and `profiles/*.npz`, enforcing render-time panel alignment (`tolerance_pt=1.5`).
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
        "legend.fontsize": 6.4,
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


def main() -> None:
    base_dir = Path(__file__).resolve().parent
    summary = json.loads((base_dir / "stage4_summary.json").read_text(encoding="utf-8"))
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

    # --- Panel a: Vertical Bilayer Depth Profiles (v17) ---
    v17_npz = np.load(prof_dir / "stage4_v17_profiles.npz")
    v17_res = summary["v17_vertical_bilayer_results"]

    oh_m = v17_res["v17_md_zero_tune_OH"]
    for key, label, col, ls in (
        ("v17_md_zero_tune_OH", f"MD PS-192k ≡Si–OH ({oh_m['crystal_C8_nm']:.1f}/{oh_m['PS_nm']:.1f} nm)", PAL["blue"], "-"),
        ("v17_phenom_prior", "Continuum prior (Stage 2)", PAL["slate"], "--"),
        ("v17_md_zero_tune_Me", "MD PS-192k ≡Si–OCH₃ control", PAL["terra"], "-."),
        ("v17_md_oligomer_PS5_OH", "MD PS-5 oligomer (inverted)", PAL["gold"], ":"),
    ):
        z_arr = v17_npz[f"{key}__f_z_nm"]
        phi_ps = v17_npz[f"{key}__f_phi_PS"]
        ax_a.plot(z_arr, phi_ps, ls=ls, color=col, lw=1.5, label=label)

    ax_a.set_xlabel("Height above substrate z (nm)")
    ax_a.set_ylabel("Local PS volume fraction φPS")
    ax_a.set_ylim(-0.04, 1.62)
    ax_a.set_title("Vertical bilayer self-stratification (v17)", pad=6.0)
    ax_a.legend(loc="upper right", handlelength=1.4, borderpad=0.12, labelspacing=0.16, fontsize=6.0)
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
    ax_b.bar(xb + 0.5 * w_b, c8_frac, width=w_b, color=PAL["teal"], alpha=0.88, label="Crystallized C8 fraction")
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

    # --- Panel d: Parameter-Free 2D POM Birefringence Map at U = 300 um/s ---
    maps_npz = np.load(prof_dir / "stage4_v19_maps_U300.npz")
    pom_map = maps_npz["md_oh_pom_diag"]
    ax_d.imshow(
        pom_map,
        origin="lower",
        extent=[0.0, 200.0, 0.0, 100.0],
        aspect="auto",
        cmap="inferno",
        vmin=0.0,
        vmax=max(float(np.percentile(pom_map, 99.5)), 0.5),
    )
    ax_d.plot([158.0, 188.0], [10.0, 10.0], color="#FFFFFF", lw=2.2, solid_capstyle="butt")
    ax_d.text(173.0, 14.5, "30 μm", color="#FFFFFF", fontsize=6.4, fontweight="bold", ha="center", va="bottom")
    ax_d.spines["top"].set_visible(True)
    ax_d.spines["right"].set_visible(True)
    ax_d.set_xlabel("Coating direction x (μm)")
    ax_d.set_ylabel("Transverse y (μm)")
    ax_d.set_title("Zero-tuning POM micrograph (U = 300 μm/s)", pad=6.0)
    add_panel_label(ax_d, "d")

    out_stem = fig_dir / "md_stage4_zero_tuning_closure"
    save_publication_assets(fig, out_stem, export_dpi=600)
    plt.close(fig)
    print(f"Saved Stage 4 publication assets to {out_stem}.{{svg,pdf,png,tiff}}", flush=True)


if __name__ == "__main__":
    main()
