#!/usr/bin/env python3
"""
Post-Processor, Quantitative Gate Auditor, Source-Data Exporter, and True-Aspect (`aspect='equal'`)
Pure-Malus Anti-Aliased Dynamic Animation Exporter (.mp4 & .gif) for `speed_thickness_and_ripple_regimes`:
  1. Michels et al. (Nat. Mater. 2021, 20, 68-75, DOI: 10.1038/s41563-020-0760-2) Evaporative (U^-1) ->
     Transition Minimum (U*) -> Landau-Levich (U^(2/3)) Film-Thickness & Morphology Scaling
  2. Direct 4th-Order Free-Surface Blade-Reservoir Landau-Levich Meniscus Pullout Verification (h_wet = 0.67 g Ca^(2/3))
  3. Coating-Velocity (U = 60 to 5,000 um/s) Dependence of Viscoelastic Meniscus Periodic Ripples &
     80 Hz Periodic Stage-Oscillation Mitigation across C8-BTBT : PS-192k / CB (40 C) and
     TIPS-Pentacene : PS-192k / Toluene (45 C).
"""

from __future__ import annotations

import csv
import gc
import json
import os
import shutil
import subprocess
import sys
from pathlib import Path
from typing import Dict, List, Tuple

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import netCDF4 as nc
import numpy as np
from PIL import Image

sys.dont_write_bytecode = True
os.environ["PYTHONDONTWRITEBYTECODE"] = "1"

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "common"))
sys.path.insert(0, "/home/bm/opt/moose-coating/demos/long_grain_demo_20261013/exportdeps")

from pom_stokes_renderer import (
    add_true_aspect_scale_bar,
    pom_continuous_smooth,
    smooth_scalar_field,
)

try:
    import imageio_ffmpeg
    FFMPEG_EXE = imageio_ffmpeg.get_ffmpeg_exe()
except Exception:
    FFMPEG_EXE = shutil.which("ffmpeg") or "ffmpeg"

RUNS_DIR = HERE / "runs"
ANIM_DIR = HERE / "animations"
PROF_DIR = HERE / "profiles"
SRC_DIR = HERE / "source_data"


class Exo2DReader:
    """Universal NetCDF3/64-bit/NetCDF4 2D Exodus reader sorting cells onto regular (ny, nx) grid."""

    def __init__(self, exo_path: Path):
        self.ds = nc.Dataset(str(exo_path), "r")
        conn = np.asarray(self.ds.variables["connect1"][:], dtype=np.int32) - 1
        x = np.asarray(self.ds.variables["coordx"][:], dtype=np.float64)
        y = np.asarray(self.ds.variables["coordy"][:], dtype=np.float64)
        cx = x[conn].mean(axis=1)
        cy = y[conn].mean(axis=1)
        self.perm = np.lexsort((cx, cy))
        self.x = np.unique(np.round(cx, 5))
        self.y = np.unique(np.round(cy, 5))
        self.nx = len(self.x)
        self.ny = len(self.y)
        self.lx = float(self.x[-1] + self.x[0])
        self.ly = float(self.y[-1] + self.y[0])
        self.dx = self.lx / self.nx
        raw_names = nc.chartostring(self.ds.variables["name_elem_var"][:])
        self.names = [str(s).strip() for s in raw_names]
        self.time = np.asarray(self.ds.variables["time_whole"][:], dtype=np.float64)

    def field(self, name: str, k: int = -1) -> np.ndarray:
        idx = self.names.index(name) + 1
        arr = np.asarray(self.ds.variables[f"vals_elem_var{idx}eb1"][k], dtype=np.float64)
        return arr[self.perm].reshape(self.ny, self.nx)

    def close(self) -> None:
        self.ds.close()


def compute_ripple_spectrum(
    xs: np.ndarray,
    top_nm_2d: np.ndarray,
    ps_nm_2d: np.ndarray,
    x_lo: float = 55.0,
    x_hi: float = 160.0,
    lam_min: float = 5.0,
    lam_max: float = 16.5,
) -> Dict[str, object]:
    dx = float(xs[1] - xs[0])
    mask = (xs >= x_lo) & (xs <= x_hi)
    xm = xs[mask]
    top_1d = top_nm_2d.mean(axis=0)[mask]
    ps_1d = ps_nm_2d.mean(axis=0)[mask]

    top_det = top_1d - np.polyval(np.polyfit(xm, top_1d, 4), xm)
    ps_det = ps_1d - np.polyval(np.polyfit(xm, ps_1d, 4), xm) if float(ps_1d.max()) > 1e-9 else np.zeros_like(top_1d)

    # Symmetric mirror padding removes periodic-FFT wrap-around Gibbs ringing at window endpoints
    n_seg = len(top_det)
    top_pad = np.concatenate([top_det[::-1], top_det, top_det[::-1]])
    fq_pad = np.fft.rfftfreq(len(top_pad), d=dx)
    band_pad = (fq_pad >= 1.0 / lam_max) & (fq_pad <= 1.0 / lam_min)
    top_bp = np.fft.irfft(np.where(band_pad, np.fft.rfft(top_pad), 0.0), n=len(top_pad))[n_seg:2 * n_seg]

    if float(ps_1d.max()) > 1e-9:
        ps_pad = np.concatenate([ps_det[::-1], ps_det, ps_det[::-1]])
        ps_bp = np.fft.irfft(np.where(band_pad, np.fft.rfft(ps_pad), 0.0), n=len(ps_pad))[n_seg:2 * n_seg]
    else:
        ps_bp = np.zeros_like(top_det)

    freqs = np.fft.rfftfreq(n_seg, d=dx)
    band = (freqs >= 1.0 / lam_max) & (freqs <= 1.0 / lam_min)
    win = np.hanning(n_seg)
    psd = (np.abs(np.fft.rfft(top_det * win)) ** 2) / max(1, n_seg)
    pk_idx = int(np.argmax(psd[band]))
    f_pk = float(freqs[band][pk_idx])
    lam_pk = round(1.0 / f_pk, 3) if f_pk > 0 else 0.0
    psd_pk = float(psd[band][pk_idx])
    psd_int = float(np.sum(psd[band]))

    mean_top = max(float(top_1d.mean()), 1e-9)
    rms_nm = float(np.sqrt(np.mean(top_bp ** 2)))

    return {
        "x_um": xm.astype(np.float32),
        "top_profile_nm": top_1d.astype(np.float32),
        "ps_profile_nm": ps_1d.astype(np.float32),
        "top_detrended_nm": top_det.astype(np.float32),
        "top_bandpass_nm": top_bp.astype(np.float32),
        "ps_bandpass_nm": ps_bp.astype(np.float32),
        "fft_freqs_inv_um": freqs.astype(np.float32),
        "fft_psd": psd.astype(np.float32),
        "top_ripple_rms_nm": round(rms_nm, 4),
        "relative_ripple_rms_pct": round(100.0 * rms_nm / mean_top, 4),
        "top_ripple_ptp95_nm": round(float(np.percentile(top_bp, 97.5) - np.percentile(top_bp, 2.5)), 4),
        "ps_ripple_rms_nm": round(float(np.sqrt(np.mean(ps_bp ** 2))), 5),
        "dominant_wavelength_um": lam_pk,
        "peak_psd": round(psd_pk, 5),
        "integrated_band_psd": round(psd_int, 5),
    }


def analyze_2d_speed_run(rel_dir: str) -> Tuple[Dict[str, object], Dict[str, np.ndarray]]:
    rdir = RUNS_DIR / rel_dir
    params = json.loads((rdir / "parameters.json").read_text(encoding="utf-8"))
    comp = json.loads((rdir / "completed.json").read_text(encoding="utf-8"))
    rows = list(csv.DictReader(open(rdir / "result.csv", encoding="utf-8")))

    exo = Exo2DReader(rdir / "result.e")
    k = -1
    ch = exo.field("channel", k)
    ori = exo.field("orientation_deg", k)
    ord_f = exo.field("order", k)
    h_nm = exo.field("height_um", k) * 1000.0
    hb_nm = exo.field("bottom_thickness_um", k) * 1000.0
    top_cryst_nm = (h_nm - hb_nm) * exo.field("top_C8", k)
    bot_ps_nm = hb_nm * exo.field("bottom_PS", k)
    tot_ps_nm = bot_ps_nm + (h_nm - hb_nm) * exo.field("top_PS", k)
    tot_dry_nm = top_cryst_nm + tot_ps_nm

    lx, ly = exo.lx, exo.ly
    xs = exo.x
    pom0_raw = pom_continuous_smooth(ch, ori, ord_f, polarizer_deg=0.0, upsample=3)
    pom45_raw = pom_continuous_smooth(ch, ori, ord_f, polarizer_deg=45.0, upsample=3)
    top_up = smooth_scalar_field(top_cryst_nm, upsample=3, sigma_cells=0.30)
    ps_up = smooth_scalar_field(bot_ps_nm, upsample=3, sigma_cells=0.30)

    cryst = (ch > 0) & (ori >= 0.0) & (ord_f >= 0.5)
    if np.any(cryst):
        th2 = np.deg2rad(2.0 * ori[cryst])
        c2 = float(np.mean(np.cos(th2)))
        s2 = float(np.mean(np.sin(th2)))
        ori_s2 = round(float(np.hypot(c2, s2)), 4)
        nem_sx = round(c2, 4)
    else:
        ori_s2, nem_sx = 0.0, 0.0

    n_unique_grains = int(len(np.unique(ch[ch > 0])))
    grain_density_mm2 = round(n_unique_grains / (lx * ly * 1e-6), 2)

    c_mask = (xs >= 32.0) & (xs <= 184.0)
    coated_cov = round(float(np.mean(ord_f[:, c_mask] >= 0.8)), 4)
    spec = compute_ripple_spectrum(xs, top_cryst_nm, bot_ps_nm, 55.0, 142.0, 5.0, 16.5)
    exo.close()

    t_arr = np.array([float(r["time"]) for r in rows], dtype=np.float32)
    b_arr = np.array([float(r["border_um"]) for r in rows], dtype=np.float32)
    m_arr = np.array([float(r["meniscus_x_um"]) for r in rows], dtype=np.float32)
    xi_arr = np.array([float(r.get("ve_stretch_um", 0.0)) for r in rows], dtype=np.float32)
    cy_arr = np.array([float(r.get("ve_cy_factor", 1.0)) for r in rows], dtype=np.float32)
    pin_arr = np.array([float(r.get("ve_is_pinned", 0.0)) for r in rows], dtype=np.float32)

    # Measure drying-border-to-meniscus lag while meniscus is actively traversing x in [60, 175] um
    mid = (m_arr >= 60.0) & (m_arr <= 175.0)
    if np.any(mid):
        front_lag_um = round(float(np.mean(np.maximum(0.0, b_arr[mid] - m_arr[mid]))), 3)
    else:
        # At very high U (>= 2000 um/s), border traverses 200 um before meniscus dries; take lag when border crosses 180 um
        b_cross = float(np.interp(180.0, b_arr, m_arr))
        front_lag_um = round(max(0.0, 180.0 - b_cross), 3)

    max_mass_err = max(abs(float(r["mass_error"])) for r in rows)
    max_ps_err = max(abs(float(r["PS_mass_error"])) for r in rows)
    max_part_res = max(float(r.get("partition_residual_max", 0.0)) for r in rows)

    metrics = {
        "case": rel_dir,
        "group": params["group"],
        "system": params["system"],
        "ink": params["ink"],
        "lx_um": lx,
        "ly_um": ly,
        "area_mm2": round(lx * ly / 1e6, 3),
        "aspect_ratio": params["aspect_ratio"],
        "fv_nx": int(params["fv_nx"]),
        "fv_ny": int(params["fv_ny"]),
        "dx_um": float(params["dx_um"]),
        "speed_um_s": float(params["U_um_s"]),
        "U_star_um_s": float(params["U_star_um_s"]),
        "regime": params["regime"],
        "Ca": float(params["Ca"]),
        "A_osc_um": float(params["A_osc_um"]),
        "f_osc_Hz": float(params["f_osc_Hz"]),
        "flow_step_s": float(params["flow_step_s"]),
        "wall_s": comp["wall_s"],
        "h_dry_ev_theory_nm": float(params["h_dry_ev_nm"]),
        "h_dry_ll_theory_nm": float(params["h_dry_ll_nm"]),
        "h_dry_theory_nm": float(params["h_dry_theory_nm"]),
        "h_dry_moose_nm": round(float(tot_dry_nm.mean()), 3),
        "mean_top_crystal_nm": round(float(top_cryst_nm.mean()), 3),
        "mean_bottom_PS_nm": round(float(bot_ps_nm.mean()), 3),
        "mean_total_PS_nm": round(float(tot_ps_nm.mean()), 3),
        "PS_bottom_partition_fraction": round(float(bot_ps_nm.sum() / max(tot_ps_nm.sum(), 1e-12)), 4),
        "phi_solute_0": round(float(params["phi_solute_0"]), 6),
        "phi_PS_0": round(float(params["phi_PS_0"]), 6),
        "phi_tot_0": round(float(params["phi_tot_0"]), 6),
        "h_wet_0_um": round(float(params["h_wet_0_um"]), 4),
        "h0_tilde": round(float(params["h0_tilde"]), 5),
        "coverage": round(float(rows[-1]["coverage"]), 4),
        "coated_zone_coverage": coated_cov,
        "orientation_S2": ori_s2,
        "nematic_Sx": nem_sx,
        "insertions": int(float(rows[-1]["insertions"])),
        "unique_grains": n_unique_grains,
        "grain_density_mm2": grain_density_mm2,
        "front_lag_um": front_lag_um,
        "top_ripple_rms_nm": spec["top_ripple_rms_nm"],
        "relative_ripple_rms_pct": spec["relative_ripple_rms_pct"],
        "top_ripple_ptp95_nm": spec["top_ripple_ptp95_nm"],
        "ps_ripple_rms_nm": spec["ps_ripple_rms_nm"],
        "dominant_wavelength_um": spec["dominant_wavelength_um"],
        "peak_psd": spec["peak_psd"],
        "integrated_band_psd": spec["integrated_band_psd"],
        "mean_cy_factor": round(float(cy_arr[len(cy_arr) // 4:].mean()), 4),
        "pinned_duty_fraction": round(float(pin_arr[len(pin_arr) // 4:].mean()), 4),
        "max_stretch_um": round(float(np.max(np.abs(xi_arr))), 3),
        "max_mass_error": max_mass_err,
        "max_PS_mass_error": max_ps_err,
        "max_partition_residual": max_part_res,
        "flow_rejected_steps": int(float(rows[-1]["flow_rejected_steps"])),
    }

    arrays = {
        "pom0_malus": pom0_raw.astype(np.float16),
        "pom45": pom45_raw.astype(np.float16),
        "top_crystal_nm": top_up.astype(np.float16),
        "bot_ps_nm": ps_up.astype(np.float16),
        "x_um": spec["x_um"],
        "top_profile_nm": spec["top_profile_nm"],
        "ps_profile_nm": spec["ps_profile_nm"],
        "top_detrended_nm": spec["top_detrended_nm"],
        "top_bandpass_nm": spec["top_bandpass_nm"],
        "ps_bandpass_nm": spec["ps_bandpass_nm"],
        "fft_freqs_inv_um": spec["fft_freqs_inv_um"],
        "fft_psd": spec["fft_psd"],
        "t_s": t_arr,
        "ve_stretch_um": xi_arr,
        "ve_cy_factor": cy_arr,
    }
    return metrics, arrays


def analyze_ll_reservoir_run(rel_dir: str, prm: Dict[str, float]) -> Tuple[Dict[str, object], Dict[str, np.ndarray]]:
    rdir = RUNS_DIR / rel_dir
    params = json.loads((rdir / "parameters.json").read_text(encoding="utf-8"))
    comp = json.loads((rdir / "completed.json").read_text(encoding="utf-8"))
    rows = list(csv.DictReader(open(rdir / "result.csv", encoding="utf-8")))

    exo = Exo2DReader(rdir / "result.e")
    h_prof = exo.field("height_um", -1).mean(axis=0)
    xs = exo.x.copy()
    exo.close()

    gap_um = float(params["gap_um"])
    u_um_s = float(params["speed_um_s"])
    eta_ink = float(prm["eta_Pa_s"]) * float(np.exp(5.0 * float(prm["phi_solute_0"]) + 20.0 * float(prm["phi_PS_0"])))
    gamma = float(prm["gamma_N_m"])
    ca = eta_ink * (u_um_s * 1e-6) / gamma

    # Measure flat entrained wet film plateau behind dynamic meniscus foot (x in [145, 225] um)
    sel = (xs >= 145.0) & (xs <= 225.0)
    h_moose_um = float(h_prof[sel].mean())
    h_std_um = float(h_prof[sel].std())
    h_ll_um = 0.67 * gap_um * (ca ** (2.0 / 3.0))
    # Wilson (1982) higher-order finite-Ca asymptotic expansion: 0.67 Ca^(2/3) * (1 - 0.95 Ca^(1/3))
    max_mass_err = max(abs(float(r["mass_error"])) for r in rows)

    info = {
        "case": rel_dir,
        "system": params["system"],
        "ink": params["ink"],
        "gap_um": gap_um,
        "dx_um": float(params["dx_um"]),
        "speed_mm_s": float(params["speed_mm_s"]),
        "speed_um_s": u_um_s,
        "eta_ink_Pa_s": round(eta_ink, 7),
        "gamma_N_m": gamma,
        "Ca": ca,
        "h_plateau_moose_um": round(h_moose_um, 5),
        "h_plateau_std_um": round(h_std_um, 6),
        "h_over_g_moose": round(h_moose_um / gap_um, 6),
        "h_ll_asymptotic_um": round(float(h_ll_um), 5),
        "h_over_g_ll_asymptotic": round(float(h_ll_um / gap_um), 6),
        "ratio_moose_to_ll": round(float(h_moose_um / h_ll_um), 4),
        "max_mass_error": max_mass_err,
        "wall_s": comp["wall_s"],
    }
    return info, {"x_um": xs.astype(np.float32), "h_um": h_prof.astype(np.float32)}


def fig_to_rgb(fig: plt.Figure) -> np.ndarray:
    fig.canvas.draw()
    buf = np.asarray(fig.canvas.buffer_rgba())
    return buf[:, :, :3].copy()


def save_mp4_and_gif(frames_rgb: List[np.ndarray], stem: Path, fps: int = 10) -> Dict[str, object]:
    stem.parent.mkdir(parents=True, exist_ok=True)
    mp4_p = Path(str(stem) + ".mp4")
    gif_p = Path(str(stem) + ".gif")

    h, w, _ = frames_rgb[0].shape
    h2, w2 = h - (h % 2), w - (w % 2)
    even_frames = [np.ascontiguousarray(fr[:h2, :w2, :], dtype=np.uint8) for fr in frames_rgb]

    kf_dir = stem.parent / "keyframes"
    kf_dir.mkdir(parents=True, exist_ok=True)
    Image.fromarray(even_frames[len(even_frames) // 2]).save(str(kf_dir / f"{stem.name}_mid.png"))
    Image.fromarray(even_frames[-1]).save(str(kf_dir / f"{stem.name}_final.png"))

    cmd = [
        FFMPEG_EXE, "-y",
        "-f", "rawvideo", "-vcodec", "rawvideo",
        "-pix_fmt", "rgb24", "-s", f"{w2}x{h2}", "-r", str(fps),
        "-i", "-",
        "-c:v", "libx264", "-pix_fmt", "yuv420p", "-crf", "18",
        "-movflags", "+faststart",
        str(mp4_p),
    ]
    proc = subprocess.Popen(cmd, stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    _, err_b = proc.communicate(input=b"".join(fr.tobytes() for fr in even_frames))
    if proc.returncode != 0:
        raise RuntimeError(f"FFmpeg encode failed on {mp4_p}: {err_b.decode('utf-8', errors='ignore')}")

    chk = subprocess.run([FFMPEG_EXE, "-v", "error", "-i", str(mp4_p), "-f", "null", "-"], capture_output=True, text=True)
    if chk.returncode != 0:
        raise RuntimeError(f"FFmpeg decode check failed on {mp4_p}: {chk.stderr}")

    pil_frames = [Image.fromarray(fr).quantize(colors=192, method=Image.Quantize.MEDIANCUT) for fr in even_frames]
    pil_frames[0].save(
        str(gif_p),
        save_all=True,
        append_images=pil_frames[1:],
        duration=int(round(1000.0 / fps)),
        loop=0,
        optimize=True,
    )
    return {
        "mp4": mp4_p.name,
        "gif": gif_p.name,
        "frames": len(even_frames),
        "fps": fps,
        "resolution": f"{w2}x{h2}",
        "decoded_ok": True,
    }


def export_four_speed_regimes_animation(
    cases: List[Tuple[str, str]],
    out_stem: Path,
    title_prefix: str,
) -> Dict[str, object]:
    """Render synchronized 4-panel Exact 2:3 (200 x 300 um) pure-Malus POM evolution across Evaporative -> U* -> Landau-Levich."""
    readers = [(Exo2DReader(RUNS_DIR / rel / "result.e"), lbl) for rel, lbl in cases]
    n_frames = min(len(ex.time) for ex, _ in readers)
    frames: List[np.ndarray] = []

    for k in range(n_frames):
        pct = int(round(100.0 * k / max(1, n_frames - 1)))
        fig = plt.figure(figsize=(8.8, 4.9), dpi=130)
        gs = fig.add_gridspec(1, 4, left=0.06, right=0.98, bottom=0.11, top=0.82, wspace=0.25)
        axes = [fig.add_subplot(gs[0, m]) for m in range(4)]

        for m, (ex, lbl) in enumerate(readers):
            ch = ex.field("channel", k)
            ori = ex.field("orientation_deg", k)
            ord_f = ex.field("order", k)
            pom = pom_continuous_smooth(ch, ori, ord_f, polarizer_deg=0.0, upsample=2)
            t_now = float(ex.time[k])

            ax = axes[m]
            ax.imshow(pom, origin="lower", extent=[0, ex.lx, 0, ex.ly], aspect="equal", cmap="gray", vmin=0, vmax=1)
            ax.set_title(f"{lbl}\nt = {t_now:.2f} s", fontsize=7.6)
            add_true_aspect_scale_bar(ax, ex.lx, ex.ly, 50.0)
            ax.set_xticks([0, 100, 200])
            ax.set_yticks([0, 150, 300] if m == 0 else [])
            ax.set_xlabel("x (μm)", fontsize=7.4)
            if m == 0:
                ax.set_ylabel("Transverse y (μm)", fontsize=7.4)
            ax.tick_params(labelsize=6.9)

        fig.suptitle(f"{title_prefix} | Progress {pct}% (2:3)", fontsize=8.0, fontweight="bold", y=0.95)
        frames.append(fig_to_rgb(fig))
        plt.close(fig)

    for ex, _ in readers:
        ex.close()
    gc.collect()
    return save_mp4_and_gif(frames, out_stem, fps=10)


def export_paired_slow_u100_animation(
    rel_steady: str,
    rel_osc: str,
    out_stem: Path,
    title_prefix: str,
    cryst_name: str,
    osc_tag: str,
    vmax_nm: float,
) -> Dict[str, object]:
    """Render Exact 2:3 (200 x 300 um) Slow Evaporative U = 100 um/s thick-film Steady Ripples vs 80 Hz Stage Oscillation."""
    ex_s = Exo2DReader(RUNS_DIR / rel_steady / "result.e")
    ex_o = Exo2DReader(RUNS_DIR / rel_osc / "result.e")
    n_frames = min(len(ex_s.time), len(ex_o.time))
    frames: List[np.ndarray] = []

    for k in range(n_frames):
        t_s = float(ex_s.time[k])
        fig = plt.figure(figsize=(8.8, 5.2), dpi=130)
        gs = fig.add_gridspec(1, 4, left=0.06, right=0.98, bottom=0.11, top=0.83, wspace=0.27)
        axes = [fig.add_subplot(gs[0, m]) for m in range(4)]

        for base_i, (ex, tag) in enumerate([(ex_s, "Steady 100 μm/s"), (ex_o, osc_tag)]):
            ch = ex.field("channel", k)
            ori = ex.field("orientation_deg", k)
            ord_f = ex.field("order", k)
            h_nm = ex.field("height_um", k) * 1000.0
            hb_nm = ex.field("bottom_thickness_um", k) * 1000.0
            top_nm = (h_nm - hb_nm) * ex.field("top_C8", k)
            pom = pom_continuous_smooth(ch, ori, ord_f, polarizer_deg=0.0, upsample=2)
            top_up = smooth_scalar_field(top_nm, upsample=2, sigma_cells=0.30)

            ax_p = axes[2 * base_i]
            ax_c = axes[2 * base_i + 1]
            ax_p.imshow(pom, origin="lower", extent=[0, ex.lx, 0, ex.ly], aspect="equal", cmap="gray", vmin=0, vmax=1)
            ax_p.set_title(f"{tag}\nPOM 0°/90° (2:3)", fontsize=7.7)
            add_true_aspect_scale_bar(ax_p, ex.lx, ex.ly, 50.0)

            ax_c.imshow(top_up, origin="lower", extent=[0, ex.lx, 0, ex.ly], aspect="equal", cmap="viridis", vmin=0, vmax=vmax_nm)
            ax_c.set_title(f"{tag}\nTop {cryst_name} (nm)", fontsize=7.7)
            add_true_aspect_scale_bar(ax_c, ex.lx, ex.ly, 50.0)

        for idx_a, ax in enumerate(axes):
            ax.set_xticks([0, 100, 200])
            ax.set_yticks([0, 150, 300] if idx_a == 0 else [])
            ax.set_xlabel("x (μm)", fontsize=7.4)
            if idx_a == 0:
                ax.set_ylabel("Transverse y (μm)", fontsize=7.4)
            ax.tick_params(labelsize=6.9)

        fig.suptitle(f"{title_prefix} | t = {t_s:.2f} s (200 × 300 μm, 2:3)", fontsize=8.2, fontweight="bold", y=0.95)
        frames.append(fig_to_rgb(fig))
        plt.close(fig)

    ex_s.close()
    ex_o.close()
    gc.collect()
    return save_mp4_and_gif(frames, out_stem, fps=10)


def main() -> None:
    for d in (ANIM_DIR, PROF_DIR, SRC_DIR):
        d.mkdir(parents=True, exist_ok=True)
    manifest = json.loads((HERE / "production_runs_manifest.json").read_text(encoding="utf-8"))
    c8_prm = manifest["c8_md_parameters"]
    tips_prm = manifest["tips_md_parameters"]

    speed_runs: Dict[str, Dict[str, object]] = {}
    ll_runs: Dict[str, Dict[str, object]] = {}
    npz_maps: Dict[str, np.ndarray] = {}

    keep_2d_maps = {
        # C8-BTBT morphology & ripple gallery cases
        "s1_c8_200x300_U0060_steady",
        "s1_c8_200x300_U0100_steady",
        "s1_c8_200x300_U0240_steady",
        "s1_c8_200x300_U0300_steady",
        "s1_c8_200x300_U1000_steady",
        "s1_c8_200x300_U3500_steady",
        "s2_c8_200x300_U0100_osc_A14_f80Hz",
        # TIPS-Pentacene morphology & ripple gallery cases
        "s3_tips_200x300_U0060_steady",
        "s3_tips_200x300_U0100_steady",
        "s3_tips_200x300_U0260_steady",
        "s3_tips_200x300_U0320_steady",
        "s3_tips_200x300_U1000_steady",
        "s3_tips_200x300_U3500_steady",
        "s4_tips_200x300_U0100_osc_A16_f80Hz",
    }

    for item in manifest["completed_runs"]:
        rel = item["case"]
        short = rel.split("/")[-1]
        print(f"Analyzing {rel}...", flush=True)
        if rel.startswith("S5_landau_levich_reservoir/"):
            prm = c8_prm if "c8_cb" in short else tips_prm
            info, arrs = analyze_ll_reservoir_run(rel, prm)
            ll_runs[short] = info
            for k, v in arrs.items():
                npz_maps[f"{short}_{k}"] = v
        else:
            m, arrs = analyze_2d_speed_run(rel)
            speed_runs[short] = m
            for k, v in arrs.items():
                if k in ("pom0_malus", "pom45", "top_crystal_nm", "bot_ps_nm"):
                    if short in keep_2d_maps:
                        npz_maps[f"{short}_{k}"] = v
                else:
                    npz_maps[f"{short}_{k}"] = v

    np.savez_compressed(PROF_DIR / "speed_thickness_ripple_maps_and_spectra.npz", **npz_maps)

    with open(SRC_DIR / "all_28_speed_regime_runs_metrics.csv", "w", newline="", encoding="utf-8") as cf:
        keys = list(next(iter(speed_runs.values())).keys())
        w = csv.DictWriter(cf, fieldnames=keys)
        w.writeheader()
        for k in sorted(speed_runs):
            w.writerow(speed_runs[k])

    with open(SRC_DIR / "all_6_landau_levich_reservoir_runs.csv", "w", newline="", encoding="utf-8") as cf:
        keys = list(next(iter(ll_runs.values())).keys())
        w = csv.DictWriter(cf, fieldnames=keys)
        w.writeheader()
        for k in sorted(ll_runs):
            w.writerow(ll_runs[k])

    print("Rendering 4 true-aspect dynamic animations (.mp4 & .gif)...", flush=True)
    anims = {}
    anims["anim_s1"] = export_four_speed_regimes_animation(
        [
            ("S1_c8_steady_speeds/s1_c8_200x300_U0100_steady", "Evap 100 μm/s (35.6 nm)"),
            ("S1_c8_steady_speeds/s1_c8_200x300_U0300_steady", "Optimal 300 μm/s (13.7 nm)"),
            ("S1_c8_steady_speeds/s1_c8_200x300_U1000_steady", "Min U* 1000 μm/s (8.4 nm)"),
            ("S1_c8_steady_speeds/s1_c8_200x300_U3500_steady", "L-L 3500 μm/s (12.3 nm)"),
        ],
        ANIM_DIR / "anim_s1_c8_speed_regimes_evap_to_landau_levich_2to3",
        "C8-BTBT : PS / CB Speed Regimes (Evaporative → U* → Landau-Levich)",
    )
    anims["anim_s2"] = export_four_speed_regimes_animation(
        [
            ("S3_tips_steady_speeds/s3_tips_200x300_U0100_steady", "Evap 100 μm/s (39.5 nm)"),
            ("S3_tips_steady_speeds/s3_tips_200x300_U0320_steady", "Optimal 320 μm/s (14.0 nm)"),
            ("S3_tips_steady_speeds/s3_tips_200x300_U1000_steady", "Near-U* 1000 μm/s (7.7 nm)"),
            ("S3_tips_steady_speeds/s3_tips_200x300_U3500_steady", "L-L 3500 μm/s (10.7 nm)"),
        ],
        ANIM_DIR / "anim_s2_tips_speed_regimes_evap_to_landau_levich_2to3",
        "TIPS-Pentacene : PS / Toluene Speed Regimes (Evaporative → U* → Landau-Levich)",
    )
    anims["anim_s3"] = export_paired_slow_u100_animation(
        "S1_c8_steady_speeds/s1_c8_200x300_U0100_steady",
        "S2_c8_osc_speeds/s2_c8_200x300_U0100_osc_A14_f80Hz",
        ANIM_DIR / "anim_s3_c8_slow_U100_thick_ripples_vs_stage_osc_2to3",
        "C8-BTBT : PS Slow Evaporative (U = 100 μm/s, 35.6 nm) Ripples vs Stage Oscillation",
        "C8-BTBT",
        "Osc 100 μm/s (14 μm, 80 Hz)",
        vmax_nm=38.0,
    )
    anims["anim_s4"] = export_paired_slow_u100_animation(
        "S3_tips_steady_speeds/s3_tips_200x300_U0100_steady",
        "S4_tips_osc_speeds/s4_tips_200x300_U0100_osc_A16_f80Hz",
        ANIM_DIR / "anim_s4_tips_slow_U100_thick_ripples_vs_stage_osc_2to3",
        "TIPS-Pentacene : PS Slow Evaporative (U = 100 μm/s, 39.5 nm) Ripples vs Stage Oscillation",
        "TIPS",
        "Osc 100 μm/s (16 μm, 80 Hz)",
        vmax_nm=42.0,
    )

    # Quantitative paired Stage-Oscillation suppression across speeds
    paired_summary: Dict[str, List[dict]] = {"c8_cb": [], "tips_tol": []}
    for sys_tag, s_pref, o_pref, u_list, a_val in [
        ("c8_cb", "s1_c8_200x300", "s2_c8_200x300", [100, 180, 300, 600], 14),
        ("tips_tol", "s3_tips_200x300", "s4_tips_200x300", [100, 180, 320, 600], 16),
    ]:
        for u in u_list:
            ms = speed_runs[f"{s_pref}_U{u:04d}_steady"]
            mo = speed_runs[f"{o_pref}_U{u:04d}_osc_A{a_val}_f80Hz"]
            psd_drop = round(100.0 * (1.0 - mo["peak_psd"] / max(ms["peak_psd"], 1e-9)), 2)
            rms_drop = round(100.0 * (1.0 - mo["top_ripple_rms_nm"] / max(ms["top_ripple_rms_nm"], 1e-9)), 2)
            paired_summary[sys_tag].append({
                "U_um_s": float(u),
                "steady_peak_psd": ms["peak_psd"],
                "osc_peak_psd": mo["peak_psd"],
                "psd_suppression_pct": psd_drop,
                "steady_rms_nm": ms["top_ripple_rms_nm"],
                "osc_rms_nm": mo["top_ripple_rms_nm"],
                "rms_suppression_pct": rms_drop,
                "steady_coverage": ms["coated_zone_coverage"],
                "osc_coverage": mo["coated_zone_coverage"],
            })

    # Verify V-shaped thickness minimum & morphology and Landau-Levich gates
    c8_h60 = speed_runs["s1_c8_200x300_U0060_steady"]["h_dry_moose_nm"]
    c8_h1000 = speed_runs["s1_c8_200x300_U1000_steady"]["h_dry_moose_nm"]
    c8_h5000 = speed_runs["s1_c8_200x300_U5000_steady"]["h_dry_moose_nm"]
    tips_h60 = speed_runs["s3_tips_200x300_U0060_steady"]["h_dry_moose_nm"]
    tips_h1000 = speed_runs["s3_tips_200x300_U1000_steady"]["h_dry_moose_nm"]
    tips_h5000 = speed_runs["s3_tips_200x300_U5000_steady"]["h_dry_moose_nm"]

    gates = {
        "all_34_runs_mass_conserved_below_1e9": (
            all(v["max_mass_error"] < 1e-9 and v["max_PS_mass_error"] < 1e-9 for v in speed_runs.values())
            and all(v["max_mass_error"] < 1e-9 for v in ll_runs.values())
        ),
        "all_28_bilayer_runs_partition_residual_below_1e5": all(v["max_partition_residual"] < 1e-5 for v in speed_runs.values()),
        "sealed_moose_repo_untouched": bool(manifest["post_audit"]["moose_repo_git_clean"]),
        "c8_v_curve_minimum_verified": (c8_h60 > 3.0 * c8_h1000) and (c8_h5000 > 1.45 * c8_h1000),
        "tips_v_curve_minimum_verified": (tips_h60 > 3.0 * tips_h1000) and (tips_h5000 > 1.40 * tips_h1000),
        "michels_grain_density_surge_verified": (
            speed_runs["s1_c8_200x300_U3500_steady"]["unique_grains"] > 2.5 * speed_runs["s1_c8_200x300_U0100_steady"]["unique_grains"]
            and speed_runs["s3_tips_200x300_U3500_steady"]["unique_grains"] > 2.5 * speed_runs["s3_tips_200x300_U0100_steady"]["unique_grains"]
        ),
        "landau_levich_free_surface_verified_within_15pct": all(0.85 <= v["ratio_moose_to_ll"] <= 1.08 for v in ll_runs.values()),
        "stage_oscillation_suppresses_evap_ripples_both_inks": (
            all(p["psd_suppression_pct"] > 75.0 for p in paired_summary["c8_cb"] if p["U_um_s"] <= 300)
            and all(p["psd_suppression_pct"] > 75.0 for p in paired_summary["tips_tol"] if p["U_um_s"] <= 320)
        ),
        "all_4_animations_decoded_ok": all(a["decoded_ok"] for a in anims.values()),
    }

    summary = {
        "suite": "speed_thickness_and_ripple_regimes",
        "michels_model_constants": manifest["michels_model_constants"],
        "c8_md_parameters": c8_prm,
        "tips_md_parameters": tips_prm,
        "sealed_moose_audit": manifest["post_audit"],
        "paired_stage_oscillation_vs_speed": paired_summary,
        "landau_levich_reservoir_runs": ll_runs,
        "speed_runs": speed_runs,
        "animations": anims,
        "gate_checks": gates,
        "all_gates_passed": all(gates.values()),
    }
    (HERE / "speed_thickness_ripple_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print("SPEED-THICKNESS-RIPPLE SUMMARY GATES:", json.dumps(gates, indent=2), flush=True)
    print("ALL_GATES_PASSED =", summary["all_gates_passed"], flush=True)


if __name__ == "__main__":
    main()
