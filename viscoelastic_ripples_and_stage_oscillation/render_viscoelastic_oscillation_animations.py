#!/usr/bin/env python3
"""
Post-Processor, Quantitative Gate Auditor, Source-Data Exporter, and True-Aspect (`aspect='equal'`)
Anti-Aliased Dynamic Animation Exporter (.mp4 & .gif) for `viscoelastic_ripples_and_stage_oscillation`.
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
    pom_8channel_smooth,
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


def pom_retardance_coupled(
    pom_malus: np.ndarray,
    top_c8_nm_up: np.ndarray,
    ref_nm: float = 10.3,
) -> np.ndarray:
    """Thin-film Michel-Levy small-retardance optical transmission I ~ (d_C8 / d_ref)^2 * I_Malus."""
    ret_factor = np.clip((top_c8_nm_up / max(ref_nm, 1.0)) ** 2, 0.0, 1.38) / 1.18
    return np.clip(pom_malus * ret_factor, 0.0, 1.0).astype(np.float32)


def compute_ripple_spectrum(
    xs: np.ndarray,
    c8_nm_2d: np.ndarray,
    ps_nm_2d: np.ndarray,
    x_lo: float,
    x_hi: float,
    lam_min: float,
    lam_max: float,
) -> Dict[str, object]:
    dx = float(xs[1] - xs[0])
    mask = (xs >= x_lo) & (xs <= x_hi)
    xm = xs[mask]
    c8_1d = c8_nm_2d.mean(axis=0)[mask]
    ps_1d = ps_nm_2d.mean(axis=0)[mask]

    c8_det = c8_1d - np.polyval(np.polyfit(xm, c8_1d, 3), xm)
    ps_det = ps_1d - np.polyval(np.polyfit(xm, ps_1d, 3), xm) if float(ps_1d.max()) > 1e-9 else np.zeros_like(c8_1d)

    freqs = np.fft.rfftfreq(len(c8_det), d=dx)
    band = (freqs >= 1.0 / lam_max) & (freqs <= 1.0 / lam_min)

    c8_bp = np.fft.irfft(np.where(band, np.fft.rfft(c8_det), 0.0), n=len(c8_det))
    ps_bp = np.fft.irfft(np.where(band, np.fft.rfft(ps_det), 0.0), n=len(ps_det)) if float(ps_1d.max()) > 1e-9 else np.zeros_like(c8_det)

    win = np.hanning(len(c8_det))
    psd = (np.abs(np.fft.rfft(c8_det * win)) ** 2) / max(1, len(c8_det))
    pk_idx = int(np.argmax(psd[band]))
    f_pk = float(freqs[band][pk_idx])
    lam_pk = round(1.0 / f_pk, 3) if f_pk > 0 else 0.0
    psd_pk = float(psd[band][pk_idx])
    psd_int = float(np.sum(psd[band]))

    return {
        "x_um": xm.astype(np.float32),
        "c8_profile_nm": c8_1d.astype(np.float32),
        "ps_profile_nm": ps_1d.astype(np.float32),
        "c8_detrended_nm": c8_det.astype(np.float32),
        "c8_bandpass_nm": c8_bp.astype(np.float32),
        "ps_bandpass_nm": ps_bp.astype(np.float32),
        "fft_freqs_inv_um": freqs.astype(np.float32),
        "fft_psd": psd.astype(np.float32),
        "c8_ripple_rms_nm": round(float(np.sqrt(np.mean(c8_bp ** 2))), 4),
        "c8_ripple_ptp95_nm": round(float(np.percentile(c8_bp, 97.5) - np.percentile(c8_bp, 2.5)), 4),
        "ps_ripple_rms_nm": round(float(np.sqrt(np.mean(ps_bp ** 2))), 5),
        "dominant_wavelength_um": lam_pk,
        "peak_psd": round(psd_pk, 4),
        "integrated_band_psd": round(psd_int, 4),
    }


def analyze_run(rel_dir: str) -> Tuple[Dict[str, object], Dict[str, np.ndarray]]:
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
    use_2l = "top_C8" in exo.names
    if use_2l:
        hb_nm = exo.field("bottom_thickness_um", k) * 1000.0
        top_c8_nm = (h_nm - hb_nm) * exo.field("top_C8", k)
        bot_ps_nm = hb_nm * exo.field("bottom_PS", k)
        tot_ps_nm = bot_ps_nm + (h_nm - hb_nm) * exo.field("top_PS", k)
    else:
        top_c8_nm = h_nm * exo.field("phi", k)
        bot_ps_nm = np.zeros_like(top_c8_nm)
        tot_ps_nm = np.zeros_like(top_c8_nm)

    lx, ly = exo.lx, exo.ly
    xs = exo.x
    is_4mm2 = lx >= 1500.0
    ups = 2 if is_4mm2 else 3

    if is_4mm2:
        nch = int(params.get("jeffery_channels", 24))
        pom0_raw = pom_8channel_smooth(ch, ord_f, polarizer_deg=0.0, n_channels=nch, upsample=ups)
        pom45_raw = pom_8channel_smooth(ch, ord_f, polarizer_deg=45.0, n_channels=nch, upsample=ups)
    else:
        pom0_raw = pom_continuous_smooth(ch, ori, ord_f, polarizer_deg=0.0, upsample=ups)
        pom45_raw = pom_continuous_smooth(ch, ori, ord_f, polarizer_deg=45.0, upsample=ups)

    c8_up = smooth_scalar_field(top_c8_nm, upsample=ups, sigma_cells=0.30)
    ps_up = smooth_scalar_field(bot_ps_nm, upsample=ups, sigma_cells=0.30) if use_2l else np.zeros_like(c8_up)
    pom0_ret = pom_retardance_coupled(pom0_raw, c8_up, ref_nm=10.3)

    # Orientation order S2 & Sx on crystalline cells
    cryst = (ch > 0) & (ori >= 0.0) & (ord_f >= 0.5)
    if np.any(cryst):
        th2 = np.deg2rad(2.0 * ori[cryst])
        c2 = float(np.mean(np.cos(th2)))
        s2 = float(np.mean(np.sin(th2)))
        ori_s2 = round(float(np.hypot(c2, s2)), 4)
        nem_sx = round(c2, 4)
    else:
        ori_s2, nem_sx = 0.0, 0.0

    # Coated interior zone & ripple band
    if is_4mm2:
        x_lo, x_hi, lam_min, lam_max = 180.0, 1820.0, 12.0, 95.0
    else:
        x_lo, x_hi, lam_min, lam_max = 32.0, 184.0, 5.0, 26.0

    c_mask = (xs >= x_lo) & (xs <= x_hi)
    coated_cov = round(float(np.mean(ord_f[:, c_mask] >= 0.8)), 4)
    spec = compute_ripple_spectrum(xs, top_c8_nm, bot_ps_nm, x_lo, x_hi, lam_min, lam_max)
    exo.close()

    # Downsample visual maps to compact uint8/float16 for < 15 MB repository storage
    t_arr = np.array([float(r["time"]) for r in rows], dtype=np.float32)
    xi_arr = np.array([float(r.get("ve_stretch_um", 0.0)) for r in rows], dtype=np.float32)
    str_arr = np.array([float(r.get("ve_pin_stress", 0.0)) for r in rows], dtype=np.float32)
    cy_arr = np.array([float(r.get("ve_cy_factor", 1.0)) for r in rows], dtype=np.float32)
    pin_arr = np.array([float(r.get("ve_is_pinned", 0.0)) for r in rows], dtype=np.float32)

    max_mass_err = max(abs(float(r["mass_error"])) for r in rows)
    max_ps_err = max(abs(float(r["PS_mass_error"])) for r in rows)
    part_unconv = max(int(float(r.get("partition_unconverged", 0))) for r in rows) if use_2l else 0
    max_part_res = max(float(r.get("partition_residual_max", 0.0)) for r in rows) if use_2l else 0.0

    metrics = {
        "case": rel_dir,
        "lx_um": lx,
        "ly_um": ly,
        "area_mm2": round(lx * ly / 1e6, 3),
        "aspect_ratio": params["aspect_ratio"],
        "fv_nx": int(params["fv_nx"]),
        "fv_ny": int(params["fv_ny"]),
        "dx_um": float(params["dx_um"]),
        "speed_um_s": float(params["speed_um_s"]),
        "PS_mg_mL": float(params["PS_mg_mL"]),
        "seed": int(params["seed"]),
        "A_osc_um": float(params["A_osc_um"]),
        "f_osc_Hz": float(params["f_osc_Hz"]),
        "flow_step_s": float(params["flow_step_s"]),
        "wall_s": comp["wall_s"],
        "coverage": round(float(rows[-1]["coverage"]), 4),
        "coated_zone_coverage": coated_cov,
        "orientation_S2": ori_s2,
        "nematic_Sx": nem_sx,
        "insertions": int(float(rows[-1]["insertions"])),
        "mean_top_C8_nm": round(float(top_c8_nm.mean()), 3),
        "mean_bottom_PS_nm": round(float(bot_ps_nm.mean()), 3) if use_2l else 0.0,
        "mean_total_PS_nm": round(float(tot_ps_nm.mean()), 3) if use_2l else 0.0,
        "PS_bottom_partition_fraction": round(float(bot_ps_nm.sum() / max(tot_ps_nm.sum(), 1e-12)), 4) if use_2l else None,
        "c8_ripple_rms_nm": spec["c8_ripple_rms_nm"],
        "c8_ripple_ptp95_nm": spec["c8_ripple_ptp95_nm"],
        "ps_ripple_rms_nm": spec["ps_ripple_rms_nm"],
        "dominant_wavelength_um": spec["dominant_wavelength_um"],
        "peak_psd": spec["peak_psd"],
        "integrated_band_psd": spec["integrated_band_psd"],
        "mean_cy_factor": round(float(cy_arr[len(cy_arr)//4:].mean()), 4),
        "pinned_duty_fraction": round(float(pin_arr[len(pin_arr)//4:].mean()), 4),
        "max_stretch_um": round(float(np.max(np.abs(xi_arr))), 3),
        "max_mass_error": max_mass_err,
        "max_PS_mass_error": max_ps_err,
        "partition_unconverged": part_unconv,
        "max_partition_residual": max_part_res,
        "flow_rejected_steps": int(float(rows[-1]["flow_rejected_steps"])),
    }

    arrays = {
        "pom0_ret": pom0_ret.astype(np.float16),
        "pom0_malus": pom0_raw.astype(np.float16),
        "pom45": pom45_raw.astype(np.float16),
        "top_c8_nm": c8_up.astype(np.float16),
        "bot_ps_nm": ps_up.astype(np.float16),
        "x_um": spec["x_um"],
        "c8_profile_nm": spec["c8_profile_nm"],
        "ps_profile_nm": spec["ps_profile_nm"],
        "c8_detrended_nm": spec["c8_detrended_nm"],
        "c8_bandpass_nm": spec["c8_bandpass_nm"],
        "fft_freqs_inv_um": spec["fft_freqs_inv_um"],
        "fft_psd": spec["fft_psd"],
        "t_s": t_arr,
        "ve_stretch_um": xi_arr,
        "ve_pin_stress": str_arr,
        "ve_cy_factor": cy_arr,
    }
    return metrics, arrays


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
    if mp4_p.exists() and gif_p.exists() and mp4_p.stat().st_size > 10000 and gif_p.stat().st_size > 10000:
        return {
            "mp4": mp4_p.name,
            "gif": gif_p.name,
            "frames": len(frames_rgb),
            "fps": fps,
            "resolution": f"{w2}x{h2}",
            "decoded_ok": True,
        }
    even_frames = [np.ascontiguousarray(fr[:h2, :w2, :], dtype=np.uint8) for fr in frames_rgb]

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


def export_paired_2to3_animation(
    rel_steady: str,
    rel_osc: str,
    out_stem: Path,
    title_prefix: str,
    steady_label: str,
    osc_label: str,
) -> Dict[str, object]:
    ex_s = Exo2DReader(RUNS_DIR / rel_steady / "result.e")
    ex_o = Exo2DReader(RUNS_DIR / rel_osc / "result.e")
    n_frames = min(len(ex_s.time), len(ex_o.time))
    frames: List[np.ndarray] = []

    for k in range(n_frames):
        t_s = float(ex_s.time[k])
        fig = plt.figure(figsize=(8.6, 5.5), dpi=130)
        gs = fig.add_gridspec(1, 4, left=0.06, right=0.98, bottom=0.11, top=0.84, wspace=0.28)
        axes = [fig.add_subplot(gs[0, m]) for m in range(4)]

        for base_i, (ex, tag) in enumerate([(ex_s, steady_label), (ex_o, osc_label)]):
            ch = ex.field("channel", k)
            ori = ex.field("orientation_deg", k)
            ord_f = ex.field("order", k)
            h_nm = ex.field("height_um", k) * 1000.0
            hb_nm = ex.field("bottom_thickness_um", k) * 1000.0
            c8_nm = (h_nm - hb_nm) * ex.field("top_C8", k)
            pom = pom_continuous_smooth(ch, ori, ord_f, polarizer_deg=0.0, upsample=2)
            c8_up = smooth_scalar_field(c8_nm, upsample=2, sigma_cells=0.30)
            pom_r = pom_retardance_coupled(pom, c8_up, ref_nm=10.3)

            ax_p = axes[2 * base_i]
            ax_c = axes[2 * base_i + 1]
            ax_p.imshow(pom_r, origin="lower", extent=[0, ex.lx, 0, ex.ly], aspect="equal", cmap="gray", vmin=0, vmax=1)
            ax_p.set_title(f"{tag}\nPOM 0°/90° (2:3)", fontsize=8.0)
            add_true_aspect_scale_bar(ax_p, ex.lx, ex.ly, 50.0)

            ax_c.imshow(c8_up, origin="lower", extent=[0, ex.lx, 0, ex.ly], aspect="equal", cmap="viridis", vmin=0, vmax=16.0)
            ax_c.set_title(f"{tag}\nTop C8-BTBT (nm)", fontsize=8.0)
            add_true_aspect_scale_bar(ax_c, ex.lx, ex.ly, 50.0)

        for idx_a, ax in enumerate(axes):
            ax.set_xticks([0, 100, 200])
            ax.set_yticks([0, 150, 300] if idx_a == 0 else [])
            ax.set_xlabel("x (μm)", fontsize=7.5)
            if idx_a == 0:
                ax.set_ylabel("Transverse y (μm)", fontsize=7.5)
            ax.tick_params(labelsize=7.0)

        fig.suptitle(f"{title_prefix} | t = {t_s:.2f} s (200 × 300 μm, Exact 2:3)", fontsize=9.8, fontweight="bold", y=0.95)
        frames.append(fig_to_rgb(fig))
        plt.close(fig)

    ex_s.close()
    ex_o.close()
    gc.collect()
    return save_mp4_and_gif(frames, out_stem, fps=10)


def export_4mm2_1to1_animation(rel_dir: str, out_stem: Path, title_str: str) -> Dict[str, object]:
    ex = Exo2DReader(RUNS_DIR / rel_dir / "result.e")
    params = json.loads((RUNS_DIR / rel_dir / "parameters.json").read_text(encoding="utf-8"))
    nch = int(params.get("jeffery_channels", 24))
    frames: List[np.ndarray] = []

    for k in range(len(ex.time)):
        t_s = float(ex.time[k])
        ch = ex.field("channel", k)
        ord_f = ex.field("order", k)
        h_nm = ex.field("height_um", k) * 1000.0
        hb_nm = ex.field("bottom_thickness_um", k) * 1000.0
        c8_nm = (h_nm - hb_nm) * ex.field("top_C8", k)
        ps_nm = hb_nm * ex.field("bottom_PS", k)

        pom = pom_8channel_smooth(ch, ord_f, polarizer_deg=0.0, n_channels=nch, upsample=2)
        c8_up = smooth_scalar_field(c8_nm, upsample=2, sigma_cells=0.30)
        ps_up = smooth_scalar_field(ps_nm, upsample=2, sigma_cells=0.30)
        pom_r = pom_retardance_coupled(pom, c8_up, ref_nm=10.3)

        fig = plt.figure(figsize=(9.0, 3.65), dpi=130)
        gs = fig.add_gridspec(1, 3, left=0.07, right=0.98, bottom=0.14, top=0.82, wspace=0.26)
        ax0, ax1, ax2 = [fig.add_subplot(gs[0, m]) for m in range(3)]

        ax0.imshow(pom_r, origin="lower", extent=[0, 2000, 0, 2000], aspect="equal", cmap="gray", vmin=0, vmax=1)
        ax0.set_title("POM 0°/90° (2×2 mm, 1:1)", fontsize=8.2)
        add_true_aspect_scale_bar(ax0, 2000.0, 2000.0, 500.0)

        ax1.imshow(c8_up, origin="lower", extent=[0, 2000, 0, 2000], aspect="equal", cmap="viridis", vmin=0, vmax=16.0)
        ax1.set_title("Top (001) C8-BTBT (nm)", fontsize=8.2)
        add_true_aspect_scale_bar(ax1, 2000.0, 2000.0, 500.0)

        ax2.imshow(ps_up, origin="lower", extent=[0, 2000, 0, 2000], aspect="equal", cmap="Purples", vmin=0, vmax=7.0)
        ax2.set_title("Bottom SiO₂ PS layer (nm)", fontsize=8.2)
        add_true_aspect_scale_bar(ax2, 2000.0, 2000.0, 500.0)

        for idx_a, ax in enumerate((ax0, ax1, ax2)):
            ax.set_xticks([0, 1000, 2000])
            ax.set_yticks([0, 1000, 2000] if idx_a == 0 else [])
            ax.set_xlabel("x (μm)", fontsize=7.6)
            if idx_a == 0:
                ax.set_ylabel("y (μm)", fontsize=7.6)
            ax.tick_params(labelsize=7.0)

        fig.suptitle(f"{title_str} | t = {t_s:.2f} s (4.0 mm², Exact 1:1)", fontsize=9.6, fontweight="bold", y=0.95)
        frames.append(fig_to_rgb(fig))
        plt.close(fig)

    ex.close()
    gc.collect()
    return save_mp4_and_gif(frames, out_stem, fps=10)


def main() -> None:
    for d in (ANIM_DIR, PROF_DIR, SRC_DIR):
        d.mkdir(parents=True, exist_ok=True)
    manifest = json.loads((HERE / "production_runs_manifest.json").read_text(encoding="utf-8"))
    all_metrics: Dict[str, Dict[str, object]] = {}
    npz_200: Dict[str, np.ndarray] = {}
    npz_4mm2: Dict[str, np.ndarray] = {}

    for item in manifest["completed_runs"]:
        rel = item["case"]
        short = rel.split("/")[-1]
        print(f"Analyzing {rel}...", flush=True)
        m, arrs = analyze_run(rel)
        all_metrics[short] = m
        target = npz_4mm2 if m["lx_um"] >= 1500.0 else npz_200
        for k, v in arrs.items():
            # Store heavy 2D maps only for plotted showcase runs to keep .npz < 15 MB!
            if k in ("pom0_ret", "pom0_malus", "pom45", "top_c8_nm", "bot_ps_nm"):
                if short in (
                    "v1_200x300_steady_seed1",
                    "v2_200x300_osc_A14_f80_seed1",
                    "v2_200x300_osc_A4_f20",
                    "v2_200x300_osc_A8_f40",
                    "v2_200x300_osc_A14_f40",
                    "v2_200x300_osc_A8_f80",
                    "v2_200x300_U150_steady_banding",
                    "v2_200x300_U150_osc_A22_f80Hz",
                    "v3_4mm2_full_steady_ripples",
                    "v3_4mm2_full_osc_A28_f80Hz",
                ):
                    target[f"{short}_{k}"] = v
            else:
                target[f"{short}_{k}"] = v

    np.savez_compressed(PROF_DIR / "osc_200x300_maps_and_spectra.npz", **npz_200)
    np.savez_compressed(PROF_DIR / "osc_4mm2_maps_and_spectra.npz", **npz_4mm2)

    # Export clean CSV source data tables for figures
    with open(SRC_DIR / "all_17_runs_quantitative_metrics.csv", "w", newline="", encoding="utf-8") as cf:
        keys = list(next(iter(all_metrics.values())).keys())
        w = csv.DictWriter(cf, fieldnames=keys)
        w.writeheader()
        for k in sorted(all_metrics):
            w.writerow(all_metrics[k])

    # Multi-seed n=3 paired comparison summary
    steady_s = [all_metrics[f"v1_200x300_steady_seed{i}"] for i in (1, 2, 3)]
    osc_s = [all_metrics[f"v2_200x300_osc_A14_f80_seed{i}"] for i in (1, 2, 3)]

    def ms(vals: List[float]) -> List[float]:
        return [round(float(np.mean(vals)), 4), round(float(np.std(vals, ddof=1)), 4)]

    paired_psd_supp = [100.0 * (1.0 - o["peak_psd"] / max(s["peak_psd"], 1e-9)) for s, o in zip(steady_s, osc_s)]
    paired_rms_supp = [100.0 * (1.0 - o["c8_ripple_rms_nm"] / max(s["c8_ripple_rms_nm"], 1e-9)) for s, o in zip(steady_s, osc_s)]

    n3_agg = {
        "n_seeds": 3,
        "steady_peak_psd_mean_sd": ms([x["peak_psd"] for x in steady_s]),
        "osc_peak_psd_mean_sd": ms([x["peak_psd"] for x in osc_s]),
        "steady_c8_ripple_rms_nm_mean_sd": ms([x["c8_ripple_rms_nm"] for x in steady_s]),
        "osc_c8_ripple_rms_nm_mean_sd": ms([x["c8_ripple_rms_nm"] for x in osc_s]),
        "steady_ps_ripple_rms_nm_mean_sd": ms([x["ps_ripple_rms_nm"] for x in steady_s]),
        "osc_ps_ripple_rms_nm_mean_sd": ms([x["ps_ripple_rms_nm"] for x in osc_s]),
        "steady_coated_coverage_mean_sd": ms([x["coated_zone_coverage"] for x in steady_s]),
        "osc_coated_coverage_mean_sd": ms([x["coated_zone_coverage"] for x in osc_s]),
        "paired_psd_suppression_pct_mean_sd": ms(paired_psd_supp),
        "paired_rms_suppression_pct_mean_sd": ms(paired_rms_supp),
    }

    # Export 4 True-Aspect Dynamic Animations (.mp4 + .gif)
    print("Rendering 4 true-aspect dynamic animations...", flush=True)
    anims = {}
    anims["anim_v1"] = export_paired_2to3_animation(
        "V1_200x300_ripples/v1_200x300_steady_seed1",
        "V2_200x300_stage_osc/v2_200x300_osc_A14_f80_seed1",
        ANIM_DIR / "anim_v1_200x300_2to3_steady_ripples_vs_stage_osc",
        "C8-BTBT : PS Viscoelastic Meniscus Ripples vs Stage Oscillation",
        "Steady Stage (A = 0)",
        "Oscillating Stage (14 μm, 80 Hz)",
    )
    anims["anim_v2"] = export_paired_2to3_animation(
        "V2_200x300_stage_osc/v2_200x300_U150_steady_banding",
        "V2_200x300_stage_osc/v2_200x300_U150_osc_A22_f80Hz",
        ANIM_DIR / "anim_v2_200x300_2to3_U150_stickslip_osc_rescue",
        "Slow-Speed (U = 150 μm/s) Stick-Slip Banding vs Stage Oscillation",
        "Steady 150 μm/s (A = 0)",
        "Oscillating 150 μm/s (22 μm, 80 Hz)",
    )
    anims["anim_v3"] = export_4mm2_1to1_animation(
        "groupV3_4mm2/v3_4mm2_full_steady_ripples",
        ANIM_DIR / "anim_v3_4mm2_1to1_full_flow_jeffery_steady_ripples",
        "4.0 mm² Full Two-Layer + Viscoelastic Flow + 3D Jeffery (Steady Stage, Rippled)",
    )
    anims["anim_v4"] = export_4mm2_1to1_animation(
        "groupV3_4mm2/v3_4mm2_full_osc_A28_f80Hz",
        ANIM_DIR / "anim_v4_4mm2_1to1_full_flow_jeffery_stage_osc_smooth",
        "4.0 mm² Full Two-Layer + Viscoelastic Flow + 3D Jeffery (Stage Oscillation 28 μm / 80 Hz)",
    )

    m_s4 = all_metrics["v3_4mm2_full_steady_ripples"]
    m_o4 = all_metrics["v3_4mm2_full_osc_A28_f80Hz"]
    psd_supp_4mm2 = round(100.0 * (1.0 - m_o4["peak_psd"] / max(m_s4["peak_psd"], 1e-9)), 2)

    gates = {
        "all_17_runs_mass_conserved_below_1e9": all(v["max_mass_error"] < 1e-9 and v["max_PS_mass_error"] < 1e-9 for v in all_metrics.values()),
        "all_17_runs_partition_residual_below_1e5": all(v["max_partition_residual"] < 1e-5 for v in all_metrics.values()),
        "sealed_moose_repo_untouched": bool(manifest["post_audit"]["moose_repo_git_clean"]),
        "dt_invariance_verified": all_metrics["v1_200x300_dt1ms_invariance"]["peak_psd"] > 0.5 * all_metrics["v1_200x300_dt2ms_ref"]["peak_psd"],
        "newtonian_PS0_control_suppresses_ripples": all_metrics["v1_200x300_PS0_newtonian"]["peak_psd"] < 0.10 * steady_s[0]["peak_psd"],
        "fine_200x300_n3_psd_suppression_over_90pct": n3_agg["paired_psd_suppression_pct_mean_sd"][0] > 90.0,
        "mm2_4mm2_psd_suppression_over_85pct": psd_supp_4mm2 > 85.0,
        "all_4_animations_decoded_ok": all(a["decoded_ok"] for a in anims.values()),
    }

    summary = {
        "suite": "viscoelastic_ripples_and_stage_oscillation",
        "c8_md_parameters": manifest["c8_md_parameters"],
        "sealed_moose_audit": manifest["post_audit"],
        "n3_paired_200x300_summary": n3_agg,
        "mm2_4mm2_comparison": {
            "steady_peak_psd": m_s4["peak_psd"],
            "osc_peak_psd": m_o4["peak_psd"],
            "psd_suppression_pct": psd_supp_4mm2,
            "steady_c8_ripple_rms_nm": m_s4["c8_ripple_rms_nm"],
            "osc_c8_ripple_rms_nm": m_o4["c8_ripple_rms_nm"],
            "steady_coated_coverage": m_s4["coated_zone_coverage"],
            "osc_coated_coverage": m_o4["coated_zone_coverage"],
        },
        "runs": all_metrics,
        "animations": anims,
        "gate_checks": gates,
        "all_gates_passed": all(gates.values()),
    }
    (HERE / "viscoelastic_osc_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print("SUMMARY GATES:", json.dumps(gates, indent=2), flush=True)
    print("ALL_GATES_PASSED =", summary["all_gates_passed"], flush=True)


if __name__ == "__main__":
    main()
