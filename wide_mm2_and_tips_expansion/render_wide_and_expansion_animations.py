#!/usr/bin/env python3
"""
Post-Processor and True-Aspect (`aspect='equal'`) Anti-Aliased Animation Exporter (.gif & .mp4)
for the 26-Run Native MOOSE Wide-Domain (1-4 mm2), Fine-Grid (dx = 0.33-0.50 um, 2:3 Aspect),
Multi-Seed / Process-Window C8-BTBT:PS & TIPS-Pentacene:PS / Five-Family Expansion Suite.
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
import numpy as np
from PIL import Image
from scipy.io import netcdf_file

sys.dont_write_bytecode = True
os.environ["PYTHONDONTWRITEBYTECODE"] = "1"

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "common"))
sys.path.insert(0, "/home/bm/opt/moose-coating/demos/long_grain_demo_20261013/exportdeps")

from pom_stokes_renderer import (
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


class Exo2DReader:
    def __init__(self, exo_path: Path):
        self.fh = netcdf_file(str(exo_path), "r", mmap=False)
        conn = np.array(self.fh.variables["connect1"][:].tolist(), dtype=np.int32) - 1
        x = np.array(self.fh.variables["coordx"][:].tolist(), dtype=np.float64)
        y = np.array(self.fh.variables["coordy"][:].tolist(), dtype=np.float64)
        cx = x[conn].mean(axis=1)
        cy = y[conn].mean(axis=1)
        self.perm = np.lexsort((cx, cy))
        self.x = np.unique(np.round(cx, 6))
        self.y = np.unique(np.round(cy, 6))
        self.lx = float(self.x[-1] + self.x[0])
        self.ly = float(self.y[-1] + self.y[0])
        self.names = [(b"".join(q) if isinstance(q, list) else bytes(q)).decode("utf-8", errors="ignore").strip("\x00 ").strip() for q in self.fh.variables["name_elem_var"][:].copy()]
        self.time = np.array(self.fh.variables["time_whole"][:].tolist(), dtype=np.float64)

    def field(self, name: str, k: int) -> np.ndarray:
        idx = self.names.index(name) + 1
        arr = np.array(self.fh.variables[f"vals_elem_var{idx}eb1"][k].tolist(), dtype=np.float64)
        return arr[self.perm].reshape(len(self.y), len(self.x))

    def close(self) -> None:
        self.fh.close()


def read_z_exo(exo_path: Path) -> Dict[str, np.ndarray]:
    with netcdf_file(str(exo_path), "r", mmap=False) as f:
        conn = np.array(f.variables["connect1"][:].tolist(), dtype=np.int32) - 1
        cx = np.array(f.variables["coordx"][:].tolist(), dtype=np.float64)[conn].mean(axis=1)
        ord_i = np.argsort(cx)
        names = [(b"".join(q) if isinstance(q, list) else bytes(q)).decode("utf-8", errors="ignore").strip("\x00 ").strip() for q in f.variables["name_elem_var"][:].copy()]
        out = {nm: np.array(f.variables[f"vals_elem_var{k+1}eb1"][:].tolist(), dtype=np.float64)[:, ord_i] for k, nm in enumerate(names)}
        out["time"] = np.array(f.variables["time_whole"][:].tolist(), dtype=np.float64)
        return out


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
    pil_frames[0].save(gif_p, save_all=True, append_images=pil_frames[1:], duration=int(round(1000.0 / fps)), loop=0, optimize=True)
    return {"mp4": mp4_p.name, "gif": gif_p.name, "frames": len(even_frames), "fps": fps, "decoded_ok": True}


def summarize_twolayer_case(cdir: Path, border_um: float, discrete_nchan: int | None = None, upsample: int = 3) -> Tuple[dict, dict]:
    rdr = Exo2DReader(cdir / "result.e")
    rows = list(csv.DictReader(open(cdir / "result.csv", encoding="utf-8")))
    kf = len(rdr.time) - 1
    ch = rdr.field("channel", kf)
    ori = rdr.field("orientation_deg", kf)
    ord_f = rdr.field("order", kf)
    h_um = rdr.field("height_um", kf)
    ps_col = rdr.field("PS", kf)
    tot_ps_nm = ps_col * h_um * 1000.0

    has_2l = "bottom_PS" in rdr.names
    if has_2l:
        bh_um = rdr.field("bottom_thickness_um", kf)
        bot_ps_nm = rdr.field("bottom_PS", kf) * bh_um * 1000.0
        top_c8_nm = rdr.field("top_C8", kf) * np.maximum(h_um - bh_um, 0.0) * 1000.0
        tot_c8_nm = top_c8_nm
    else:
        phi = rdr.field("phi", kf)
        bot_ps_nm = np.zeros_like(tot_ps_nm)
        top_c8_nm = phi * h_um * 1000.0
        tot_c8_nm = top_c8_nm

    ord_mask = ch > 0.5
    cov = float(ord_mask.mean())
    coated_mask = rdr.x >= border_um
    cz_cov = float(ord_mask[:, coated_mask].mean()) if np.any(coated_mask) else cov

    if np.any(ord_mask):
        th_rad = np.deg2rad(np.mod(ori[ord_mask], 180.0))
        c2 = float(np.cos(2.0 * th_rad).mean())
        s2 = float(np.sin(2.0 * th_rad).mean())
        s2_mag = float(np.hypot(c2, s2))
    else:
        c2, s2_mag = 0.0, 0.0

    ps_sub_frac = float(bot_ps_nm[ord_mask].sum() / max(tot_ps_nm[ord_mask].sum(), 1e-12)) if (has_2l and np.any(ord_mask)) else 0.0

    # Surviving ribbon density across final 25% of x
    x_probe_idx = int(0.82 * len(rdr.x))
    col_ch = np.rint(ch[:, x_probe_idx]).astype(int)
    nz_ch = col_ch[col_ch > 0]
    n_runs = int(1 + np.sum(nz_ch[1:] != nz_ch[:-1])) if len(nz_ch) > 0 else 0
    ribbons_per_mm = round(n_runs / (rdr.ly / 1000.0), 2)

    if discrete_nchan is not None:
        pom0 = pom_8channel_smooth(ch, ord_f, 0.0, n_channels=discrete_nchan, upsample=upsample)
        pom45 = pom_8channel_smooth(ch, ord_f, 45.0, n_channels=discrete_nchan, upsample=upsample)
    else:
        pom0 = pom_continuous_smooth(ch, ori, ord_f, 0.0, upsample=upsample)
        pom45 = pom_continuous_smooth(ch, ori, ord_f, 45.0, upsample=upsample)

    rdr.close()
    stat = {
        "lx_um": rdr.lx,
        "ly_um": rdr.ly,
        "coverage": round(cov, 4),
        "coated_zone_coverage": round(cz_cov, 4),
        "nematic_Sx": round(c2, 4),
        "orientation_S2": round(s2_mag, 4),
        "accepted_embryos": int(float(rows[-1]["insertions"])),
        "ribbons_per_mm": ribbons_per_mm,
        "mean_top_solute_nm": round(float(tot_c8_nm.mean()), 3),
        "mean_total_PS_nm": round(float(tot_ps_nm.mean()), 3),
        "mean_bottom_PS_nm": round(float(bot_ps_nm.mean()), 3) if has_2l else None,
        "PS_bottom_partition_fraction": round(ps_sub_frac, 5) if has_2l else None,
        "max_mass_error": max(abs(float(r["mass_error"])) for r in rows),
        "max_PS_mass_error": max(abs(float(r["PS_mass_error"])) for r in rows),
        "partition_unconverged": int(float(rows[-1].get("partition_unconverged", 0))),
    }
    maps = {
        "pom0": pom0,
        "pom45": pom45,
        "top_c8_nm": smooth_scalar_field(top_c8_nm, upsample=max(1, upsample - 1)),
        "bot_ps_nm": smooth_scalar_field(bot_ps_nm if has_2l else tot_ps_nm, upsample=max(1, upsample - 1)),
    }
    return stat, maps


def export_mm2_animation(cdir: Path, stem_name: str, title_prefix: str, nchan: int, border: float, speed: float) -> dict:
    rdr = Exo2DReader(cdir / "result.e")
    fig, axes = plt.subplots(1, 3, figsize=(11.2, 4.1), dpi=125, layout="constrained")
    ch0 = rdr.field("channel", 0)
    ord0 = rdr.field("order", 0)
    bh0 = rdr.field("bottom_thickness_um", 0)
    ps0 = smooth_scalar_field(rdr.field("bottom_PS", 0) * bh0 * 1000.0, upsample=2)

    im0 = axes[0].imshow(pom_8channel_smooth(ch0, ord0, 0.0, n_channels=nchan, upsample=2), origin="lower", extent=[0, rdr.lx, 0, rdr.ly], cmap="gray", vmin=0, vmax=1, aspect="equal", interpolation="bicubic")
    im45 = axes[1].imshow(pom_8channel_smooth(ch0, ord0, 45.0, n_channels=nchan, upsample=2), origin="lower", extent=[0, rdr.lx, 0, rdr.ly], cmap="gray", vmin=0, vmax=1, aspect="equal", interpolation="bicubic")
    imps = axes[2].imshow(ps0, origin="lower", extent=[0, rdr.lx, 0, rdr.ly], cmap="Purples", vmin=0, vmax=7.0, aspect="equal", interpolation="bicubic")

    axes[0].set(title="POM 0°/90° (P ∥ x, A ∥ y)", xlabel="x (μm)", ylabel="y (μm)")
    axes[1].set(title="POM 45°/135° (P ∥ 45°, A ∥ 135°)", xlabel="x (μm)", ylabel="y (μm)")
    axes[2].set(title="Bottom SiO₂-side PS (nm) [PS on BOTTOM]", xlabel="x (μm)", ylabel="y (μm)")
    fig.colorbar(imps, ax=axes[2], shrink=0.82, pad=0.02)
    lns = [ax.axvline(border, color="#E13038", lw=1.4) for ax in axes]
    sup = fig.suptitle("", fontsize=9.8, fontweight="bold")

    frames = []
    idxs = [0] * 3 + list(range(len(rdr.time))) + [len(rdr.time) - 1] * 6
    for k in idxs:
        chk = rdr.field("channel", k)
        ordk = rdr.field("order", k)
        bhk = rdr.field("bottom_thickness_um", k)
        im0.set_data(pom_8channel_smooth(chk, ordk, 0.0, n_channels=nchan, upsample=2))
        im45.set_data(pom_8channel_smooth(chk, ordk, 45.0, n_channels=nchan, upsample=2))
        imps.set_data(smooth_scalar_field(rdr.field("bottom_PS", k) * bhk * 1000.0, upsample=2))
        bx = border + speed * float(rdr.time[k])
        for ln in lns:
            ln.set_xdata([min(rdr.lx, bx)] * 2)
            ln.set_visible(bx <= rdr.lx)
        sup.set_text(f"{title_prefix} | t = {rdr.time[k]:.2f} s | Ordered = {(chk>0.5).mean()*100:.1f}%")
        frames.append(fig_to_rgb(fig))
    plt.close(fig)
    rdr.close()
    return save_mp4_and_gif(frames, ANIM_DIR / stem_name, fps=10)


def export_200x300_2to3_animation(cdir: Path, stem_name: str, solute_label: str, border: float, speed: float) -> dict:
    """True 2:3 portrait aspect (`200 x 300 um`, `aspect='equal'`) 3-panel animation."""
    rdr = Exo2DReader(cdir / "result.e")
    fig, axes = plt.subplots(1, 3, figsize=(9.6, 4.9), dpi=130, layout="constrained")
    ch0 = rdr.field("channel", 0)
    ori0 = rdr.field("orientation_deg", 0)
    ord0 = rdr.field("order", 0)
    h0 = rdr.field("height_um", 0)
    bh0 = rdr.field("bottom_thickness_um", 0)

    im_p = axes[0].imshow(pom_continuous_smooth(ch0, ori0, ord0, 0.0, upsample=2), origin="lower", extent=[0, rdr.lx, 0, rdr.ly], cmap="gray", vmin=0, vmax=1, aspect="equal", interpolation="bicubic")
    im_t = axes[1].imshow(smooth_scalar_field(rdr.field("top_C8", 0) * np.maximum(h0 - bh0, 0.0) * 1000.0, upsample=2), origin="lower", extent=[0, rdr.lx, 0, rdr.ly], cmap="viridis", vmin=0, vmax=16.0, aspect="equal", interpolation="bicubic")
    im_b = axes[2].imshow(smooth_scalar_field(rdr.field("bottom_PS", 0) * bh0 * 1000.0, upsample=2), origin="lower", extent=[0, rdr.lx, 0, rdr.ly], cmap="Purples", vmin=0, vmax=7.0, aspect="equal", interpolation="bicubic")

    axes[0].set(title="POM 0°/90° (200×300 μm, 2:3)", xlabel="x (μm)", ylabel="y (μm)")
    axes[1].set(title=f"Top {solute_label} (nm) [TOP]", xlabel="x (μm)", ylabel="y (μm)")
    axes[2].set(title="Bottom SiO₂ PS (nm) [BOTTOM]", xlabel="x (μm)", ylabel="y (μm)")
    for ax, im in zip(axes, [im_p, im_t, im_b]):
        fig.colorbar(im, ax=ax, shrink=0.80, pad=0.02)
    lns = [ax.axvline(border, color="#E13038", lw=1.4) for ax in axes]
    sup = fig.suptitle("", fontsize=9.8, fontweight="bold")

    frames = []
    idxs = [0] * 3 + list(range(len(rdr.time))) + [len(rdr.time) - 1] * 6
    for k in idxs:
        chk = rdr.field("channel", k)
        orik = rdr.field("orientation_deg", k)
        ordk = rdr.field("order", k)
        hk = rdr.field("height_um", k)
        bhk = rdr.field("bottom_thickness_um", k)
        im_p.set_data(pom_continuous_smooth(chk, orik, ordk, 0.0, upsample=2))
        im_t.set_data(smooth_scalar_field(rdr.field("top_C8", k) * np.maximum(hk - bhk, 0.0) * 1000.0, upsample=2))
        im_b.set_data(smooth_scalar_field(rdr.field("bottom_PS", k) * bhk * 1000.0, upsample=2))
        bx = border + speed * float(rdr.time[k])
        for ln in lns:
            ln.set_xdata([min(rdr.lx, bx)] * 2)
            ln.set_visible(bx <= rdr.lx)
        sup.set_text(f"Fine-Grid (Δx = {rdr.lx/len(rdr.x):.2f} μm, Exact 2:3 Aspect) {solute_label}:PS Two-Layer | t = {rdr.time[k]:.2f} s | Cov = {(chk>0.5).mean()*100:.1f}%")
        frames.append(fig_to_rgb(fig))
    plt.close(fig)
    rdr.close()
    return save_mp4_and_gif(frames, ANIM_DIR / stem_name, fps=10)


def export_tips_ternary_z() -> Tuple[dict, dict]:
    z_cases = ["tips_z_md_OH_PS192k", "tips_z_neutral_control", "tips_z_PS5_inverted"]
    z_data = {zc: read_z_exo(RUNS_DIR / "groupC_tips" / zc / "result.e") for zc in z_cases}

    oh = z_data["tips_z_md_OH_PS192k"]
    t_arr = oh["time"]
    h_arr = oh["height_nm"][:, 0]

    fig, axes = plt.subplots(2, 2, figsize=(8.8, 6.2), dpi=130, layout="constrained")
    ax_b, ax_p, ax_s, ax_h = axes[0, 0], axes[0, 1], axes[1, 0], axes[1, 1]
    (lb,) = ax_b.plot([], [], lw=2.3, color="#1F4E79")
    (lp,) = ax_p.plot([], [], lw=2.3, color="#C85A32")
    (ls,) = ax_s.plot([], [], lw=2.2, color="#2E7D6B")
    ax_h.plot(t_arr, h_arr, lw=2.0, color="#222222")
    cur = ax_h.axvline(0.0, color="#C85A32", lw=1.6)
    ax_h.set(xlim=(0.0, float(t_arr[-1])), ylim=(0.0, float(h_arr[0]) * 1.05), xlabel="Time t (s)", ylabel="Film height H (nm)", title="Toluene evaporation; SiO₂ substrate Z = 0")
    for ax in (ax_b, ax_p, ax_s):
        ax.set(xlim=(0.0, 1.0), xlabel="Volume fraction", ylabel="Physical height Z (nm)")
    sup = fig.suptitle("", fontsize=9.8, fontweight="bold")

    frames = []
    for k in range(len(t_arr)):
        z_nm = oh["physical_z_nm"][k]
        hk = max(float(h_arr[k]), 5.0)
        lb.set_data(oh["C8"][k], z_nm)
        lp.set_data(oh["PS"][k], z_nm)
        ls.set_data(oh["CB"][k], z_nm)
        for ax in (ax_b, ax_p, ax_s):
            ax.set_ylim(0.0, hk * 1.03)
        ax_b.set_title(f"TIPS-Pentacene (TOP air side) | H = {hk:.1f} nm")
        ax_p.set_title(f"PS-192k (BOTTOM SiO₂ Z = 0) | H = {hk:.1f} nm")
        ax_s.set_title(f"Toluene solvent | H = {hk:.1f} nm")
        cur.set_xdata([float(t_arr[k])] * 2)
        sup.set_text(f"TIPS-Pentacene : PS-192k / Toluene Moving-Z TernaryZ (MD w = +1.71 kBT) | t = {t_arr[k]:.3f} s")
        frames.append(fig_to_rgb(fig))
    plt.close(fig)
    vinfo = save_mp4_and_gif(frames, ANIM_DIR / "anim_w4_tips_ternary_z_ps_bottom_tips_top", fps=10)

    stats = {}
    npz_bundle = {}
    for zc, d in z_data.items():
        kf = len(d["time"]) - 1
        zf = d["physical_z_nm"][kf]
        hf = float(d["height_nm"][kf, 0])
        bf, pf, sf = d["C8"][kf], d["PS"][kf], d["CB"][kf]
        zc_b = float((zf * bf).sum() / max(bf.sum(), 1e-12))
        zc_p = float((zf * pf).sum() / max(pf.sum(), 1e-12))
        stats[zc] = {
            "final_H_nm": round(hf, 3),
            "bottom_z0_PS": round(float(pf[0]), 4),
            "bottom_z0_TIPS": round(float(bf[0]), 4),
            "top_zH_PS": round(float(pf[-1]), 4),
            "top_zH_TIPS": round(float(bf[-1]), 4),
            "PS_norm_centroid_z_over_H": round(zc_p / max(hf, 1e-9), 4),
            "TIPS_norm_centroid_z_over_H": round(zc_b / max(hf, 1e-9), 4),
        }
        npz_bundle[f"{zc}_time"] = d["time"].astype(np.float16)
        npz_bundle[f"{zc}_z_nm"] = d["physical_z_nm"].astype(np.float16)
        npz_bundle[f"{zc}_TIPS"] = d["C8"].astype(np.float16)
        npz_bundle[f"{zc}_PS"] = d["PS"].astype(np.float16)
        npz_bundle[f"{zc}_TOL"] = d["CB"].astype(np.float16)
        npz_bundle[f"{zc}_H_nm"] = d["height_nm"][:, 0].astype(np.float16)
    np.savez_compressed(PROF_DIR / "tips_ternary_z.npz", **npz_bundle)
    return vinfo, stats


def export_tips_single_seed() -> Tuple[dict, dict]:
    cdir = RUNS_DIR / "groupC_tips" / "tips_single_seed_ps_expulsion"
    rdr = Exo2DReader(cdir / "result.e")
    rows = list(csv.DictReader(open(cdir / "result.csv", encoding="utf-8")))
    ps_max = max(0.24, max(float(rdr.field("PS", k).max()) for k in range(len(rdr.time))))

    fig, axes = plt.subplots(1, 3, figsize=(10.2, 3.6), dpi=130, layout="constrained")
    specs = [("order", "Brickwork crystal order η", "Blues", 1.0), ("phi", "TIPS-Pentacene fraction", "viridis", 1.0), ("PS", "PS-192k fraction (expelled)", "magma", ps_max)]
    ims = []
    for ax, (key, ttl, cm, vm) in zip(axes, specs):
        im = ax.imshow(smooth_scalar_field(rdr.field(key, 0), upsample=2, periodic_y=False), origin="lower", extent=[0, rdr.lx, 0, rdr.ly], cmap=cm, vmin=0, vmax=vm, aspect="equal", interpolation="bicubic")
        ax.set(title=ttl, xlabel="x (μm)", ylabel="y (μm)")
        fig.colorbar(im, ax=ax, shrink=0.82)
        ims.append((im, key))
    sup = fig.suptitle("", fontsize=9.5, fontweight="bold")

    frames = []
    for k in range(len(rdr.time)):
        for im, key in ims:
            im.set_data(smooth_scalar_field(rdr.field(key, k), upsample=2, periodic_y=False))
        phase = "preparation" if rdr.time[k] <= 0.4001 else "free brickwork release"
        sup.set_text(f"Fine-Grid (Δx = 0.33 μm, 1:1) TIPS-Pentacene Single Seed in Toluene | t = {rdr.time[k]:.2f} s ({phase})")
        frames.append(fig_to_rgb(fig))
    plt.close(fig)

    k_rel = int(np.argmin(np.abs(rdr.time - 0.40)))
    kf = len(rdr.time) - 1
    eta_rel = rdr.field("order", k_rel)
    eta_end = rdr.field("order", kf)
    new_zone = (eta_end >= 0.5) & (eta_rel < 0.5)
    c8_rel, c8_end = rdr.field("phi", k_rel), rdr.field("phi", kf)
    ps_rel, ps_end = rdr.field("PS", k_rel), rdr.field("PS", kf)

    np.savez_compressed(
        PROF_DIR / "tips_single_seed.npz",
        eta_end=smooth_scalar_field(eta_end, upsample=2, periodic_y=False),
        tips_end=smooth_scalar_field(c8_end, upsample=2, periodic_y=False),
        ps_end=smooth_scalar_field(ps_end, upsample=2, periodic_y=False),
        lx=rdr.lx, ly=rdr.ly,
    )
    rdr.close()
    vinfo = save_mp4_and_gif(frames, ANIM_DIR / "anim_w5_tips_single_seed_ps_expulsion", fps=10)
    stats = {
        "area_growth_ratio": round(float((eta_end >= 0.5).sum()) / max(1, int((eta_rel >= 0.5).sum())), 3),
        "new_growth_TIPS_before_after": [round(float(c8_rel[new_zone].mean()), 4), round(float(c8_end[new_zone].mean()), 4)],
        "new_growth_PS_before_after": [round(float(ps_rel[new_zone].mean()), 4), round(float(ps_end[new_zone].mean()), 4)],
        "max_mass_error": max(abs(float(r["mass_error"])) for r in rows),
    }
    return vinfo, stats


def export_five_family_shear() -> Tuple[dict, dict]:
    fam_specs = [
        ("shear_tips_toluene_m2", "TIPS-Pentacene / Toluene (m = 2, rp = 2.66, β = 0.753)"),
        ("shear_c8_cb_m2", "C8-BTBT / Chlorobenzene (m = 2, rp = 2.29, β = 0.680)"),
        ("shear_cspbbr3_dmso_m4", "CsPbBr₃ / Hot-DMSO (m = 4, rp = 1.16, β = 0.152)"),
        ("shear_mapbi3_dmfdmso_m4", "MAPbI₃ / 4:1 DMF:DMSO (m = 4, rp = 1.15, β = 0.138)"),
        ("shear_zno_2me_mea_m6", "ZnO Sol-Gel / 2-ME+MEA (m = 6, rp = 1.13, β = 0.120)"),
    ]
    readers = [Exo2DReader(RUNS_DIR / "groupD_shear" / k / "result.e") for k, _ in fam_specs]
    lx, ly = readers[0].lx, readers[0].ly

    fig, axes = plt.subplots(5, 1, figsize=(6.8, 8.6), dpi=125, layout="constrained")
    ims, lns = [], []
    for ax, (key, ttl), rdr in zip(axes, fam_specs, readers):
        p0 = pom_continuous_smooth(rdr.field("channel", 0), rdr.field("orientation_deg", 0), rdr.field("order", 0), 0.0, upsample=2)
        im = ax.imshow(p0, origin="lower", extent=[0, lx, 0, ly], cmap="gray", vmin=0, vmax=1, aspect="equal", interpolation="bicubic")
        ax.set_ylabel("y (μm)")
        ax.set_title(ttl, fontsize=8.8)
        ln = ax.axvline(10.0, color="#E13038", lw=1.3)
        ims.append(im)
        lns.append(ln)
    axes[-1].set_xlabel("Coating direction x (μm) [120 × 40 μm, Exact 3:1 Aspect, Δx = 0.40 μm]")
    sup = fig.suptitle("", fontsize=9.6, fontweight="bold")

    n_t = min(len(r.time) for r in readers)
    frames = []
    idxs = [0] * 2 + list(range(n_t)) + [n_t - 1] * 5
    for k in idxs:
        bx = 10.0 + 300.0 * float(readers[0].time[k])
        for im, ln, rdr in zip(ims, lns, readers):
            im.set_data(pom_continuous_smooth(rdr.field("channel", k), rdr.field("orientation_deg", k), rdr.field("order", k), 0.0, upsample=2))
            ln.set_xdata([min(lx, bx)] * 2)
            ln.set_visible(bx <= lx)
        sup.set_text(f"Cross-Symmetry (m = 2, 4, 6) Native 2026-10 3D Jeffery Shear Trial | t = {readers[0].time[k]:.2f} s")
        frames.append(fig_to_rgb(fig))
    plt.close(fig)
    vinfo = save_mp4_and_gif(frames, ANIM_DIR / "anim_w7_five_family_jeffery_shear_3to1", fps=10)

    stats = {}
    npz_bundle = {"lx": lx, "ly": ly}
    for (key, _), rdr in zip(fam_specs, readers):
        kf = len(rdr.time) - 1
        ch = rdr.field("channel", kf)
        ori = rdr.field("orientation_deg", kf)
        ord_f = rdr.field("order", kf)
        mask = ch > 0.5
        th = np.deg2rad(np.mod(ori[mask], 180.0)) if np.any(mask) else np.array([0.0])
        sx = float(np.cos(2.0 * th).mean()) if np.any(mask) else 0.0
        s2_mag = float(np.hypot(np.cos(2.0 * th).mean(), np.sin(2.0 * th).mean())) if np.any(mask) else 0.0
        rows = list(csv.DictReader(open(RUNS_DIR / "groupD_shear" / key / "result.csv", encoding="utf-8")))
        stats[key] = {
            "coverage": round(float(mask.mean()), 4),
            "nematic_Sx": round(sx, 4),
            "orientation_S2": round(s2_mag, 4),
            "accepted_embryos": int(float(rows[-1]["insertions"])),
            "max_mass_error": max(abs(float(r["mass_error"])) for r in rows),
        }
        npz_bundle[f"{key}_pom0"] = pom_continuous_smooth(ch, ori, ord_f, 0.0, upsample=3)
        npz_bundle[f"{key}_pom45"] = pom_continuous_smooth(ch, ori, ord_f, 45.0, upsample=3)
        rdr.close()
    np.savez_compressed(PROF_DIR / "five_family_shear.npz", **npz_bundle)
    return vinfo, stats


def main() -> None:
    ANIM_DIR.mkdir(parents=True, exist_ok=True)
    PROF_DIR.mkdir(parents=True, exist_ok=True)
    manifest = json.loads((HERE / "wide_expansion_run_manifest.json").read_text(encoding="utf-8"))

    print("1. Summarizing Group A (1.0 mm^2, 2.0 mm^2, 4.0 mm^2 Wide-Domain Two-Layer C8-BTBT:PS)...", flush=True)
    s_mm2, mm2_npz = {}, {}
    for nm, nch in [("c8_mm2_1x1mm", 16), ("c8_mm2_1x2mm", 16), ("c8_mm2_2x2mm", 12)]:
        st, mp = summarize_twolayer_case(RUNS_DIR / "groupA_mm2" / nm, border_um=40.0, discrete_nchan=nch, upsample=2)
        s_mm2[nm] = st
        for mk, mv in mp.items():
            mm2_npz[f"{nm}_{mk}"] = mv
    np.savez_compressed(PROF_DIR / "groupA_mm2_maps.npz", **mm2_npz)
    v_w1 = export_mm2_animation(RUNS_DIR / "groupA_mm2" / "c8_mm2_1x1mm", "anim_w1_c8_twolayer_1mm2", "Native MOOSE 1.0 mm² (1000×1000 μm, 1:1) C8-BTBT:PS Two-Layer", 16, 40.0, 300.0)
    v_w2 = export_mm2_animation(RUNS_DIR / "groupA_mm2" / "c8_mm2_2x2mm", "anim_w2_c8_twolayer_4mm2", "Native MOOSE 4.0 mm² (2000×2000 μm, 1:1) C8-BTBT:PS Two-Layer", 12, 40.0, 300.0)

    print("2. Summarizing Group B (Fine dx=0.50 um, Exact 2:3 200x300 um Multi-Seed & Process Window)...", flush=True)
    s_b, b_npz = {}, {}
    for nm in [
        "c8_200x300_seed1", "c8_200x300_seed2", "c8_200x300_seed3",
        "c8_200x300_U150_slow", "c8_200x300_U600_trans", "c8_200x300_U1000_fast",
        "c8_200x300_T25_cold", "c8_200x300_T55_hot", "c8_200x300_PS7_visc",
    ]:
        st, mp = summarize_twolayer_case(RUNS_DIR / "groupB_c8_200x300" / nm, border_um=20.0, discrete_nchan=None, upsample=3)
        s_b[nm] = st
        for mk, mv in mp.items():
            b_npz[f"{nm}_{mk}"] = mv
    np.savez_compressed(PROF_DIR / "groupB_c8_200x300_maps.npz", **b_npz)
    v_w3 = export_200x300_2to3_animation(RUNS_DIR / "groupB_c8_200x300" / "c8_200x300_seed1", "anim_w3_c8_fine_200x300_2to3", "C8-BTBT", 20.0, 300.0)

    # Multi-seed (n=3) aggregate stats
    seed_covs = [s_b[f"c8_200x300_seed{i}"]["coated_zone_coverage"] for i in (1, 2, 3)]
    seed_sxs = [s_b[f"c8_200x300_seed{i}"]["nematic_Sx"] for i in (1, 2, 3)]
    seed_s2s = [s_b[f"c8_200x300_seed{i}"]["orientation_S2"] for i in (1, 2, 3)]
    seed_ps = [s_b[f"c8_200x300_seed{i}"]["mean_bottom_PS_nm"] for i in (1, 2, 3)]
    multiseed_agg = {
        "n_seeds": 3,
        "coated_zone_coverage_mean_sd": [round(float(np.mean(seed_covs)), 4), round(float(np.std(seed_covs, ddof=1)), 4)],
        "nematic_Sx_mean_sd": [round(float(np.mean(seed_sxs)), 4), round(float(np.std(seed_sxs, ddof=1)), 4)],
        "orientation_S2_mean_sd": [round(float(np.mean(seed_s2s)), 4), round(float(np.std(seed_s2s, ddof=1)), 4)],
        "bottom_PS_nm_mean_sd": [round(float(np.mean(seed_ps)), 4), round(float(np.std(seed_ps, ddof=1)), 4)],
    }

    print("3. Summarizing Group C (TIPS-Pentacene : PS-192k / Toluene Native 2026-10 Generalization)...", flush=True)
    v_w4, s_tips_z = export_tips_ternary_z()
    v_w5, s_tips_seed = export_tips_single_seed()
    s_tips_xy, tips_npz = {}, {}
    for nm in ["tips_200x300_1layer_arrest", "tips_200x300_2layer_U180_slow", "tips_200x300_2layer_U320_opt", "tips_200x300_2layer_U1000_fast"]:
        st, mp = summarize_twolayer_case(RUNS_DIR / "groupC_tips" / nm, border_um=20.0, discrete_nchan=None, upsample=3)
        s_tips_xy[nm] = st
        for mk, mv in mp.items():
            tips_npz[f"{nm}_{mk}"] = mv
    st_tmm, mp_tmm = summarize_twolayer_case(RUNS_DIR / "groupC_tips" / "tips_mm2_1x1mm", border_um=40.0, discrete_nchan=16, upsample=2)
    s_tips_xy["tips_mm2_1x1mm"] = st_tmm
    for mk, mv in mp_tmm.items():
        tips_npz[f"tips_mm2_1x1mm_{mk}"] = mv
    np.savez_compressed(PROF_DIR / "groupC_tips_maps.npz", **tips_npz)
    v_w6 = export_200x300_2to3_animation(RUNS_DIR / "groupC_tips" / "tips_200x300_2layer_U320_opt", "anim_w6_tips_twolayer_200x300_2to3", "TIPS-Pentacene", 20.0, 320.0)

    print("4. Summarizing Group D (Five-Family Cross-Symmetry m=2,4,6 Fine-Grid 3D Jeffery Shear)...", flush=True)
    v_w7, s_shear = export_five_family_shear()

    anims = {"anim_w1": v_w1, "anim_w2": v_w2, "anim_w3": v_w3, "anim_w4": v_w4, "anim_w5": v_w5, "anim_w6": v_w6, "anim_w7": v_w7}
    tz_oh = s_tips_z["tips_z_md_OH_PS192k"]
    t_1l = s_tips_xy["tips_200x300_1layer_arrest"]
    t_2l = s_tips_xy["tips_200x300_2layer_U320_opt"]

    gates = {
        "sealed_moose_untouched": manifest["sealed_moose_post_audit"]["moose_repo_git_clean"],
        "all_7_animations_decoded_by_ffmpeg": all(v["decoded_ok"] for v in anims.values()),
        "c8_1_to_4_mm2_space_filling_twolayer_verified": (
            all(s_mm2[k]["coated_zone_coverage"] > 0.85 and s_mm2[k]["PS_bottom_partition_fraction"] > 0.95 for k in s_mm2)
        ),
        "c8_fine_200x300_multiseed_reproducible": (
            multiseed_agg["coated_zone_coverage_mean_sd"][0] > 0.85
            and multiseed_agg["bottom_PS_nm_mean_sd"][0] > 3.1
        ),
        "tips_pentacene_toluene_PS_bottom_TIPS_top_verified": (
            tz_oh["PS_norm_centroid_z_over_H"] < 0.20
            and tz_oh["TIPS_norm_centroid_z_over_H"] > 0.70
            and t_2l["coated_zone_coverage"] > t_1l["coated_zone_coverage"] + 0.30
            and t_2l["PS_bottom_partition_fraction"] > 0.95
        ),
        "cross_symmetry_organic_m2_shear_exceeds_inorganic_m4_m6": (
            min(s_shear["shear_tips_toluene_m2"]["nematic_Sx"], s_shear["shear_c8_cb_m2"]["nematic_Sx"])
            > max(
                s_shear["shear_cspbbr3_dmso_m4"]["nematic_Sx"],
                s_shear["shear_mapbi3_dmfdmso_m4"]["nematic_Sx"],
                s_shear["shear_zno_2me_mea_m6"]["nematic_Sx"],
            ) + 0.03
        ),
    }

    summary = {
        "suite": manifest["suite"],
        "zero_tuning_md_parameters": manifest["zero_tuning_md_parameters"],
        "sealed_moose_audit": manifest["sealed_moose_post_audit"],
        "animations": anims,
        "results": {
            "groupA_c8_millimeter_1_to_4_mm2": s_mm2,
            "groupB_c8_fine_200x300_multiseed_and_window": s_b,
            "groupB_multiseed_aggregate_n3": multiseed_agg,
            "groupC1_tips_ternary_z": s_tips_z,
            "groupC2_tips_single_seed": s_tips_seed,
            "groupC3_tips_twolayer_xy_and_1mm2": s_tips_xy,
            "groupD_five_family_jeffery_shear": s_shear,
        },
        "gate_checks": gates,
        "all_gates_passed": all(gates.values()),
    }
    (HERE / "wide_expansion_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    plt.close("all")
    gc.collect()
    print("\n=== ALL 7 EXPANSION ANIMATIONS & SUMMARY EXPORTED | all_gates_passed =", summary["all_gates_passed"], "===", flush=True)
    print(json.dumps(gates, indent=2), flush=True)


if __name__ == "__main__":
    main()
