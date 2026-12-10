#!/usr/bin/env python3
"""
Post-processor and Dynamic Animation Exporter (.gif & .mp4) for the 16 Native MOOSE
2026-10 Crystal-Growth Animation & Zero-Tuning MD PS-Bottom / C8-BTBT-Top Runs.

Reads native Exodus (`result.e`) and CSV (`result.csv`) outputs without modifying
or synthesizing any phase-field trajectory, exports 6 decoded MP4 + GIF animations,
saves compact `.npz` figure snapshots in `profiles/`, and writes `oct2026_summary.json`.
"""

from __future__ import annotations

import csv
import json
import os
import subprocess
import sys
from pathlib import Path
from typing import Dict, List, Tuple

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LogNorm
from PIL import Image
from scipy.io import netcdf_file

import shutil

sys.dont_write_bytecode = True
os.environ["PYTHONDONTWRITEBYTECODE"] = "1"
sys.path.insert(0, "/home/bm/opt/moose-coating/demos/long_grain_demo_20261013/exportdeps")
try:
    import imageio_ffmpeg
    FFMPEG_EXE = imageio_ffmpeg.get_ffmpeg_exe()
except Exception:
    FFMPEG_EXE = shutil.which("ffmpeg") or "ffmpeg"


HERE = Path(__file__).resolve().parent
RUNS_DIR = HERE / "runs"
ANIM_DIR = HERE / "animations"
PROF_DIR = HERE / "profiles"


class Exo2DReader:
    def __init__(self, exo_path: Path):
        self.fh = netcdf_file(str(exo_path), "r", mmap=False)
        conn = self.fh.variables["connect1"][:].copy() - 1
        x = self.fh.variables["coordx"][:].copy()
        y = self.fh.variables["coordy"][:].copy()
        cx = x[conn].mean(axis=1)
        cy = y[conn].mean(axis=1)
        self.perm = np.lexsort((cx, cy))
        self.x = np.unique(cx)
        self.y = np.unique(cy)
        self.lx = float(self.x[-1] + self.x[0])
        self.ly = float(self.y[-1] + self.y[0])
        self.names = [bytes(q).decode("utf-8", errors="ignore").strip("\x00 ").strip() for q in self.fh.variables["name_elem_var"][:].copy()]
        self.time = np.array(self.fh.variables["time_whole"][:].tolist(), dtype=np.float64)

    def field(self, name: str, k: int) -> np.ndarray:
        idx = self.names.index(name) + 1
        arr = np.array(self.fh.variables[f"vals_elem_var{idx}eb1"][k].tolist(), dtype=np.float64)
        return arr[self.perm].reshape(len(self.y), len(self.x))

    def close(self) -> None:
        self.fh.close()


def read_z_exo(exo_path: Path) -> Dict[str, np.ndarray]:
    with netcdf_file(str(exo_path), "r", mmap=False) as f:
        conn = f.variables["connect1"][:].copy() - 1
        ord_i = np.argsort(f.variables["coordx"][:].copy()[conn].mean(axis=1))
        names = [bytes(q).decode("utf-8", errors="ignore").strip("\x00 ").strip() for q in f.variables["name_elem_var"][:].copy()]
        out = {nm: f.variables[f"vals_elem_var{k+1}eb1"][:].copy()[:, ord_i] for k, nm in enumerate(names)}
        out["time"] = f.variables["time_whole"][:].copy()
        return out


def pom_8channel(channel: np.ndarray, polarizer_deg: float = 0.0) -> np.ndarray:
    ch = np.clip(np.rint(channel).astype(np.int16), 0, 8)
    theta = np.arange(8) * 22.5
    lut = np.r_[0.0, np.sin(np.deg2rad(2.0 * (theta - polarizer_deg))) ** 2]
    lut[np.isclose(lut, 0.0, atol=1e-14)] = 0.0
    lut[np.isclose(lut, 1.0, atol=1e-14)] = 1.0
    return lut[ch]


def pom_continuous(channel: np.ndarray, ori_deg: np.ndarray, polarizer_deg: float = 0.0) -> np.ndarray:
    ordered = channel > 0.5
    th = np.mod(ori_deg, 180.0)
    return np.where(ordered, np.sin(np.deg2rad(2.0 * (th - polarizer_deg))) ** 2, 0.0)


def save_mp4_and_gif(frames_rgb: List[np.ndarray], stem: Path, fps: int = 8) -> Dict[str, object]:
    stem.parent.mkdir(parents=True, exist_ok=True)
    mp4_p = Path(str(stem) + ".mp4")
    gif_p = Path(str(stem) + ".gif")

    h, w, _ = frames_rgb[0].shape
    h2 = h - (h % 2)
    w2 = w - (w % 2)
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
    raw_payload = b"".join(fr.tobytes() for fr in even_frames)
    _, err_b = proc.communicate(input=raw_payload)
    if proc.returncode != 0:
        raise RuntimeError(f"FFmpeg encode failed on {mp4_p}: {err_b.decode('utf-8', errors='ignore')}")

    chk = subprocess.run([FFMPEG_EXE, "-v", "error", "-i", str(mp4_p), "-f", "null", "-"], capture_output=True, text=True)
    if chk.returncode != 0:
        raise RuntimeError(f"FFmpeg decode check failed on {mp4_p}: {chk.stderr}")

    pil_frames = [Image.fromarray(fr).quantize(colors=192, method=Image.Quantize.MEDIANCUT) for fr in even_frames]
    pil_frames[0].save(
        gif_p,
        save_all=True,
        append_images=pil_frames[1:],
        duration=int(round(1000.0 / fps)),
        loop=0,
        optimize=True,
    )
    return {"mp4": mp4_p.name, "gif": gif_p.name, "frames": len(even_frames), "fps": fps, "decoded_ok": True}


def fig_to_rgb(fig: plt.Figure) -> np.ndarray:
    fig.canvas.draw()
    buf = np.asarray(fig.canvas.buffer_rgba())
    return buf[:, :, :3].copy()


def export_anim1_wide_ribbon() -> Tuple[dict, dict]:
    cdir = RUNS_DIR / "anim1_ribbon_500x500"
    rdr = Exo2DReader(cdir / "result.e")
    rows = list(csv.DictReader(open(cdir / "result.csv", encoding="utf-8")))

    fig, axes = plt.subplots(1, 2, figsize=(9.2, 4.6), dpi=130, layout="constrained")
    im0 = axes[0].imshow(pom_8channel(rdr.field("channel", 0), 0.0), origin="lower", extent=[0, rdr.lx, 0, rdr.ly], cmap="gray", vmin=0, vmax=1, interpolation="nearest")
    im45 = axes[1].imshow(pom_8channel(rdr.field("channel", 0), 45.0), origin="lower", extent=[0, rdr.lx, 0, rdr.ly], cmap="gray", vmin=0, vmax=1, interpolation="nearest")
    ln0 = axes[0].axvline(32.4, color="#E13038", lw=1.6)
    ln45 = axes[1].axvline(32.4, color="#E13038", lw=1.6)
    axes[0].set(title="Crossed-polarizer POM 0°/90° (P ∥ x, A ∥ y)", xlabel="Coating x (μm)", ylabel="Transverse y (μm)")
    axes[1].set(title="Diagonal POM 45°/135° (P ∥ 45°, A ∥ 135°)", xlabel="Coating x (μm)", ylabel="Transverse y (μm)")
    sup = fig.suptitle("", fontsize=10, fontweight="bold")

    frames = []
    idxs = [0] * 4 + list(range(len(rdr.time))) + [len(rdr.time) - 1] * 6
    for k in idxs:
        ch = rdr.field("channel", k)
        im0.set_data(pom_8channel(ch, 0.0))
        im45.set_data(pom_8channel(ch, 45.0))
        bx = 32.4 + 300.0 * float(rdr.time[k])
        for ln in (ln0, ln45):
            ln.set_xdata([min(rdr.lx, bx)] * 2)
            ln.set_visible(bx <= rdr.lx)
        cov = float((ch > 0.5).mean() * 100.0)
        sup.set_text(f"Native MOOSE 500 × 500 μm Competitive Ribbon Growth | t = {rdr.time[k]:.2f} s | Ordered = {cov:.1f}%")
        frames.append(fig_to_rgb(fig))
    plt.close(fig)

    kf = len(rdr.time) - 1
    ch_f = rdr.field("channel", kf)
    ord_f = rdr.field("order", kf)
    phi_f = rdr.field("phi", kf)
    h_nm_f = rdr.field("height_um", kf) * 1000.0
    counts = np.bincount(np.clip(np.rint(ch_f).astype(int), 0, 8).ravel(), minlength=9)[1:9]
    occ = max(1, int(counts.sum()))
    fracs = (counts / occ).tolist()

    np.savez_compressed(
        PROF_DIR / "anim1_ribbon_500x500_final.npz",
        channel=ch_f.astype(np.int16),
        pom_0deg=pom_8channel(ch_f, 0.0).astype(np.float32),
        pom_45deg=pom_8channel(ch_f, 45.0).astype(np.float32),
        order=ord_f.astype(np.float32),
        phi=phi_f.astype(np.float32),
        height_nm=h_nm_f.astype(np.float32),
        channel_fractions=np.array(fracs, dtype=np.float32),
        lx=rdr.lx,
        ly=rdr.ly,
    )
    rdr.close()
    vinfo = save_mp4_and_gif(frames, ANIM_DIR / "anim1_wide_ribbon_orientation", fps=10)
    stats = {
        "final_coverage": round(float((ch_f > 0.5).mean()), 4),
        "dominant_angle_deg": float(np.argmax(counts) * 22.5),
        "dominant_channel_fraction": round(float(max(fracs)), 4),
        "channel_fractions_0_to_157p5": [round(x, 4) for x in fracs],
        "max_mass_error": max(abs(float(r["mass_error"])) for r in rows),
    }
    return vinfo, stats


def export_anim2_single_seed() -> Tuple[dict, dict]:
    cdir = RUNS_DIR / "anim2_single_seed_ps_expulsion"
    rdr = Exo2DReader(cdir / "result.e")
    rows = list(csv.DictReader(open(cdir / "result.csv", encoding="utf-8")))
    ps_max = max(0.24, max(float(rdr.field("PS", k).max()) for k in range(len(rdr.time))))

    fig, axes = plt.subplots(1, 3, figsize=(10.2, 3.6), dpi=130, layout="constrained")
    specs = [("order", "Crystal order η", "Blues", 1.0), ("phi", "C8-BTBT volume fraction", "viridis", 1.0), ("PS", "PS-192k volume fraction", "magma", ps_max)]
    ims = []
    for ax, (key, ttl, cm, vm) in zip(axes, specs):
        im = ax.imshow(rdr.field(key, 0), origin="lower", extent=[0, rdr.lx, 0, rdr.ly], cmap=cm, vmin=0, vmax=vm)
        ax.set(title=ttl, xlabel="x (μm)", ylabel="y (μm)")
        fig.colorbar(im, ax=ax, shrink=0.82)
        ims.append((im, key))
    sup = fig.suptitle("", fontsize=9.5, fontweight="bold")

    frames = []
    for k in range(len(rdr.time)):
        t_v = float(rdr.time[k])
        stage = "Seed preparation (η held)" if t_v <= 0.4001 else f"Free growth (+{t_v - 0.4:.2f} s after release)"
        for im, key in ims:
            im.set_data(rdr.field(key, k))
        sup.set_text(f"Native MOOSE Single Seed (MD D_PS/D_C8 = 0.0322) | t = {t_v:.3f} s | {stage}")
        frames.append(fig_to_rgb(fig))
    plt.close(fig)

    k_rel = int(np.argmin(np.abs(rdr.time - 0.40)))
    k_end = len(rdr.time) - 1
    eta_rel = rdr.field("order", k_rel)
    eta_end = rdr.field("order", k_end)
    dx_dy = (rdr.lx / len(rdr.x)) * (rdr.ly / len(rdr.y))
    area_rel = float((eta_rel >= 0.8).sum() * dx_dy)
    area_end = float((eta_end >= 0.8).sum() * dx_dy)
    new_growth = (eta_rel <= 0.2) & (eta_end >= 0.8)
    c8_rel_ng = float(rdr.field("phi", k_rel)[new_growth].mean()) if np.any(new_growth) else 0.0
    c8_end_ng = float(rdr.field("phi", k_end)[new_growth].mean()) if np.any(new_growth) else 0.0
    ps_rel_ng = float(rdr.field("PS", k_rel)[new_growth].mean()) if np.any(new_growth) else 0.0
    ps_end_ng = float(rdr.field("PS", k_end)[new_growth].mean()) if np.any(new_growth) else 0.0

    np.savez_compressed(
        PROF_DIR / "anim2_single_seed_snapshots.npz",
        eta_init=rdr.field("order", 0).astype(np.float32),
        eta_rel=eta_rel.astype(np.float32),
        eta_end=eta_end.astype(np.float32),
        c8_rel=rdr.field("phi", k_rel).astype(np.float32),
        c8_end=rdr.field("phi", k_end).astype(np.float32),
        ps_rel=rdr.field("PS", k_rel).astype(np.float32),
        ps_end=rdr.field("PS", k_end).astype(np.float32),
        lx=rdr.lx,
        ly=rdr.ly,
    )
    rdr.close()
    vinfo = save_mp4_and_gif(frames, ANIM_DIR / "anim2_single_seed_ps_expulsion", fps=10)
    stats = {
        "ordered_area_release_um2": round(area_rel, 2),
        "ordered_area_final_um2": round(area_end, 2),
        "area_growth_ratio": round(area_end / max(area_rel, 1e-6), 3),
        "new_growth_C8_frac_before_after": [round(c8_rel_ng, 4), round(c8_end_ng, 4)],
        "new_growth_PS_frac_before_after": [round(ps_rel_ng, 4), round(ps_end_ng, 4)],
        "max_mass_error": max(max(abs(float(r["mass_error"])), abs(float(r["PS_mass_error"]))) for r in rows),
    }
    return vinfo, stats


def export_anim3_ternary_gap10() -> Tuple[dict, dict]:
    cdir = RUNS_DIR / "anim3_ternary_gap10_400x30"
    rdr = Exo2DReader(cdir / "result.e")
    rows = list(csv.DictReader(open(cdir / "result.csv", encoding="utf-8")))

    fig, axes = plt.subplots(4, 1, figsize=(9.6, 4.8), dpi=130, layout="constrained")
    h0_nm = rdr.field("height_um", 0) * 1000.0
    im_eta = axes[0].imshow(rdr.field("order", 0), origin="lower", extent=[0, rdr.lx, 0, rdr.ly], cmap="Blues", vmin=0, vmax=1, aspect="equal")
    im_c8 = axes[1].imshow(rdr.field("phi", 0), origin="lower", extent=[0, rdr.lx, 0, rdr.ly], cmap="viridis", vmin=0, vmax=1, aspect="equal")
    im_ps = axes[2].imshow(rdr.field("PS", 0), origin="lower", extent=[0, rdr.lx, 0, rdr.ly], cmap="magma", vmin=0, vmax=0.45, aspect="equal")
    im_h = axes[3].imshow(h0_nm, origin="lower", extent=[0, rdr.lx, 0, rdr.ly], cmap="inferno", norm=LogNorm(10.0, 1400.0), aspect="equal")
    ttls = ["Crystal order η (1-layer ternary: lateral PS arrest)", "Total C8-BTBT volume fraction", "Depth-averaged PS volume fraction (no Z split)", "Film thickness (nm)"]
    lns = []
    for ax, im, ttl in zip(axes, [im_eta, im_c8, im_ps, im_h], ttls):
        ax.set_ylabel("y (μm)"); ax.set_title(ttl, fontsize=9.0)
        lns.append(ax.axvline(32.4, color="#E13038", lw=1.4))
        fig.colorbar(im, ax=ax, fraction=0.015, pad=0.01)
    axes[-1].set_xlabel("Coating direction x (μm)")
    sup = fig.suptitle("", fontsize=9.5, fontweight="bold")

    frames = []
    for k in range(len(rdr.time)):
        im_eta.set_data(rdr.field("order", k))
        im_c8.set_data(rdr.field("phi", k))
        im_ps.set_data(rdr.field("PS", k))
        im_h.set_data(rdr.field("height_um", k) * 1000.0)
        bx = float(rdr.field("border_um", k)[0, 0])
        for ln in lns:
            ln.set_xdata([min(rdr.lx, bx)] * 2)
            ln.set_visible(bx <= rdr.lx)
        sup.set_text(f"Native MOOSE 1-Layer Ternary Trial (10 μm gap, no Z split) | t = {rdr.time[k]:.2f} s | Gate x = {bx:.0f} μm")
        frames.append(fig_to_rgb(fig))
    plt.close(fig)

    kf = len(rdr.time) - 1
    np.savez_compressed(
        PROF_DIR / "anim3_ternary_gap10_final.npz",
        order=rdr.field("order", kf).astype(np.float32),
        phi=rdr.field("phi", kf).astype(np.float32),
        PS=rdr.field("PS", kf).astype(np.float32),
        height_nm=(rdr.field("height_um", kf) * 1000.0).astype(np.float32),
        lx=rdr.lx,
        ly=rdr.ly,
    )
    rdr.close()
    vinfo = save_mp4_and_gif(frames, ANIM_DIR / "anim3_one_layer_ternary_gap10", fps=10)
    stats = {
        "final_coverage": round(float(rows[-1]["coverage"]), 4),
        "final_mean_height_nm": round(float(rows[-1]["mean_height_um"]) * 1000.0, 3),
        "accepted_embryos": int(float(rows[-1]["insertions"])),
        "max_mass_error": max(max(abs(float(r["mass_error"])), abs(float(r["PS_mass_error"]))) for r in rows),
    }
    return vinfo, stats


def export_anim4_jeffery_shear() -> Tuple[dict, dict]:
    cases = [
        ("brownian_baseline", "Brownian baseline (flow coupling = 0)"),
        ("md_flow_Dr61p6", "Zero-tuning MD Jeffery Flow + Brownian (rp = 2.29, Dr = 61.6 /s)"),
        ("md_flow_Dr1p0", "Slow-rotation Jeffery limit (rp = 2.29, Dr = 1.0 /s)"),
    ]
    readers = [(tag, lbl, Exo2DReader(RUNS_DIR / "anim4_shear" / tag / "result.e")) for tag, lbl in cases]
    n_f = min(len(r.time) for _, _, r in readers)
    lx, ly = readers[0][2].lx, readers[0][2].ly

    fig, axes = plt.subplots(3, 1, figsize=(7.6, 5.6), dpi=130, layout="constrained")
    ims = []
    for ax, (tag, lbl, rdr) in zip(axes, readers):
        p0 = pom_continuous(rdr.field("channel", 0), rdr.field("orientation_deg", 0), 0.0)
        im = ax.imshow(p0, origin="lower", extent=[0, lx, 0, ly], cmap="gray", vmin=0, vmax=1, aspect="equal", interpolation="nearest")
        ax.set(title=lbl, ylabel="y (μm)")
        ims.append((im, rdr))
    axes[-1].set_xlabel("Coating direction x (μm)")
    sup = fig.suptitle("", fontsize=9.5, fontweight="bold")

    frames = []
    for k in range(n_f):
        for im, rdr in ims:
            im.set_data(pom_continuous(rdr.field("channel", k), rdr.field("orientation_deg", k), 0.0))
        sup.set_text(f"Native MOOSE 3D Jeffery Precursor Shear-Orientation Trial | t = {readers[0][2].time[k]:.2f} s")
        frames.append(fig_to_rgb(fig))
    plt.close(fig)

    snap_dict = {"lx": lx, "ly": ly}
    stats = {}
    for tag, _, rdr in readers:
        kf = len(rdr.time) - 1
        ch = rdr.field("channel", kf)
        ori = rdr.field("orientation_deg", kf)
        pom0 = pom_continuous(ch, ori, 0.0)
        snap_dict[f"{tag}_pom0"] = pom0.astype(np.float32)
        snap_dict[f"{tag}_ori"] = ori.astype(np.float32)
        snap_dict[f"{tag}_ch"] = ch.astype(np.int16)
        ord_m = ch > 0.5
        sx = float(np.cos(np.deg2rad(2.0 * ori[ord_m])).mean()) if np.any(ord_m) else 0.0
        stats[tag] = {"coverage": round(float(ord_m.mean()), 4), "nematic_Sx": round(sx, 4)}
        rdr.close()
    np.savez_compressed(PROF_DIR / "anim4_jeffery_shear_final.npz", **snap_dict)
    vinfo = save_mp4_and_gif(frames, ANIM_DIR / "anim4_jeffery_shear_30x100", fps=10)
    return vinfo, stats


def export_anim5_ternary_z() -> Tuple[dict, dict]:
    z_cases = ["z_md_OH_PS192k", "z_md_Me_PS192k", "z_neutral_control", "z_md_OH_PS5_inverted"]
    z_data = {zc: read_z_exo(RUNS_DIR / "ternary_z" / zc / "result.e") for zc in z_cases}

    oh = z_data["z_md_OH_PS192k"]
    ts = oh["time"]
    hs = oh["height_nm"][:, 0]

    fig, axes = plt.subplots(2, 2, figsize=(8.8, 6.2), dpi=130, layout="constrained")
    ln_c8, = axes[0, 0].plot([], [], color="#2B5C8F", lw=2.0)
    ln_ps, = axes[0, 1].plot([], [], color="#C85A32", lw=2.0)
    ln_cb, = axes[1, 0].plot([], [], color="#2F7B68", lw=2.0)
    axes[1, 1].plot(ts, hs, color="#1F2328", lw=1.8, label="Wet height H(t)")
    ln_t = axes[1, 1].axvline(0.0, color="#C85A32", lw=1.4)
    axes[1, 1].set(xlim=(0, float(ts[-1])), ylim=(0, float(hs[0]) * 1.05), xlabel="Time t (s)", ylabel="Film height H (nm)", title="Moving air surface; SiO₂ substrate Z = 0")

    frames = []
    for k in range(len(ts)):
        z_k = oh["physical_z_nm"][k]
        h_k = float(hs[k])
        ln_c8.set_data(oh["C8"][k], z_k)
        ln_ps.set_data(oh["PS"][k], z_k)
        ln_cb.set_data(oh["CB"][k], z_k)
        ln_t.set_xdata([float(ts[k])] * 2)
        for ax_p, nm in ((axes[0, 0], "C8-BTBT (enriches at TOP air surface)"), (axes[0, 1], "PS-192k (settles to BOTTOM SiO₂ Z=0)"), (axes[1, 0], "Chlorobenzene solvent")):
            ax_p.set_xlim(0.0, 1.0)
            ax_p.set_ylim(0.0, max(h_k * 1.03, 15.0))
            ax_p.set_xlabel("Volume fraction")
            ax_p.set_ylabel("Physical height Z (nm)")
            ax_p.set_title(f"{nm} | H = {h_k:.1f} nm", fontsize=8.5)
        fig.suptitle(f"Native MOOSE TernaryZ + Zero-Tuning MD (w = +1.97 kBT) | t = {ts[k]:.3f} s | PS Bottom / C8-BTBT Top", fontsize=9.5, fontweight="bold")
        frames.append(fig_to_rgb(fig))
    plt.close(fig)

    save_npz_d = {}
    stats = {}
    for zc, zd in z_data.items():
        save_npz_d[f"{zc}_time"] = zd["time"].astype(np.float32)
        save_npz_d[f"{zc}_z_nm"] = zd["physical_z_nm"].astype(np.float32)
        save_npz_d[f"{zc}_C8"] = zd["C8"].astype(np.float32)
        save_npz_d[f"{zc}_PS"] = zd["PS"].astype(np.float32)
        save_npz_d[f"{zc}_CB"] = zd["CB"].astype(np.float32)
        save_npz_d[f"{zc}_H_nm"] = zd["height_nm"][:, 0].astype(np.float32)
        zf = zd["physical_z_nm"][-1]
        c8f = zd["C8"][-1]
        psf = zd["PS"][-1]
        hf = float(zd["height_nm"][-1, 0])
        z_ps_c = float((zf * psf).sum() / max(psf.sum(), 1e-12))
        z_c8_c = float((zf * c8f).sum() / max(c8f.sum(), 1e-12))
        stats[zc] = {
            "final_H_nm": round(hf, 3),
            "bottom_z0_PS": round(float(psf[0]), 4),
            "bottom_z0_C8": round(float(c8f[0]), 4),
            "top_zH_PS": round(float(psf[-1]), 4),
            "top_zH_C8": round(float(c8f[-1]), 4),
            "PS_centroid_nm": round(z_ps_c, 3),
            "C8_centroid_nm": round(z_c8_c, 3),
            "PS_norm_centroid_z_over_H": round(z_ps_c / hf, 4),
            "C8_norm_centroid_z_over_H": round(z_c8_c / hf, 4),
        }
    np.savez_compressed(PROF_DIR / "ternary_z_all_cases.npz", **save_npz_d)
    vinfo = save_mp4_and_gif(frames, ANIM_DIR / "anim5_ternary_z_ps_bottom_c8_top", fps=10)
    return vinfo, stats


def compute_front_and_elimination(rdr: Exo2DReader, speed_um_s: float, border0_um: float) -> dict:
    ts = []
    gates = []
    fronts = []
    for k, t_v in enumerate(rdr.time):
        ch = rdr.field("channel", k)
        tips_idx = np.max(np.where(ch > 0.5, np.arange(len(rdr.x))[None, :] + 1, 0), axis=1)
        med_tip_um = float(np.median(tips_idx)) * (rdr.lx / len(rdr.x))
        ts.append(float(t_v))
        gates.append(border0_um + speed_um_s * float(t_v))
        fronts.append(med_tip_um)

    # Surviving unique grain runs per mm of transverse width along x
    ch_f = np.rint(rdr.field("channel", len(rdr.time) - 1)).astype(int)
    ori_f = rdr.field("orientation_deg", len(rdr.time) - 1) if "orientation_deg" in rdr.names else ch_f.astype(float) * 22.5
    x_probes = [15.0, 30.0, 50.0, 80.0, 120.0, 180.0, 250.0]
    runs_per_mm = []
    for xp in x_probes:
        ix = min(len(rdr.x) - 1, max(0, int(round(xp / (rdr.lx / len(rdr.x))))))
        col_ch = ch_f[:, ix]
        col_or = np.rint(ori_f[:, ix] * 10.0).astype(int)
        # Count contiguous distinct crystal grain runs across y
        n_runs = 0
        prev = -999999
        for c_v, o_v in zip(col_ch, col_or):
            if c_v > 0:
                sig = c_v * 100000 + o_v
                if sig != prev:
                    n_runs += 1
                    prev = sig
            else:
                prev = -999999
        runs_per_mm.append(round(n_runs / (rdr.ly / 1000.0), 2))

    return {"time_s": ts, "gate_um": gates, "front_um": fronts, "x_probes_um": x_probes, "grains_per_mm_width": runs_per_mm}


def export_anim6_and_two_layer_suite() -> Tuple[dict, dict]:
    tl_cases = [
        "tl_A0_PS0_noflow",
        "tl_A2_PS0_MDflow",
        "tl_B_PS3_one_layer",
        "tl_B2_PS3_MD_twolayer",
        "tl_B2_U1000_fast",
        "tl_C2_PS7_high_visc",
    ]
    stats = {}
    npz_bundle = {}

    for tc in tl_cases:
        cdir = RUNS_DIR / "two_layer" / tc
        rdr = Exo2DReader(cdir / "result.e")
        rows = list(csv.DictReader(open(cdir / "result.csv", encoding="utf-8")))
        params = json.loads((cdir / "parameters.json").read_text(encoding="utf-8"))
        kf = len(rdr.time) - 1

        ch = rdr.field("channel", kf)
        ori = rdr.field("orientation_deg", kf)
        h_um = rdr.field("height_um", kf)
        phi_c8 = rdr.field("phi", kf)
        phi_ps = rdr.field("PS", kf)

        pom0 = pom_continuous(ch, ori, 0.0)
        pom45 = pom_continuous(ch, ori, 45.0)
        tot_ps_nm = phi_ps * h_um * 1000.0
        tot_c8_nm = phi_c8 * h_um * 1000.0

        has_2l = "bottom_PS" in rdr.names
        if has_2l:
            bot_h_um = rdr.field("bottom_thickness_um", kf)
            bot_ps_nm = rdr.field("bottom_PS", kf) * bot_h_um * 1000.0
            top_c8_nm = rdr.field("top_C8", kf) * np.maximum(h_um - bot_h_um, 0.0) * 1000.0
            top_ps_frac = rdr.field("top_PS", kf)
        else:
            bot_ps_nm = np.zeros_like(tot_ps_nm)
            top_c8_nm = tot_c8_nm
            top_ps_frac = phi_ps

        ord_mask = ch > 0.5
        cov = float(ord_mask.mean())
        sx = float(np.cos(np.deg2rad(2.0 * ori[ord_mask])).mean()) if np.any(ord_mask) else 0.0
        s2_mag = float(np.abs(np.mean(np.exp(2j * np.deg2rad(ori[ord_mask]))))) if np.any(ord_mask) else 0.0
        ps_sub_frac = float(bot_ps_nm[ord_mask].sum() / max(tot_ps_nm[ord_mask].sum(), 1e-12)) if (has_2l and np.any(ord_mask) and tot_ps_nm.max() > 1e-9) else 0.0

        fp = compute_front_and_elimination(rdr, float(params["speed"]), float(params["border"]))

        npz_bundle[f"{tc}_pom0"] = pom0.astype(np.float32)
        npz_bundle[f"{tc}_pom45"] = pom45.astype(np.float32)
        npz_bundle[f"{tc}_tot_ps_nm"] = tot_ps_nm.astype(np.float32)
        npz_bundle[f"{tc}_bot_ps_nm"] = bot_ps_nm.astype(np.float32)
        npz_bundle[f"{tc}_top_c8_nm"] = top_c8_nm.astype(np.float32)
        npz_bundle[f"{tc}_ori_deg"] = ori.astype(np.float32)
        npz_bundle[f"{tc}_channel"] = ch.astype(np.int16)
        npz_bundle["lx"] = rdr.lx
        npz_bundle["ly"] = rdr.ly

        stats[tc] = {
            "coverage": round(cov, 4),
            "coated_zone_coverage": round(float(ord_mask[:, rdr.x >= 28.0].mean()), 4),
            "nematic_Sx": round(sx, 4),
            "orientation_S2": round(s2_mag, 4),
            "accepted_embryos": int(float(rows[-1]["insertions"])),
            "mean_total_C8_nm": round(float(tot_c8_nm.mean()), 3),
            "mean_total_PS_nm": round(float(tot_ps_nm.mean()), 3),
            "mean_bottom_substrate_PS_nm": round(float(bot_ps_nm.mean()), 3) if has_2l else None,
            "bottom_PS_under_crystals_nm": round(float(bot_ps_nm[ord_mask].mean()), 3) if (has_2l and np.any(ord_mask)) else None,
            "top_C8_in_crystals_nm": round(float(top_c8_nm[ord_mask].mean()), 3) if np.any(ord_mask) else None,
            "PS_fraction_partitioned_to_bottom_substrate": round(ps_sub_frac, 5) if has_2l else None,
            "air_side_median_PS_frac_under_crystals": round(float(np.median(top_ps_frac[ord_mask])), 6) if (has_2l and np.any(ord_mask)) else None,
            "max_mass_error": max(abs(float(r["mass_error"])) for r in rows),
            "max_PS_mass_error": max(abs(float(r["PS_mass_error"])) for r in rows),
            "partition_unconverged": int(float(rows[-1].get("partition_unconverged", 0))),
            "front_and_elimination": fp,
        }

        # Render Anim 6 from the flagship MD two-layer run `tl_B2_PS3_MD_twolayer`
        if tc == "tl_B2_PS3_MD_twolayer":
            fig, axes = plt.subplots(3, 1, figsize=(6.8, 7.1), dpi=130, layout="constrained")
            im_p0 = axes[0].imshow(pom_continuous(rdr.field("channel", 0), rdr.field("orientation_deg", 0), 0.0), origin="lower", extent=[0, rdr.lx, 0, rdr.ly], cmap="gray", vmin=0, vmax=1, aspect="equal", interpolation="nearest")
            im_c8 = axes[1].imshow(rdr.field("top_C8", 0) * np.maximum(rdr.field("height_um", 0) - rdr.field("bottom_thickness_um", 0), 0.0) * 1000.0, origin="lower", extent=[0, rdr.lx, 0, rdr.ly], cmap="viridis", vmin=0, vmax=16.0, aspect="equal")
            im_ps = axes[2].imshow(rdr.field("bottom_PS", 0) * rdr.field("bottom_thickness_um", 0) * 1000.0, origin="lower", extent=[0, rdr.lx, 0, rdr.ly], cmap="Purples", vmin=0, vmax=8.0, aspect="equal")
            axes[0].set_ylabel("y (μm)"); axes[0].set_title("POM 0°/90° (P ∥ x, A ∥ y) — Top (001) C8-BTBT ribbons", fontsize=9.0)
            axes[1].set_ylabel("y (μm)"); axes[1].set_title("Top air-side C8-BTBT thickness (nm) [C8-BTBT on TOP]", fontsize=9.0)
            axes[2].set(xlabel="Coating direction x (μm)", ylabel="y (μm)"); axes[2].set_title("Bottom SiO₂-side PS thickness (nm) ≈ C8-washed [PS on BOTTOM]", fontsize=9.0)
            for ax, im in zip(axes, [im_p0, im_c8, im_ps]):
                fig.colorbar(im, ax=ax, shrink=0.86, pad=0.015)
            lns = [ax.axvline(28.0, color="#E13038", lw=1.4) for ax in axes]
            sup = fig.suptitle("", fontsize=9.5, fontweight="bold")

            frames = []
            idxs = [0] * 3 + list(range(len(rdr.time))) + [len(rdr.time) - 1] * 6
            for k in idxs:
                chk = rdr.field("channel", k)
                ork = rdr.field("orientation_deg", k)
                hk = rdr.field("height_um", k)
                bhk = rdr.field("bottom_thickness_um", k)
                im_p0.set_data(pom_continuous(chk, ork, 0.0))
                im_c8.set_data(rdr.field("top_C8", k) * np.maximum(hk - bhk, 0.0) * 1000.0)
                im_ps.set_data(rdr.field("bottom_PS", k) * bhk * 1000.0)
                bx = 28.0 + 300.0 * float(rdr.time[k])
                for ln in lns:
                    ln.set_xdata([min(rdr.lx, bx)] * 2)
                    ln.set_visible(bx <= rdr.lx)
                sup.set_text(f"Native MOOSE Two-Layer MD PS-Bottom / C8-Top Growth | t = {rdr.time[k]:.2f} s | Ordered = {(chk>0.5).mean()*100:.1f}%")
                frames.append(fig_to_rgb(fig))
            plt.close(fig)
            vinfo6 = save_mp4_and_gif(frames, ANIM_DIR / "anim6_two_layer_ps_bottom_c8_top_ribbons", fps=10)

        rdr.close()

    np.savez_compressed(PROF_DIR / "two_layer_all_cases.npz", **npz_bundle)
    return vinfo6, stats


def main() -> None:
    ANIM_DIR.mkdir(parents=True, exist_ok=True)
    PROF_DIR.mkdir(parents=True, exist_ok=True)
    manifest = json.loads((HERE / "oct2026_run_manifest.json").read_text(encoding="utf-8"))

    print("Exporting Animation 1 (Wide-domain 500x500 um competitive ribbon POM)...", flush=True)
    v1, s1 = export_anim1_wide_ribbon()
    print("Exporting Animation 2 (Single-seed C8 uptake & PS expulsion)...", flush=True)
    v2, s2 = export_anim2_single_seed()
    print("Exporting Animation 3 (1-layer ternary gap=10 um arrest control)...", flush=True)
    v3, s3 = export_anim3_ternary_gap10()
    print("Exporting Animation 4 (3D Jeffery precursor shear orientation)...", flush=True)
    v4, s4 = export_anim4_jeffery_shear()
    print("Exporting Animation 5 (1D Moving-Z TernaryZ PS-bottom / C8-top)...", flush=True)
    v5, s5 = export_anim5_ternary_z()
    print("Exporting Animation 6 & Two-Layer XY PS-bottom / C8-top suite...", flush=True)
    v6, s6 = export_anim6_and_two_layer_suite()

    z_oh = s5["z_md_OH_PS192k"]
    z_ps5 = s5["z_md_OH_PS5_inverted"]
    tl_1l = s6["tl_B_PS3_one_layer"]
    tl_2l = s6["tl_B2_PS3_MD_twolayer"]

    gates = {
        "sealed_moose_untouched": manifest["sealed_moose_post_audit"]["moose_repo_git_clean"],
        "all_6_animations_decoded_by_ffmpeg": all(v["decoded_ok"] for v in (v1, v2, v3, v4, v5, v6)),
        "anim1_space_filling_ribbons_gt_90pct": s1["final_coverage"] > 0.90,
        "anim2_single_seed_C8_uptake_and_PS_expulsion": (
            s2["area_growth_ratio"] > 2.5
            and s2["new_growth_C8_frac_before_after"][1] > 0.75
            and s2["new_growth_PS_frac_before_after"][1] < 0.5 * s2["new_growth_PS_frac_before_after"][0]
        ),
        "ternary_z_PS_bottom_C8_top_verified": (
            z_oh["PS_norm_centroid_z_over_H"] < 0.15
            and z_oh["C8_norm_centroid_z_over_H"] > 0.70
            and z_oh["bottom_z0_PS"] > 0.45
            and z_oh["top_zH_C8"] > 0.70
            and z_ps5["PS_norm_centroid_z_over_H"] > z_ps5["C8_norm_centroid_z_over_H"]
        ),
        "two_layer_PS_bottom_unlocks_space_filling_C8_top_ribbons": (
            tl_2l["coated_zone_coverage"] > 0.87 and tl_2l["coverage"] > 0.85
            and tl_2l["coverage"] > tl_1l["coverage"] + 0.25
            and tl_2l["PS_fraction_partitioned_to_bottom_substrate"] > 0.95
            and 3.1 <= tl_2l["mean_bottom_substrate_PS_nm"] <= 3.8
        ),
    }

    summary = {
        "suite": manifest["suite"],
        "zero_tuning_md_parameters": manifest["zero_tuning_md_parameters"],
        "sealed_moose_audit": manifest["sealed_moose_post_audit"],
        "animations": {"anim1": v1, "anim2": v2, "anim3": v3, "anim4": v4, "anim5": v5, "anim6": v6},
        "results": {
            "anim1_wide_ribbon_500x500": s1,
            "anim2_single_seed_ps_expulsion": s2,
            "anim3_one_layer_ternary_gap10": s3,
            "anim4_jeffery_shear_30x100": s4,
            "partB1_ternary_z_moving_domain": s5,
            "partB2_two_layer_xy_partition": s6,
        },
        "gate_checks": gates,
        "all_gates_passed": all(gates.values()),
    }
    (HERE / "oct2026_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print("\n=== ALL 6 ANIMATIONS & SUMMARY EXPORTED | all_gates_passed =", summary["all_gates_passed"], "===", flush=True)
    print("Gate Checks:", json.dumps(gates, indent=2), flush=True)


if __name__ == "__main__":
    import gc
    main()
    plt.close("all")
    gc.collect()
