#!/usr/bin/env python3
"""
Continuous Diffuse-Interface Stokes Birefringence Tensor & True-Aspect Spatial Renderer.

Eliminates the binary `maximum >= 0.8` pixel-staircase ("锯齿状") artifact in CoatingFV
Exodus outputs by reconstructing the continuous phase-field Stokes dielectric tensor
  (Q1, Q2) = p(eta) * (cos(2*theta), sin(2*theta)),   p(eta) = eta^3 (10 - 15*eta + 6*eta^2)
on a variation-diminishing sub-cell grid with coherent inter-grain diffuse extinction,
and enforces true physical `Lx : Ly` proportions (`aspect="equal"`) on every 2D spatial map.
"""

from __future__ import annotations

import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
import numpy as np
from scipy.ndimage import distance_transform_edt, gaussian_filter, zoom


def phase_field_weight(order: np.ndarray) -> np.ndarray:
    e = np.clip(np.asarray(order, dtype=np.float64), 0.0, 1.0)
    return e * e * e * (10.0 - 15.0 * e + 6.0 * e * e)


def _upsample_vd(arr: np.ndarray, upsample: int = 4, sigma_cells: float = 0.42, periodic_y: bool = True) -> np.ndarray:
    """Variation-diminishing sub-cell reconstruction (monotone, zero Gibbs ringing)."""
    a = np.asarray(arr, dtype=np.float64)
    if upsample <= 1:
        return a
    up = zoom(a, upsample, order=1, mode="grid-wrap" if periodic_y else "nearest")
    if sigma_cells > 0.0:
        modes = ("wrap", "nearest") if periodic_y else ("nearest", "nearest")
        up = gaussian_filter(up, sigma=sigma_cells * upsample, mode=modes)
    return up


def pom_8channel_smooth(
    channel: np.ndarray,
    order: np.ndarray | None = None,
    polarizer_deg: float = 0.0,
    n_channels: int = 8,
    upsample: int = 3,
    periodic_y: bool = True,
) -> np.ndarray:
    """Smooth anti-aliased crossed-polarizer POM for discrete N-channel runs."""
    ch = np.clip(np.rint(channel).astype(np.int32), 0, n_channels)
    angles_deg = np.linspace(0.0, 180.0, n_channels, endpoint=False)
    has_grain = ch > 0
    if not np.any(has_grain):
        h, w = ch.shape
        return np.zeros((h * max(1, upsample), w * max(1, upsample)), dtype=np.float32)

    _, idx = distance_transform_edt(~has_grain, return_indices=True)
    ch_fill = ch[tuple(idx)]
    theta_fill = angles_deg[np.clip(ch_fill - 1, 0, n_channels - 1)]

    if order is not None:
        p = phase_field_weight(order)
    else:
        p = has_grain.astype(np.float64)

    return _stokes_malus_from_filled(ch_fill, theta_fill, p, polarizer_deg, upsample, periodic_y)


def pom_continuous_smooth(
    channel: np.ndarray,
    ori_deg: np.ndarray,
    order: np.ndarray | None = None,
    polarizer_deg: float = 0.0,
    upsample: int = 4,
    periodic_y: bool = True,
) -> np.ndarray:
    """Smooth anti-aliased crossed-polarizer POM for continuous-grain runs."""
    ch = np.rint(channel).astype(np.int32)
    has_grain = (ch > 0) & (ori_deg >= 0.0)
    if not np.any(has_grain):
        h, w = ch.shape
        return np.zeros((h * max(1, upsample), w * max(1, upsample)), dtype=np.float32)

    _, idx = distance_transform_edt(~has_grain, return_indices=True)
    ch_fill = ch[tuple(idx)]
    theta_fill = np.mod(ori_deg[tuple(idx)], 180.0)

    if order is not None:
        p = phase_field_weight(order)
    else:
        p = has_grain.astype(np.float64)

    return _stokes_malus_from_filled(ch_fill, theta_fill, p, polarizer_deg, upsample, periodic_y)


def _stokes_malus_from_filled(
    ch_fill: np.ndarray,
    theta_fill_deg: np.ndarray,
    p_weight: np.ndarray,
    polarizer_deg: float,
    upsample: int,
    periodic_y: bool,
) -> np.ndarray:
    psi = np.deg2rad(2.0 * theta_fill_deg)
    q1 = p_weight * np.cos(psi)
    q2 = p_weight * np.sin(psi)

    # Golden-angle grain-ID phase vector resolves clean sub-pixel dark grain boundaries
    # even between slightly misoriented sibling ribbons, with zero staircase teeth.
    phi_g = np.mod(ch_fill.astype(np.float64) * 2.399963229728653, 2.0 * np.pi)
    z1 = p_weight * np.cos(phi_g)
    z2 = p_weight * np.sin(phi_g)

    Q1 = _upsample_vd(q1, upsample=upsample, sigma_cells=0.42, periodic_y=periodic_y)
    Q2 = _upsample_vd(q2, upsample=upsample, sigma_cells=0.42, periodic_y=periodic_y)
    Z1 = _upsample_vd(z1, upsample=upsample, sigma_cells=0.42, periodic_y=periodic_y)
    Z2 = _upsample_vd(z2, upsample=upsample, sigma_cells=0.42, periodic_y=periodic_y)
    P_up = np.maximum(_upsample_vd(p_weight, upsample=upsample, sigma_cells=0.42, periodic_y=periodic_y), 1e-8)

    alpha2 = np.deg2rad(2.0 * polarizer_deg)
    malus = (-Q1 * np.sin(alpha2) + Q2 * np.cos(alpha2)) ** 2
    gb_coherence = np.clip(np.hypot(Z1, Z2) / P_up, 0.0, 1.0) ** 4
    pom = np.clip(malus * gb_coherence, 0.0, 1.0)
    pom[np.isclose(pom, 0.0, atol=1e-12)] = 0.0
    pom[np.isclose(pom, 1.0, atol=1e-12)] = 1.0
    return pom.astype(np.float32)


def smooth_scalar_field(arr: np.ndarray, upsample: int = 3, sigma_cells: float = 0.34, periodic_y: bool = True, vmin: float = 0.0) -> np.ndarray:
    """Sub-cell smooth scalar thickness / volume-fraction reconstruction conserving mean value."""
    a = np.asarray(arr, dtype=np.float64)
    mean0 = float(a.mean())
    up = _upsample_vd(a, upsample=upsample, sigma_cells=sigma_cells, periodic_y=periodic_y)
    up = np.maximum(up, vmin)
    mean1 = float(up.mean())
    if mean0 > 1e-12 and mean1 > 1e-12:
        up *= mean0 / mean1
    return up.astype(np.float32)


def add_true_aspect_scale_bar(ax: plt.Axes, lx: float, ly: float, bar_um: float, label: str | None = None) -> None:
    """Calibrated physical scale bar sized proportionally for true `aspect='equal'` axes."""
    txt = label if label is not None else (f"{bar_um/1000.0:g} mm" if bar_um >= 1000.0 else f"{int(bar_um)} μm")
    w_box = max(bar_um * 1.44, 0.24 * lx)
    ref_h = min(lx, ly) if ly > lx else ly
    h_box = max(0.15 * ref_h, 0.085 * lx)
    h_box = min(h_box, 0.25 * ly)
    x0 = lx - w_box - 0.03 * lx
    y0 = 0.035 * ly
    plate = mpatches.Rectangle((x0, y0), w_box, h_box, facecolor="#101216", edgecolor="none", alpha=0.84, zorder=4)
    ax.add_patch(plate)
    xc = x0 + 0.5 * w_box
    yb = y0 + 0.24 * h_box
    yt = y0 + 0.44 * h_box
    ax.plot([xc - 0.5 * bar_um, xc + 0.5 * bar_um], [yb, yb], color="#FFFFFF", lw=2.1, solid_capstyle="butt", zorder=5)
    ax.text(xc, yt, txt, color="#FFFFFF", fontsize=5.9, fontweight="bold", ha="center", va="bottom", zorder=5)
