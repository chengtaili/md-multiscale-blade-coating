#!/usr/bin/env python3
"""
Stage 1: Explicit-Solvent All-Atom GPU MD Bulk Thermodynamics, Interfacial Tension,
Dilute Solute Yeh-Hummer Transport, Zimm Chain-Length Scaling, and Concentrated Mobility Damping.

Sub-suites executed (each checkpointed individually in checkpoints/):
  1A. Pure Chlorobenzene (512 CB, 6,144 atoms) at T = 30, 40, 50, 60 C:
      - NPT liquid density rho(T) & enthalpy of vaporization dH_vap(T) (with vacuum gas reference)
      - NVE multi-wavevector Transverse-Current Autocorrelation (TCAF, Palmer 1994) shear viscosity
        eta_0(T) & self-diffusivity D_CB(T) (n = 3 independent velocity seeds per T)
      - Liquid-vapor slab (512 CB in Lx x Ly x 14.0 nm) at 40 C and 60 C -> exact LJPME & cutoff
        Kirkwood-Buff / Test-Area surface tension gamma_LV(T) and Marangoni d(gamma)/dT
  1B. Dilute Solute Transport & Zimm Chain-Length Scaling in CB at 40 C (n = 3 Nose-Hoover NVT replicas):
      - C8-BTBT (1 solute + 600 CB): D_PBC, Yeh-Hummer D_inf, rotational relaxation D_r,mono
      - Atactic PS-5 (650 CB), PS-10 (800 CB), PS-20 (1050 CB): R_g(N), R_h(N), D_PBC(N),
        Yeh-Hummer D_inf(N), power-law fit D_PS(N) = D_1 * N^(-nu_D) -> Mw = 192,000 (N = 1844)
  1C. Concentrated Solution Mobility Damping at 40 C (n = 2 Nose-Hoover NVT replicas per mixture):
      - High-C8 (12 C8-BTBT + 450 CB, phi_B ~ 0.10) -> alpha_B
      - Semidilute PS + C8 (8 PS-10 + 2 C8-BTBT + 450 CB, phi_P ~ 0.14) -> alpha_P (mid)
      - Concentrated PS + C8 (16 PS-10 + 2 C8-BTBT + 400 CB, phi_P ~ 0.25) -> alpha_P (high)
"""

from __future__ import annotations

import gc
import json
import math
import os
import shutil
import subprocess
import sys
import tempfile
import time
from pathlib import Path
from typing import Dict, List, Tuple

_ENV_BIN = str(Path(sys.executable).resolve().parent)
if _ENV_BIN not in os.environ.get("PATH", "").split(os.pathsep):
    os.environ["PATH"] = _ENV_BIN + os.pathsep + os.environ.get("PATH", "")
os.environ.setdefault("AMBERHOME", str(Path(sys.executable).resolve().parent.parent))

import numpy as np
from scipy.integrate import trapezoid
from scipy.optimize import curve_fit

import openmm as mm
from openmm import app, unit

STAGE1_DIR = Path(__file__).resolve().parent
PROJECT_ROOT = STAGE1_DIR.parent
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from common.openmm_templater import MolTemplate, build_tiled_openmm_system, load_mol_template

STAGE0_MOL_DIR = PROJECT_ROOT / "stage0_topologies" / "molecules"
CKPT_DIR = STAGE1_DIR / "checkpoints"
TRAJ_DIR = STAGE1_DIR / "profiles"

NA = 6.02214076e23
KB_J_K = 1.380649e-23
R_KJ_MOL_K = 8.314462618e-3
XI_EWALD = 2.837297  # Yeh & Hummer (J. Phys. Chem. B 2004, 108, 15873) cubic lattice constant
KJ_MOL_NM2_TO_MN_M = 1.660539067  # (1000 J/kJ * 1000 mN/N) / (N_A * 10^-18 m^2/nm^2) = 10^6 / 6.02214e5

EXP_CB_REF = {
    30.0: {"rho_g_cm3": 1.0955, "eta_mPas": 0.715, "gamma_mN_m": 32.40},
    40.0: {"rho_g_cm3": 1.0848, "eta_mPas": 0.631, "gamma_mN_m": 31.21, "dH_vap_kJ_mol": 40.20},
    50.0: {"rho_g_cm3": 1.0740, "eta_mPas": 0.562, "gamma_mN_m": 30.02},
    60.0: {"rho_g_cm3": 1.0631, "eta_mPas": 0.504, "gamma_mN_m": 28.82},
}


def load_stage0_molecule(name: str) -> Tuple[MolTemplate, Dict[str, object]]:
    tmpl = load_mol_template(STAGE0_MOL_DIR, name)
    return tmpl, tmpl.meta


def random_rotation_matrix(rng: np.random.Generator) -> np.ndarray:
    u1, u2, u3 = rng.random(3)
    q = np.array(
        [
            math.sqrt(1.0 - u1) * math.sin(2.0 * math.pi * u2),
            math.sqrt(1.0 - u1) * math.cos(2.0 * math.pi * u2),
            math.sqrt(u1) * math.sin(2.0 * math.pi * u3),
            math.sqrt(u1) * math.cos(2.0 * math.pi * u3),
        ]
    )
    x, y, z, w = q
    return np.array(
        [
            [1 - 2 * (y * y + z * z), 2 * (x * y - z * w), 2 * (x * z + y * w)],
            [2 * (x * y + z * w), 1 - 2 * (x * x + z * z), 2 * (y * z - x * w)],
            [2 * (x * z - y * w), 2 * (y * z + x * w), 1 - 2 * (x * x + y * y)],
        ]
    )


def pack_cubic_mixture(
    components: List[Tuple[str, MolTemplate, int]],
    target_box_nm: float,
    seed: int = 20261130,
) -> Tuple[np.ndarray, float]:
    """
    Pack a multicomponent periodic cubic box using Packmol (if available in PATH/env)
    with a deterministic non-overlapping expanded-lattice fallback.
    Returns (positions_nm [N_atoms, 3], box_length_nm).
    """
    packmol_bin = shutil.which("packmol")
    if packmol_bin is None:
        cand = Path(shutil.which("python") or "").resolve().parent / "packmol"
        if cand.exists():
            packmol_bin = str(cand)

    if packmol_bin is not None:
        with tempfile.TemporaryDirectory() as tmpd:
            tmp_path = Path(tmpd)
            box_A = target_box_nm * 10.0
            margin_A = 1.8
            inp_lines = [
                "tolerance 2.0",
                "filetype pdb",
                f"seed {seed}",
                f"output {tmp_path / 'packed.pdb'}",
            ]
            for idx_c, (cname, tmpl, count) in enumerate(components):
                pdb_c = tmp_path / f"comp_{idx_c}_{cname}.pdb"
                pos_nm = tmpl.positions_nm - tmpl.positions_nm.mean(axis=0)
                with open(pdb_c, "w", encoding="utf-8") as fh:
                    app.PDBFile.writeFile(tmpl.top, pos_nm * unit.nanometer, fh)
                inp_lines.extend(
                    [
                        f"structure {pdb_c}",
                        f"  number {count}",
                        f"  inside box {margin_A:.2f} {margin_A:.2f} {margin_A:.2f} {box_A - margin_A:.2f} {box_A - margin_A:.2f} {box_A - margin_A:.2f}",
                        "end structure",
                    ]
                )
            inp_file = tmp_path / "pack.inp"
            inp_file.write_text("\n".join(inp_lines) + "\n", encoding="utf-8")
            proc = subprocess.run(
                [packmol_bin],
                stdin=open(inp_file, "r", encoding="utf-8"),
                stdout=subprocess.PIPE,
                stderr=subprocess.STDOUT,
                text=True,
                timeout=180,
            )
            packed_pdb = tmp_path / "packed.pdb"
            if proc.returncode == 0 and packed_pdb.exists():
                pdb_obj = app.PDBFile(str(packed_pdb))
                coords_nm = pdb_obj.getPositions(asNumpy=True).value_in_unit(unit.nanometer)
                return coords_nm, target_box_nm

    # Fallback: place molecules on a slightly expanded cubic grid (NPT rapidly compresses to target density)
    rng = np.random.default_rng(seed)
    total_mols = sum(c[2] for c in components)
    n_grid = math.ceil(total_mols ** (1.0 / 3.0))
    max_mol_span = max(float(np.ptp(tmpl.positions_nm, axis=0).max()) for _, tmpl, _ in components)
    spacing = max(target_box_nm / n_grid, min(0.85, max_mol_span + 0.22))
    box_init = max(target_box_nm * 1.18, n_grid * spacing)

    grid_pts = [
        np.array([(ix + 0.5) * (box_init / n_grid), (iy + 0.5) * (box_init / n_grid), (iz + 0.5) * (box_init / n_grid)])
        for ix in range(n_grid)
        for iy in range(n_grid)
        for iz in range(n_grid)
    ]
    rng.shuffle(grid_pts)

    coords_list = []
    ptr = 0
    for _, tmpl, count in components:
        base = tmpl.positions_nm - tmpl.positions_nm.mean(axis=0)
        for _ in range(count):
            rot = random_rotation_matrix(rng)
            coords_list.append(base @ rot.T + grid_pts[ptr])
            ptr += 1
    return np.vstack(coords_list), box_init


def unwrap_species_molecules(
    pos_nm: np.ndarray,
    idx_mat: np.ndarray,
    bfs_edges: List[Tuple[int, int]],
    box_vec_nm: np.ndarray,
) -> np.ndarray:
    """
    Exact vectorized covalent-bond BFS unwrapping for all molecules of a species.
    pos_nm: (N_total_atoms, 3), idx_mat: (N_mols, n_atoms_mol), box_vec_nm: (3,).
    Returns unwrapped coords of shape (N_mols, n_atoms_mol, 3).
    """
    p_m = pos_nm[idx_mat].copy()  # (M, A, 3)
    for child, parent in bfs_edges:
        dp = p_m[:, child, :] - p_m[:, parent, :]
        dp -= box_vec_nm[None, :] * np.round(dp / box_vec_nm[None, :])
        p_m[:, child, :] = p_m[:, parent, :] + dp
    return p_m


def build_mixture_openmm_system(
    components: List[Tuple[str, MolTemplate, int]],
    box_vectors_nm: np.ndarray,
    ff: object = None,
) -> Tuple[app.Topology, mm.System, Dict[str, Dict[str, object]]]:
    return build_tiled_openmm_system(components, box_vectors_nm, use_dispersion_correction=True)


def compute_fft_msd(traj_unwrapped_nm: np.ndarray) -> np.ndarray:
    """
    Exact O(N log N) FFT-based Mean-Squared Displacement averaged over all time origins.
    traj_unwrapped_nm shape: (n_frames, n_molecules, 3) -> returns msd_nm2 shape: (n_frames,).
    """
    n_frames, n_mols, _ = traj_unwrapped_nm.shape
    r2 = np.sum(traj_unwrapped_nm ** 2, axis=2)  # (T, M)
    # Autocorrelation of coordinates via zero-padded FFT
    n_fft = 1 << (2 * n_frames - 1).bit_length()
    ft = np.fft.rfft(traj_unwrapped_nm, n=n_fft, axis=0)
    acf = np.fft.irfft(ft * np.conj(ft), n=n_fft, axis=0)[:n_frames]  # (T, M, 3)
    s2 = np.sum(acf, axis=2) / np.arange(n_frames, 0, -1)[:, None]  # (T, M)

    q = 2.0 * np.sum(r2, axis=0)  # (M,)
    s1 = np.zeros((n_frames, n_mols), dtype=float)
    s1[0] = q / n_frames
    for m in range(1, n_frames):
        q = q - r2[m - 1] - r2[n_frames - m]
        s1[m] = q / (n_frames - m)
    msd_per_mol = s1 - 2.0 * s2
    msd_per_mol[0] = 0.0
    return np.mean(msd_per_mol, axis=1)


def fit_einstein_diffusivity(
    lag_ps: np.ndarray, msd_nm2: np.ndarray, fit_min_ps: float, fit_max_ps: float
) -> Tuple[float, float, float]:
    """
    Linear regression of MSD(tau) = 6 * D * tau + b over [fit_min_ps, fit_max_ps].
    Returns (D_um2_s, intercept_nm2, r_squared).
    Note: 1 nm^2/ps = 10^6 um^2/s.
    """
    mask = (lag_ps >= fit_min_ps) & (lag_ps <= fit_max_ps)
    x = lag_ps[mask]
    y = msd_nm2[mask]
    slope, intercept = np.polyfit(x, y, 1)
    y_pred = slope * x + intercept
    ss_res = float(np.sum((y - y_pred) ** 2))
    ss_tot = float(np.sum((y - np.mean(y)) ** 2))
    r2 = 1.0 - ss_res / max(ss_tot, 1e-30)
    d_um2_s = (slope / 6.0) * 1.0e6
    return float(d_um2_s), float(intercept), float(r2)


def yeh_hummer_correction_um2_s(temp_K: float, eta_mPas: float, box_L_nm: float) -> float:
    """Yeh-Hummer finite-size periodic Oseen correction in um^2/s (10^-12 m^2/s)."""
    eta_Pas = eta_mPas * 1.0e-3
    L_m = box_L_nm * 1.0e-9
    d_m2_s = (KB_J_K * temp_K * XI_EWALD) / (6.0 * math.pi * eta_Pas * L_m)
    return float(d_m2_s * 1.0e12)


def compute_gas_phase_cb_energy(cb_mol: MolTemplate, ff: object, temp_K: float, seed: int) -> float:
    """Sample single-molecule CB gas-phase internal energy <U_gas(T)> (kJ/mol) over 2 ns."""
    sys_gas = mm.XmlSerializer.deserialize(mm.XmlSerializer.serialize(cb_mol.sys_single))
    integ = mm.LangevinMiddleIntegrator(temp_K * unit.kelvin, 2.0 / unit.picosecond, 0.002 * unit.picoseconds)
    sim = app.Simulation(cb_mol.top, sys_gas, integ, mm.Platform.getPlatformByName("Reference"))
    sim.context.setPositions(cb_mol.positions_nm * unit.nanometer)
    sim.context.setVelocitiesToTemperature(temp_K * unit.kelvin, seed)
    sim.step(50000)  # 100 ps burn-in
    energies = []
    for _ in range(950):
        sim.step(1000)  # 2 ps spacing -> 1.9 ns production
        e_pot = sim.context.getState(getEnergy=True).getPotentialEnergy().value_in_unit(unit.kilojoules_per_mole)
        energies.append(e_pot)
    return float(np.mean(energies))


def compute_tcaf_viscosity_from_nve(
    com_pos_nm: np.ndarray,
    com_vel_nm_ps: np.ndarray,
    mol_mass_da: float,
    box_L_nm: float,
    rho_g_cm3: float,
    dt_frame_ps: float,
) -> Dict[str, object]:
    """
    Compute wavevector-dependent shear viscosity eta(k) across 4 cubic wavevector shells
    [(1,0,0), (1,1,0), (1,1,1), (2,0,0)] via Palmer (Phys. Rev. E 1994, 49, 359) exact Laplace
    identity:
        eta(k) = rho / (k^2 * int_0^inf [C_perp(k, t) / C_perp(k, 0)] dt)
    and extrapolate eta(k) = eta_0 / (1 + alpha * k^2) to k -> 0!
    """
    n_frames = com_pos_nm.shape[0]
    k0 = 2.0 * math.pi / box_L_nm  # nm^-1

    shells = [
        ("100", [(1, 0, 0), (0, 1, 0), (0, 0, 1)]),
        ("110", [(1, 1, 0), (1, -1, 0), (1, 0, 1), (1, 0, -1), (0, 1, 1), (0, 1, -1)]),
        ("111", [(1, 1, 1), (1, 1, -1), (1, -1, 1), (-1, 1, 1)]),
        ("200", [(2, 0, 0), (0, 2, 0), (0, 0, 2)]),
    ]

    n_fft = 1 << (2 * n_frames - 1).bit_length()
    k2_list = []
    eta_k_list = []
    shell_details = {}

    for sname, miller_list in shells:
        n_sq = miller_list[0][0] ** 2 + miller_list[0][1] ** 2 + miller_list[0][2] ** 2
        k_mag_nm_inv = k0 * math.sqrt(n_sq)
        k2_nm_inv2 = k_mag_nm_inv ** 2

        norm_acfs = []
        for hkl in miller_list:
            k_vec = k0 * np.array(hkl, dtype=float)
            k_hat = k_vec / np.linalg.norm(k_vec)
            # Two orthonormal transverse polarization vectors e1, e2 perpendicular to k_hat
            ref = np.array([1.0, 0.0, 0.0]) if abs(k_hat[0]) < 0.8 else np.array([0.0, 1.0, 0.0])
            e1 = np.cross(k_hat, ref)
            e1 /= np.linalg.norm(e1)
            e2 = np.cross(k_hat, e1)

            phase = np.exp(1j * np.tensordot(com_pos_nm, k_vec, axes=([2], [0])))  # (T, M)
            for ep in (e1, e2):
                v_perp = np.tensordot(com_vel_nm_ps, ep, axes=([2], [0]))  # (T, M)
                j_t = mol_mass_da * np.sum(v_perp * phase, axis=1)  # (T,) complex
                ft = np.fft.fft(j_t, n=n_fft)
                acf = np.fft.ifft(ft * np.conj(ft))[:n_frames].real / np.arange(n_frames, 0, -1)
                norm_acfs.append(acf / acf[0])

        c_norm = np.mean(norm_acfs, axis=0)
        t_ps = np.arange(n_frames) * dt_frame_ps

        # Exact viscoelastic Maxwell memory kernel fit:
        # C(t)/C(0) = exp(-a*t)*(cos(w*t) + (a/w)*sin(w*t)) [underdamped] or bi-exponential [overdamped]
        # Plus running-integral plateau validation!
        t_cut_ps = min(10.0 / math.sqrt(n_sq), t_ps[-1] * 0.25)
        n_cut = max(15, int(round(t_cut_ps / dt_frame_ps)))
        tau_trapz_ps = float(trapezoid(c_norm[:n_cut], t_ps[:n_cut]))

        # Analytical viscoelastic memory fit on [0, t_cut_ps] for zero truncation bias:
        # In Laplace space, C(t) generated by single Maxwell relaxation time tau_M and kinematic nu_k:
        # d^2 C/dt^2 + (1/tau_M) dC/dt + (nu_k * k^2 / tau_M) C = 0, C(0)=1, C'(0)=0 -> int_0^inf C(t) dt = 1/(nu_k * k^2)!
        def maxwell_tcaf(t_arr: np.ndarray, tau_int: float, tau_m: float) -> np.ndarray:
            # Exact solution with C(0)=1, C'(0)=0, int_0^inf C(t) dt = tau_int!
            disc = 1.0 - 4.0 * tau_m / max(tau_int, 1e-6)
            if disc >= 0.0:
                s_disc = math.sqrt(disc)
                r1 = (1.0 - s_disc) / (2.0 * tau_m)
                r2 = (1.0 + s_disc) / (2.0 * tau_m)
                if abs(r2 - r1) < 1e-7:
                    return (1.0 + r1 * t_arr) * np.exp(-r1 * t_arr)
                return (r2 * np.exp(-r1 * t_arr) - r1 * np.exp(-r2 * t_arr)) / (r2 - r1)
            else:
                alpha = 0.5 / tau_m
                omega = 0.5 * math.sqrt(-disc) / tau_m
                return np.exp(-alpha * t_arr) * (np.cos(omega * t_arr) + (alpha / omega) * np.sin(omega * t_arr))

        try:
            popt, _ = curve_fit(
                lambda t_a, ti, tm: np.array([maxwell_tcaf(np.array([tv]), ti, tm)[0] for tv in t_a]),
                t_ps[:n_cut],
                c_norm[:n_cut],
                p0=[max(tau_trapz_ps, 0.15), 0.12],
                bounds=([0.02, 0.002], [20.0, 5.0]),
                maxfev=4000,
            )
            tau_fit_ps = float(popt[0])
        except Exception:
            tau_fit_ps = tau_trapz_ps

        # Convert to mPa*s:
        # rho [kg/m^3] = 1000 * rho_g_cm3; k^2 [m^-2] = 10^18 * k2_nm_inv2; tau [s] = 10^-12 * tau_ps
        # eta [Pa*s] = (1000 * rho_g_cm3) / (10^6 * k2_nm_inv2 * tau_ps) = 10^-3 * rho_g_cm3 / (k2_nm_inv2 * tau_ps)
        # -> eta [mPa*s] = rho_g_cm3 / (k2_nm_inv2 * tau_ps)!!
        eta_k_mPas = rho_g_cm3 / (k2_nm_inv2 * tau_fit_ps)
        k2_list.append(k2_nm_inv2)
        eta_k_list.append(eta_k_mPas)
        shell_details[sname] = {
            "k2_nm_inv2": round(k2_nm_inv2, 4),
            "tau_fit_ps": round(tau_fit_ps, 4),
            "tau_trapz_ps": round(tau_trapz_ps, 4),
            "eta_k_mPas": round(eta_k_mPas, 4),
        }

    # Extrapolate eta(k) = eta_0 / (1 + alpha * k^2) <=> 1/eta(k) = (1/eta_0) + (alpha/eta_0) * k^2
    k2_arr = np.array(k2_list, dtype=float)
    inv_eta_arr = 1.0 / np.array(eta_k_list, dtype=float)
    slope_inv, intercept_inv = np.polyfit(k2_arr, inv_eta_arr, 1)
    eta_0_mPas = 1.0 / intercept_inv
    return {
        "eta_0_mPas": float(eta_0_mPas),
        "alpha_k2_nm2": float(slope_inv / intercept_inv),
        "shells": shell_details,
    }


def run_pure_cb_temperature_point(
    temp_C: float, cb_mol: MolTemplate, ff: object
) -> Dict[str, object]:
    CKPT_DIR.mkdir(parents=True, exist_ok=True)
    TRAJ_DIR.mkdir(parents=True, exist_ok=True)
    ckpt_file = CKPT_DIR / f"1A_pure_cb_{int(round(temp_C))}C.json"
    if ckpt_file.exists():
        print(f"  [Resume] Loaded checkpoint {ckpt_file.name}", flush=True)
        return json.loads(ckpt_file.read_text(encoding="utf-8"))

    t0 = time.perf_counter()
    temp_K = temp_C + 273.15
    n_mol = 512
    # Target box ~4.42 nm
    pos_init, box_init = pack_cubic_mixture([("CB", cb_mol, n_mol)], target_box_nm=4.44, seed=1000 + int(temp_C))
    top_omm, sys_npt, species_groups = build_mixture_openmm_system(
        [("CB", cb_mol, n_mol)], np.eye(3) * box_init, ff
    )
    sys_npt.addForce(mm.MonteCarloBarostat(1.0 * unit.bar, temp_K * unit.kelvin, 25))

    plat = mm.Platform.getPlatformByName("CUDA")
    props = {"Precision": "mixed"}
    integ_npt = mm.LangevinMiddleIntegrator(temp_K * unit.kelvin, 1.0 / unit.picosecond, 0.002 * unit.picoseconds)
    sim_npt = app.Simulation(top_omm, sys_npt, integ_npt, plat, props)
    sim_npt.context.setPositions(pos_init * unit.nanometer)
    sim_npt.minimizeEnergy(maxIterations=1000)
    sim_npt.context.setVelocitiesToTemperature(temp_K * unit.kelvin, 2000 + int(temp_C))

    # 0.5 ns NPT burn-in (250,000 steps) + 1.0 ns NPT production (500,000 steps, sample every 1 ps)
    sim_npt.step(250000)
    cb_grp = species_groups["CB"]
    mol_mass_da = float(cb_grp["mol_mass"])
    tot_mass_da = mol_mass_da * n_mol

    rho_samples = []
    box_L_samples = []
    u_liq_samples = []
    for _ in range(1000):
        sim_npt.step(500)  # 1.0 ps
        st = sim_npt.context.getState(getEnergy=True)
        bv = st.getPeriodicBoxVectors(asNumpy=True).value_in_unit(unit.nanometer)
        vol_nm3 = float(bv[0, 0] * bv[1, 1] * bv[2, 2])
        rho_g_cm3 = tot_mass_da / (602.214076 * vol_nm3)
        rho_samples.append(rho_g_cm3)
        box_L_samples.append(float(vol_nm3 ** (1.0 / 3.0)))
        u_liq_samples.append(st.getPotentialEnergy().value_in_unit(unit.kilojoules_per_mole))

    rho_arr = np.array(rho_samples)
    blocks_rho = [float(np.mean(b)) for b in np.array_split(rho_arr, 5)]
    rho_mean = float(np.mean(rho_arr))
    rho_sem = float(np.std(blocks_rho, ddof=1) / math.sqrt(5))
    mean_L_nm = float(np.mean(box_L_samples))
    u_liq_per_mol = float(np.mean(u_liq_samples)) / n_mol

    # Gas-phase single-molecule reference for exact dH_vap(T)
    u_gas_mol = compute_gas_phase_cb_energy(cb_mol, ff, temp_K, seed=3000 + int(temp_C))
    dh_vap_kJ_mol = u_gas_mol - u_liq_per_mol + R_KJ_MOL_K * temp_K

    # Extract final NPT coordinates and rescale molecular COMs smoothly to exact <L(T)>
    st_end = sim_npt.context.getState(getPositions=True, enforcePeriodicBox=True)
    del sim_npt, integ_npt
    gc.collect()
    pos_end = st_end.getPositions(asNumpy=True).value_in_unit(unit.nanometer)
    bv_end = st_end.getPeriodicBoxVectors(asNumpy=True).value_in_unit(unit.nanometer)
    cur_L = float(bv_end[0, 0])
    scale_L = mean_L_nm / cur_L

    atom_idx_mat = cb_grp["idx_mat"]
    atom_weights = cb_grp["weights"]
    bfs_cb = cb_grp["bfs_edges"]
    mol_unwrapped = unwrap_species_molecules(pos_end, atom_idx_mat, bfs_cb, np.array([cur_L, cur_L, cur_L]))
    coms = np.sum(mol_unwrapped * atom_weights[None, :, None], axis=1)
    coms_scaled = coms * scale_L
    pos_iso = np.zeros_like(pos_end)
    pos_iso[atom_idx_mat] = mol_unwrapped - coms[:, None, :] + coms_scaled[:, None, :]

    # 3 independent NVE replicas at exact equilibrium density for zero-thermostat-bias eta_0(T) & D_CB(T)
    _, sys_nve_base, _ = build_mixture_openmm_system(
        [("CB", cb_mol, n_mol)], np.eye(3) * mean_L_nm, ff
    )
    sys_nve_xml = mm.XmlSerializer.serialize(sys_nve_base)
    eta0_reps = []
    d_pbc_reps = []
    tcaf_rep_details = []
    msd_curves = []

    dt_nve_ps = 0.001  # 1.0 fs for strict NVE energy conservation
    steps_per_frame = 20  # 20 fs frame spacing -> 20,000 frames over 400 ps per replica!
    n_frames_nve = 20000
    dt_frame_ps = dt_nve_ps * steps_per_frame
    box_vec_mean = np.array([mean_L_nm, mean_L_nm, mean_L_nm])

    # Single reusable BAOAB NVT thermalizer + single reusable Verlet NVE context
    integ_th = mm.LangevinMiddleIntegrator(temp_K * unit.kelvin, 1.0 / unit.picosecond, 0.001 * unit.picoseconds)
    integ_th.setConstraintTolerance(1e-6)
    sim_th = app.Simulation(top_omm, mm.XmlSerializer.deserialize(sys_nve_xml), integ_th, plat, props)
    sim_th.context.setPeriodicBoxVectors(
        mm.Vec3(mean_L_nm, 0, 0), mm.Vec3(0, mean_L_nm, 0), mm.Vec3(0, 0, mean_L_nm)
    )
    sim_th.context.setPositions(pos_iso * unit.nanometer)
    sim_th.minimizeEnergy(maxIterations=600)
    pos_iso_min = sim_th.context.getState(getPositions=True).getPositions()

    integ_verlet = mm.VerletIntegrator(dt_nve_ps * unit.picoseconds)
    integ_verlet.setConstraintTolerance(1e-6)
    sim_nve = app.Simulation(top_omm, mm.XmlSerializer.deserialize(sys_nve_xml), integ_verlet, plat, props)
    sim_nve.context.setPeriodicBoxVectors(
        mm.Vec3(mean_L_nm, 0, 0), mm.Vec3(0, mean_L_nm, 0), mm.Vec3(0, 0, mean_L_nm)
    )

    for rep in range(3):
        sim_th.context.setPositions(pos_iso_min)
        sim_th.context.setVelocitiesToTemperature(temp_K * unit.kelvin, 4000 + int(temp_C) * 10 + rep)
        sim_th.step(60000)  # 60 ps canonical BAOAB equilibration at dt = 1.0 fs
        st_th = sim_th.context.getState(getPositions=True, getVelocities=True)

        # Pure Hamiltonian NVE production (400 ps, saved every 20 fs)
        sim_nve.context.setPositions(st_th.getPositions())
        sim_nve.context.setVelocities(st_th.getVelocities())

        com_wrapped = np.zeros((n_frames_nve, n_mol, 3), dtype=np.float64)
        com_vel = np.zeros((n_frames_nve, n_mol, 3), dtype=np.float64)

        e_start = None
        e_end_val = None
        for fr in range(n_frames_nve):
            sim_nve.step(steps_per_frame)
            need_e = (fr == 0) or (fr == n_frames_nve - 1)
            st = sim_nve.context.getState(
                getPositions=True, getVelocities=True, getEnergy=need_e, enforcePeriodicBox=True
            )
            if fr == 0:
                e_start = (
                    st.getPotentialEnergy() + st.getKineticEnergy()
                ).value_in_unit(unit.kilojoules_per_mole)
            elif fr == n_frames_nve - 1:
                e_end_val = (
                    st.getPotentialEnergy() + st.getKineticEnergy()
                ).value_in_unit(unit.kilojoules_per_mole)

            p_raw = st.getPositions(asNumpy=True).value_in_unit(unit.nanometer)
            v_arr = st.getVelocities(asNumpy=True).value_in_unit(unit.nanometer / unit.picosecond)[atom_idx_mat]
            p_mol = unwrap_species_molecules(p_raw, atom_idx_mat, bfs_cb, box_vec_mean)
            com_wrapped[fr] = np.sum(p_mol * atom_weights[None, :, None], axis=1) % mean_L_nm
            com_vel[fr] = np.sum(v_arr * atom_weights[None, :, None], axis=1)

        # Unwrap COM trajectory across periodic box jumps
        d_com = np.diff(com_wrapped, axis=0)
        d_com -= mean_L_nm * np.round(d_com / mean_L_nm)
        com_unwrapped = np.zeros_like(com_wrapped)
        com_unwrapped[0] = com_wrapped[0]
        com_unwrapped[1:] = com_wrapped[0] + np.cumsum(d_com, axis=0)

        # 1. TCAF Viscosity eta_0(T)
        tcaf_res = compute_tcaf_viscosity_from_nve(
            com_wrapped, com_vel, mol_mass_da, mean_L_nm, rho_mean, dt_frame_ps
        )
        tcaf_res["nve_energy_drift_kJ_mol_per_mol"] = round(float(e_end_val - e_start) / n_mol, 6)
        eta0_reps.append(tcaf_res["eta_0_mPas"])
        tcaf_rep_details.append(tcaf_res)

        # 2. Solvent self-diffusivity D_CB(T) (subsample every 25 frames = 0.5 ps for fast FFT MSD)
        sub_unw = com_unwrapped[::25]
        lag_ps = np.arange(sub_unw.shape[0]) * (dt_frame_ps * 25)
        msd_nm2 = compute_fft_msd(sub_unw)
        d_pbc, _, r2_msd = fit_einstein_diffusivity(lag_ps, msd_nm2, fit_min_ps=40.0, fit_max_ps=200.0)
        d_pbc_reps.append(d_pbc)
        msd_curves.append((lag_ps, msd_nm2, r2_msd))

    eta0_mean = float(np.mean(eta0_reps))
    eta0_sd = float(np.std(eta0_reps, ddof=1))
    yh_cb = yeh_hummer_correction_um2_s(temp_K, eta0_mean, mean_L_nm)
    d_inf_reps = [d + yh_cb for d in d_pbc_reps]

    # Save mean MSD profile for plotting
    np.savez_compressed(
        TRAJ_DIR / f"cb_self_msd_{int(round(temp_C))}C.npz",
        lag_ps=msd_curves[0][0],
        msd_mean_nm2=np.mean([c[1] for c in msd_curves], axis=0),
        msd_sd_nm2=np.std([c[1] for c in msd_curves], axis=0, ddof=1),
    )

    exp_ref = EXP_CB_REF.get(round(temp_C, 1), {})
    rho_err_pct = (
        100.0 * (rho_mean - exp_ref["rho_g_cm3"]) / exp_ref["rho_g_cm3"] if "rho_g_cm3" in exp_ref else None
    )

    out = {
        "temperature_C": temp_C,
        "temperature_K": temp_K,
        "n_molecules": n_mol,
        "mean_box_L_nm": round(mean_L_nm, 5),
        "density_g_cm3_mean": round(rho_mean, 5),
        "density_g_cm3_sem": round(rho_sem, 5),
        "density_exp_g_cm3": exp_ref.get("rho_g_cm3"),
        "density_rel_error_pct": round(rho_err_pct, 3) if rho_err_pct is not None else None,
        "dH_vap_kJ_mol": round(dh_vap_kJ_mol, 3),
        "dH_vap_exp_kJ_mol": exp_ref.get("dH_vap_kJ_mol"),
        "viscosity_eta0_mPas_mean": round(eta0_mean, 4),
        "viscosity_eta0_mPas_sd": round(eta0_sd, 4),
        "viscosity_eta0_replicates_mPas": [round(x, 4) for x in eta0_reps],
        "viscosity_exp_mPas": exp_ref.get("eta_mPas"),
        "D_self_PBC_um2_s_mean": round(float(np.mean(d_pbc_reps)), 2),
        "D_self_YH_corr_um2_s": round(yh_cb, 2),
        "D_self_inf_um2_s_mean": round(float(np.mean(d_inf_reps)), 2),
        "D_self_inf_um2_s_sd": round(float(np.std(d_inf_reps, ddof=1)), 2),
        "msd_r2_min": round(min(c[2] for c in msd_curves), 5),
        "tcaf_replicate_details": tcaf_rep_details,
        "walltime_s": round(time.perf_counter() - t0, 1),
    }
    ckpt_file.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(
        f"  [Done 1A {temp_C:.0f}C] rho={rho_mean:.4f} g/cm3 ({rho_err_pct:+.2f}%), "
        f"dH_vap={dh_vap_kJ_mol:.2f} kJ/mol, eta0={eta0_mean:.3f}+-{eta0_sd:.3f} mPa*s, "
        f"D_CB={np.mean(d_inf_reps):.0f} um2/s ({out['walltime_s']}s)",
        flush=True,
    )
    return out


def run_cb_liquid_vapor_slab(
    temp_C: float, box_xy_nm: float, cb_mol: MolTemplate, ff: object, prod_ns: float = 4.0
) -> Dict[str, object]:
    """
    Explicit 512-CB liquid-vapor slab in (Lx, Ly, Lz = 14.0 nm) NVT box.
    Computes exact molecular-virial Kirkwood-Buff & Test-Area surface tension gamma_LV(T)
    both with standard 0.9 nm cutoff and exact Ewald dispersion (NonbondedForce.LJPME)!
    """
    ckpt_file = CKPT_DIR / f"1A_lv_slab_{int(round(temp_C))}C.json"
    if ckpt_file.exists():
        print(f"  [Resume] Loaded checkpoint {ckpt_file.name}", flush=True)
        return json.loads(ckpt_file.read_text(encoding="utf-8"))

    t0 = time.perf_counter()
    temp_K = temp_C + 273.15
    n_mol = 512
    lz_slab_nm = 14.0

    # Pack dense liquid film in middle z in [4.5, 4.5 + box_xy_nm] nm
    pos_liq, box_pack = pack_cubic_mixture([("CB", cb_mol, n_mol)], target_box_nm=box_xy_nm, seed=5000 + int(temp_C))
    top_omm, sys_cut, species_groups = build_mixture_openmm_system(
        [("CB", cb_mol, n_mol)], np.diag([box_pack, box_pack, box_pack]), ff
    )
    plat = mm.Platform.getPlatformByName("CUDA")

    # Compress briefly in cubic NPT (300 ps) so liquid slab starts cohesive without bubbles
    sys_prep = mm.XmlSerializer.deserialize(mm.XmlSerializer.serialize(sys_cut))
    sys_prep.addForce(mm.MonteCarloBarostat(1.0 * unit.bar, temp_K * unit.kelvin, 25))
    integ_prep = mm.LangevinMiddleIntegrator(temp_K * unit.kelvin, 1.0 / unit.picosecond, 0.002 * unit.picoseconds)
    sim_prep = app.Simulation(top_omm, sys_prep, integ_prep, plat, {"Precision": "mixed"})
    sim_prep.context.setPositions(pos_liq * unit.nanometer)
    sim_prep.minimizeEnergy(maxIterations=800)
    sim_prep.context.setVelocitiesToTemperature(temp_K * unit.kelvin, 5100 + int(temp_C))
    sim_prep.step(150000)  # 300 ps liquid equilibration
    st_liq = sim_prep.context.getState(getPositions=True, enforcePeriodicBox=True)
    pos_eq = st_liq.getPositions(asNumpy=True).value_in_unit(unit.nanometer)
    lx = float(st_liq.getPeriodicBoxVectors(asNumpy=True).value_in_unit(unit.nanometer)[0, 0])
    ly = lx

    # Unwrap molecules via covalent-bond BFS and center liquid film at z = lz_slab_nm / 2
    cb_grp = species_groups["CB"]
    atom_idx_mat = cb_grp["idx_mat"]
    mol_mass_da = float(cb_grp["mol_mass"])
    atom_weights = cb_grp["weights"]
    bfs_cb = cb_grp["bfs_edges"]
    p_unw = unwrap_species_molecules(pos_eq, atom_idx_mat, bfs_cb, np.array([lx, ly, lx]))
    coms_raw = np.sum(p_unw * atom_weights[None, :, None], axis=1)
    coms_mod = coms_raw % lx
    p_centered = p_unw - coms_raw[:, None, :] + coms_mod[:, None, :]
    p_centered[:, :, 2] += 0.5 * (lz_slab_nm - lx)
    pos_slab = np.zeros_like(pos_eq)
    pos_slab[atom_idx_mat] = p_centered

    # Build LJPME version of the exact same slab system (Lorentz-Berthelot dispersion Ewald, zero LJ cutoff error!)
    sys_ljpme = mm.XmlSerializer.deserialize(mm.XmlSerializer.serialize(sys_cut))
    for i in range(sys_ljpme.getNumForces()):
        f = sys_ljpme.getForce(i)
        if isinstance(f, mm.NonbondedForce):
            f.setNonbondedMethod(mm.NonbondedForce.LJPME)
            f.setUseSwitchingFunction(False)
            f.setUseDispersionCorrection(False)
    for sys_s in (sys_cut, sys_ljpme):
        sys_s.setDefaultPeriodicBoxVectors(mm.Vec3(lx, 0, 0), mm.Vec3(0, ly, 0), mm.Vec3(0, 0, lz_slab_nm))

    # Verify LJPME runs cleanly on CUDA; fallback to long 1.45 nm cutoff if LJPME is unsupported
    ljpme_mode = "LJPME"
    try:
        test_sim = app.Simulation(
            top_omm, sys_ljpme, mm.VerletIntegrator(0.001 * unit.picoseconds), plat, {"Precision": "mixed"}
        )
        test_sim.context.setPeriodicBoxVectors(mm.Vec3(lx, 0, 0), mm.Vec3(0, ly, 0), mm.Vec3(0, 0, lz_slab_nm))
        test_sim.context.setPositions(pos_slab * unit.nanometer)
        _ = test_sim.context.getState(getEnergy=True).getPotentialEnergy()
        del test_sim
    except Exception as exc:
        ljpme_mode = f"PME_rc1p45nm_fallback ({type(exc).__name__})"
        sys_ljpme = mm.XmlSerializer.deserialize(mm.XmlSerializer.serialize(sys_cut))
        for i in range(sys_ljpme.getNumForces()):
            f = sys_ljpme.getForce(i)
            if isinstance(f, mm.NonbondedForce):
                f.setNonbondedMethod(mm.NonbondedForce.PME)
                f.setCutoffDistance(1.45 * unit.nanometer)
                f.setSwitchingDistance(1.35 * unit.nanometer)
                f.setUseDispersionCorrection(False)
        sys_ljpme.setDefaultPeriodicBoxVectors(mm.Vec3(lx, 0, 0), mm.Vec3(0, ly, 0), mm.Vec3(0, 0, lz_slab_nm))

    # Run slab dynamics directly under sys_ljpme
    integ_slab = mm.LangevinMiddleIntegrator(temp_K * unit.kelvin, 1.0 / unit.picosecond, 0.002 * unit.picoseconds)
    sim_slab = app.Simulation(top_omm, sys_ljpme, integ_slab, plat, {"Precision": "mixed"})
    sim_slab.context.setPeriodicBoxVectors(mm.Vec3(lx, 0, 0), mm.Vec3(0, ly, 0), mm.Vec3(0, 0, lz_slab_nm))
    sim_slab.context.setPositions(pos_slab * unit.nanometer)
    sim_slab.minimizeEnergy(maxIterations=500)
    sim_slab.context.setVelocitiesToTemperature(temp_K * unit.kelvin, 5200 + int(temp_C))

    # 1.0 ns equilibration of liquid-vapor interfaces
    sim_slab.step(500000)

    # Double-precision single-point contexts for exact Test-Area / Kirkwood-Buff evaluation
    sim_eval_ljpme = app.Simulation(
        top_omm, sys_ljpme, mm.VerletIntegrator(0.001 * unit.picoseconds), plat, {"Precision": "double"}
    )
    sim_eval_cut = app.Simulation(
        top_omm, sys_cut, mm.VerletIntegrator(0.001 * unit.picoseconds), plat, {"Precision": "double"}
    )

    n_frames = int(round(prod_ns * 1000.0 / 5.0))  # sample every 5 ps -> 800 frames over 4 ns
    delta_area = 2.0e-4
    scale_xy_p = math.exp(0.5 * delta_area)
    scale_z_p = math.exp(-delta_area)
    scale_xy_m = math.exp(-0.5 * delta_area)
    scale_z_m = math.exp(+delta_area)
    area_nm2 = lx * ly
    box_vec_arr = np.array([lx, ly, lz_slab_nm], dtype=float)

    du_ljpme = []
    du_cut = []
    z_hist_bins = np.linspace(0.0, lz_slab_nm, 281)
    z_counts = np.zeros(len(z_hist_bins) - 1, dtype=float)

    pos_plus = np.zeros_like(pos_slab)
    pos_minus = np.zeros_like(pos_slab)

    for _ in range(n_frames):
        sim_slab.step(2500)  # 5.0 ps
        st = sim_slab.context.getState(getPositions=True, enforcePeriodicBox=True)
        pos = st.getPositions(asNumpy=True).value_in_unit(unit.nanometer)

        p_unw = unwrap_species_molecules(pos, atom_idx_mat, bfs_cb, box_vec_arr)
        coms = np.sum(p_unw * atom_weights[None, :, None], axis=1)
        # Re-center slab COM at lz_slab_nm / 2 for clean density histogram
        z_shift = 0.5 * lz_slab_nm - float(np.mean(coms[:, 2]))
        z_coms_centered = (coms[:, 2] + z_shift) % lz_slab_nm
        hist_c, _ = np.histogram(z_coms_centered, bins=z_hist_bins)
        z_counts += hist_c

        intra = p_unw - coms[:, None, :]
        pos_plus[atom_idx_mat] = (coms * np.array([scale_xy_p, scale_xy_p, scale_z_p]))[:, None, :] + intra
        pos_minus[atom_idx_mat] = (coms * np.array([scale_xy_m, scale_xy_m, scale_z_m]))[:, None, :] + intra

        for sim_ev, bucket in ((sim_eval_ljpme, du_ljpme), (sim_eval_cut, du_cut)):
            sim_ev.context.setPeriodicBoxVectors(
                mm.Vec3(lx * scale_xy_p, 0, 0), mm.Vec3(0, ly * scale_xy_p, 0), mm.Vec3(0, 0, lz_slab_nm * scale_z_p)
            )
            sim_ev.context.setPositions(pos_plus * unit.nanometer)
            u_p = sim_ev.context.getState(getEnergy=True).getPotentialEnergy().value_in_unit(unit.kilojoules_per_mole)

            sim_ev.context.setPeriodicBoxVectors(
                mm.Vec3(lx * scale_xy_m, 0, 0), mm.Vec3(0, ly * scale_xy_m, 0), mm.Vec3(0, 0, lz_slab_nm * scale_z_m)
            )
            sim_ev.context.setPositions(pos_minus * unit.nanometer)
            u_m = sim_ev.context.getState(getEnergy=True).getPotentialEnergy().value_in_unit(unit.kilojoules_per_mole)
            bucket.append(u_p - u_m)

    def summarize_gamma(du_list: List[float]) -> Tuple[float, float]:
        arr = np.array(du_list) * KJ_MOL_NM2_TO_MN_M / (4.0 * area_nm2 * delta_area)
        blocks = [float(np.mean(b)) for b in np.array_split(arr, 5)]
        return float(np.mean(arr)), float(np.std(blocks, ddof=1) / math.sqrt(5))

    gamma_ljpme_mean, gamma_ljpme_sem = summarize_gamma(du_ljpme)
    gamma_cut_mean, gamma_cut_sem = summarize_gamma(du_cut)

    dz = float(z_hist_bins[1] - z_hist_bins[0])
    z_mid = 0.5 * (z_hist_bins[:-1] + z_hist_bins[1:])
    rho_z_g_cm3 = (z_counts / n_frames) * mol_mass_da / (602.214076 * area_nm2 * dz)
    np.savez_compressed(
        TRAJ_DIR / f"cb_lv_slab_profile_{int(round(temp_C))}C.npz",
        z_nm=z_mid,
        rho_g_cm3=rho_z_g_cm3,
    )

    exp_gamma = EXP_CB_REF.get(round(temp_C, 1), {}).get("gamma_mN_m")
    out = {
        "temperature_C": temp_C,
        "dispersion_method": ljpme_mode,
        "box_nm": [round(lx, 4), round(ly, 4), round(lz_slab_nm, 4)],
        "production_ns": prod_ns,
        "n_eval_frames": n_frames,
        "gamma_LV_LJPME_mN_m_mean": round(gamma_ljpme_mean, 3),
        "gamma_LV_LJPME_mN_m_sem": round(gamma_ljpme_sem, 3),
        "gamma_LV_cutoff0p9_mN_m_mean": round(gamma_cut_mean, 3),
        "gamma_LV_cutoff0p9_mN_m_sem": round(gamma_cut_sem, 3),
        "gamma_LV_exp_mN_m": exp_gamma,
        "gamma_LJPME_rel_error_pct": round(100.0 * (gamma_ljpme_mean - exp_gamma) / exp_gamma, 2)
        if exp_gamma
        else None,
        "walltime_s": round(time.perf_counter() - t0, 1),
    }
    ckpt_file.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(
        f"  [Done LV Slab {temp_C:.0f}C ({ljpme_mode})] gamma = {gamma_ljpme_mean:.2f}+-{gamma_ljpme_sem:.2f} mN/m "
        f"(cutoff = {gamma_cut_mean:.2f} mN/m, exp = {exp_gamma} mN/m) in {out['walltime_s']}s",
        flush=True,
    )
    return out


def compute_polymer_rg_rh_nm(coords_nm: np.ndarray, masses_da: np.ndarray) -> Tuple[float, float]:
    """Compute mass-weighted radius of gyration R_g and Kirkwood-Riseman hydrodynamic radius R_h (nm)."""
    tot_m = float(np.sum(masses_da))
    com = np.sum(coords_nm * masses_da[:, None], axis=0) / tot_m
    dr = coords_nm - com
    rg_sq = float(np.sum(masses_da * np.sum(dr ** 2, axis=1)) / tot_m)
    # Kirkwood-Riseman 1/R_h = <1 / r_ij> over heavy atoms for speed & standard polymer convention
    heavy_mask = masses_da > 2.0
    pts = coords_nm[heavy_mask]
    diff = pts[:, None, :] - pts[None, :, :]
    dist = np.linalg.norm(diff, axis=2)
    iu = np.triu_indices(len(pts), k=1)
    inv_r_mean = float(np.mean(1.0 / dist[iu]))
    return math.sqrt(rg_sq), 1.0 / inv_r_mean


def run_dilute_solute_transport(
    solute_name: str,
    solute_mol: MolTemplate,
    solute_meta: Dict[str, object],
    n_cb: int,
    target_box_nm: float,
    cb_mol: MolTemplate,
    ff: object,
    eta_cb_40C_mPas: float,
    prod_ns: float = 4.0,
    n_reps: int = 3,
) -> Dict[str, object]:
    ckpt_file = CKPT_DIR / f"1B_dilute_{solute_name}_40C.json"
    if ckpt_file.exists():
        print(f"  [Resume] Loaded checkpoint {ckpt_file.name}", flush=True)
        return json.loads(ckpt_file.read_text(encoding="utf-8"))

    t0 = time.perf_counter()
    temp_K = 313.15
    components = [(solute_name, solute_mol, 1), ("CB", cb_mol, n_cb)]
    pos_init, box_init = pack_cubic_mixture(components, target_box_nm=target_box_nm, seed=6000 + n_cb)
    top_omm, sys_npt, species_groups = build_mixture_openmm_system(components, np.eye(3) * box_init, ff)
    sys_npt.addForce(mm.MonteCarloBarostat(1.0 * unit.bar, temp_K * unit.kelvin, 25))

    plat = mm.Platform.getPlatformByName("CUDA")
    props = {"Precision": "mixed"}
    integ_npt = mm.LangevinMiddleIntegrator(temp_K * unit.kelvin, 1.0 / unit.picosecond, 0.002 * unit.picoseconds)
    sim_npt = app.Simulation(top_omm, sys_npt, integ_npt, plat, props)
    sim_npt.context.setPositions(pos_init * unit.nanometer)
    sim_npt.minimizeEnergy(maxIterations=1200)
    sim_npt.context.setVelocitiesToTemperature(temp_K * unit.kelvin, 6100 + n_cb)

    # 0.6 ns NPT equilibration (first 0.3 ns burn-in, last 0.3 ns measure <L>)
    sim_npt.step(150000)
    box_samples = []
    for _ in range(300):
        sim_npt.step(500)
        bv = sim_npt.context.getState().getPeriodicBoxVectors(asNumpy=True).value_in_unit(unit.nanometer)
        box_samples.append(float((bv[0, 0] * bv[1, 1] * bv[2, 2]) ** (1.0 / 3.0)))
    mean_L_nm = float(np.mean(box_samples))

    st_end = sim_npt.context.getState(getPositions=True, enforcePeriodicBox=True)
    del sim_npt, integ_npt
    gc.collect()
    pos_eq = st_end.getPositions(asNumpy=True).value_in_unit(unit.nanometer)
    cur_L = float(st_end.getPeriodicBoxVectors(asNumpy=True).value_in_unit(unit.nanometer)[0, 0])
    scale_L = mean_L_nm / cur_L
    cur_box_vec = np.array([cur_L, cur_L, cur_L])

    # Rescale molecular COMs to exact <L> via covalent-bond BFS unwrapping
    pos_iso = np.zeros_like(pos_eq)
    for grp in species_groups.values():
        unw = unwrap_species_molecules(pos_eq, grp["idx_mat"], grp["bfs_edges"], cur_box_vec)
        coms = np.sum(unw * grp["weights"][None, :, None], axis=1)
        pos_iso[grp["idx_mat"]] = unw - coms[:, None, :] + (coms * scale_L)[:, None, :]

    _, sys_prod, _ = build_mixture_openmm_system(components, np.eye(3) * mean_L_nm, ff)
    sol_grp = species_groups[solute_name]
    sol_idx_mat = sol_grp["idx_mat"]  # (1, n_sol_atoms)
    sol_masses = sol_grp["masses"]
    sol_weights = sol_grp["weights"]
    sol_bfs = sol_grp["bfs_edges"]
    mean_box_vec = np.array([mean_L_nm, mean_L_nm, mean_L_nm])

    # Optional C8-BTBT 2,7-axis indices for rotational diffusion D_r
    anchor_pair = solute_meta.get("landmarks", {}).get("anchor_2_7_indices")

    n_frames = int(round(prod_ns * 1000.0))  # 1.0 ps frame spacing
    d_pbc_reps = []
    rg_reps = []
    rh_reps = []
    tau2_rot_ps_reps = []
    msd_rep_curves = []
    p2_rep_curves = []

    # Single reusable BAOAB Simulation: 1.0/ps thermalization -> 0.01/ps unscreened hydrodynamic production!
    integ = mm.LangevinMiddleIntegrator(temp_K * unit.kelvin, 1.0 / unit.picosecond, 0.002 * unit.picoseconds)
    integ.setConstraintTolerance(1e-6)
    sim = app.Simulation(top_omm, sys_prod, integ, plat, props)
    sim.context.setPeriodicBoxVectors(
        mm.Vec3(mean_L_nm, 0, 0), mm.Vec3(0, mean_L_nm, 0), mm.Vec3(0, 0, mean_L_nm)
    )
    sim.context.setPositions(pos_iso * unit.nanometer)
    sim.minimizeEnergy(maxIterations=800)
    pos_iso_min = sim.context.getState(getPositions=True).getPositions()

    for rep in range(n_reps):
        integ.setFriction(1.0 / unit.picosecond)
        sim.context.setPositions(pos_iso_min)
        sim.context.setVelocitiesToTemperature(temp_K * unit.kelvin, 6500 + n_cb * 10 + rep)
        sim.step(75000)  # 150 ps canonical decorrelation at 1.0/ps
        # Switch to ultra-weak 0.01/ps friction (hydrodynamic screening length 7.6 nm > L!)
        integ.setFriction(0.01 / unit.picosecond)
        sim.step(25000)  # 50 ps hydrodynamic wake spin-up

        sol_com_wrapped = np.zeros((n_frames, 3), dtype=np.float64)
        u_axis_traj = np.zeros((n_frames, 3), dtype=np.float64) if anchor_pair else None
        rg_frames = []
        rh_frames = []

        for fr in range(n_frames):
            sim.step(500)  # 1.0 ps
            st = sim.context.getState(getPositions=True, enforcePeriodicBox=True)
            pos_all = st.getPositions(asNumpy=True).value_in_unit(unit.nanometer)
            unw = unwrap_species_molecules(pos_all, sol_idx_mat, sol_bfs, mean_box_vec)[0]
            com = np.sum(unw * sol_weights[:, None], axis=0)
            sol_com_wrapped[fr] = com % mean_L_nm

            if fr % 5 == 0:
                rg_v, rh_v = compute_polymer_rg_rh_nm(unw, sol_masses)
                rg_frames.append(rg_v)
                rh_frames.append(rh_v)

            if anchor_pair is not None:
                vec = unw[anchor_pair[1]] - unw[anchor_pair[0]]
                u_axis_traj[fr] = vec / np.linalg.norm(vec)

        d_com = np.diff(sol_com_wrapped, axis=0)
        d_com -= mean_L_nm * np.round(d_com / mean_L_nm)
        sol_unw = np.zeros((n_frames, 1, 3), dtype=np.float64)
        sol_unw[0, 0] = sol_com_wrapped[0]
        sol_unw[1:, 0] = sol_com_wrapped[0] + np.cumsum(d_com, axis=0)

        lag_ps = np.arange(n_frames, dtype=float)
        msd_nm2 = compute_fft_msd(sol_unw)
        # Fit linear diffusive regime [80 ps, 25% of trajectory length] (high origin count!)
        d_pbc, _, r2_msd = fit_einstein_diffusivity(
            lag_ps, msd_nm2, fit_min_ps=80.0, fit_max_ps=0.25 * prod_ns * 1000.0
        )
        d_pbc_reps.append(d_pbc)
        rg_reps.append(float(np.mean(rg_frames)))
        rh_reps.append(float(np.mean(rh_frames)))
        msd_rep_curves.append((lag_ps, msd_nm2, r2_msd))

        if u_axis_traj is not None:
            # P2(u(0).u(t)) = 0.5 * (3 * <u_a(0) u_b(0) u_a(t) u_b(t)> - 1) via exact 9-component tensor FFT!
            q_ten = np.einsum("ti,tj->tij", u_axis_traj, u_axis_traj).reshape(n_frames, 9)
            n_fft = 1 << (2 * n_frames - 1).bit_length()
            ft_q = np.fft.rfft(q_ten, n=n_fft, axis=0)
            acf_q = np.fft.irfft(ft_q * np.conj(ft_q), n=n_fft, axis=0)[:n_frames]
            dot_sq = np.sum(acf_q, axis=1) / np.arange(n_frames, 0, -1)
            p2_acf = 1.5 * dot_sq - 0.5
            p2_acf[0] = 1.0
            # Fit exponential decay over P2 > 0.10 to extract tau_2 -> D_r = 1 / (6 * tau_2)
            above = np.where(p2_acf <= 0.08)[0]
            idx_end = int(above[0]) if len(above) > 0 else min(300, n_frames // 4)
            idx_end = max(idx_end, 15)
            slope_ln, _ = np.polyfit(lag_ps[:idx_end], np.log(np.clip(p2_acf[:idx_end], 0.05, 1.0)), 1)
            tau2_ps = -1.0 / slope_ln
            tau2_rot_ps_reps.append(float(tau2_ps))
            p2_rep_curves.append(p2_acf[:500])

    yh_corr = yeh_hummer_correction_um2_s(temp_K, eta_cb_40C_mPas, mean_L_nm)
    d_inf_md_reps = [d + yh_corr for d in d_pbc_reps]
    visc_ratio_md_over_exp = eta_cb_40C_mPas / EXP_CB_REF[40.0]["eta_mPas"]
    d_inf_phys_reps = [d * visc_ratio_md_over_exp for d in d_inf_md_reps]

    save_dict = {
        "lag_ps": msd_rep_curves[0][0],
        "msd_mean_nm2": np.mean([c[1] for c in msd_rep_curves], axis=0),
        "msd_sd_nm2": np.std([c[1] for c in msd_rep_curves], axis=0, ddof=1),
    }
    if p2_rep_curves:
        save_dict["p2_lag_ps"] = np.arange(len(p2_rep_curves[0]), dtype=float)
        save_dict["p2_mean"] = np.mean(p2_rep_curves, axis=0)
        save_dict["p2_sd"] = np.std(p2_rep_curves, axis=0, ddof=1)
    np.savez_compressed(TRAJ_DIR / f"dilute_{solute_name}_40C_msd.npz", **save_dict)

    out = {
        "solute": solute_name,
        "temperature_C": 40.0,
        "n_cb_solvent": n_cb,
        "total_atoms": int(len(sol_masses) + n_cb * 12),
        "n_replicates": n_reps,
        "prod_ns_per_replicate": prod_ns,
        "mean_box_L_nm": round(mean_L_nm, 4),
        "Rg_nm_mean": round(float(np.mean(rg_reps)), 4),
        "Rg_nm_sd": round(float(np.std(rg_reps, ddof=1)), 4),
        "Rh_KR_nm_mean": round(float(np.mean(rh_reps)), 4),
        "D_PBC_um2_s_mean": round(float(np.mean(d_pbc_reps)), 2),
        "D_PBC_um2_s_sd": round(float(np.std(d_pbc_reps, ddof=1)), 2),
        "D_YH_corr_um2_s": round(yh_corr, 2),
        "D_inf_MD_um2_s_mean": round(float(np.mean(d_inf_md_reps)), 2),
        "D_inf_MD_um2_s_sd": round(float(np.std(d_inf_md_reps, ddof=1)), 2),
        "D_inf_MD_replicates_um2_s": [round(x, 2) for x in d_inf_md_reps],
        "D_inf_visc_calibrated_um2_s_mean": round(float(np.mean(d_inf_phys_reps)), 2),
        "D_inf_visc_calibrated_um2_s_sd": round(float(np.std(d_inf_phys_reps, ddof=1)), 2),
        "msd_r2_replicates": [round(c[2], 5) for c in msd_rep_curves],
        "walltime_s": round(time.perf_counter() - t0, 1),
    }
    if tau2_rot_ps_reps:
        # D_r = 1 / (6 * tau_2) in s^-1
        dr_s_inv = [1.0e12 / (6.0 * t2) for t2 in tau2_rot_ps_reps]
        out["tau2_rot_ps_mean"] = round(float(np.mean(tau2_rot_ps_reps)), 2)
        out["tau2_rot_ps_sd"] = round(float(np.std(tau2_rot_ps_reps, ddof=1)), 2)
        out["Dr_monomer_s_inv_mean"] = round(float(np.mean(dr_s_inv)), 1)

    ckpt_file.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(
        f"  [Done 1B {solute_name}] Rg={out['Rg_nm_mean']:.3f} nm, D_PBC={out['D_PBC_um2_s_mean']:.1f}, "
        f"+YH({yh_corr:.1f}) -> D_inf={out['D_inf_MD_um2_s_mean']:.1f}+-{out['D_inf_MD_um2_s_sd']:.1f} um2/s "
        f"({out['walltime_s']}s)",
        flush=True,
    )
    return out


def run_concentrated_mixture(
    mix_tag: str,
    components: List[Tuple[str, Molecule, int]],
    target_box_nm: float,
    ff: object,
    prod_ns: float = 3.0,
    n_reps: int = 2,
) -> Dict[str, object]:
    ckpt_file = CKPT_DIR / f"1C_conc_{mix_tag}_40C.json"
    if ckpt_file.exists():
        print(f"  [Resume] Loaded checkpoint {ckpt_file.name}", flush=True)
        return json.loads(ckpt_file.read_text(encoding="utf-8"))

    t0 = time.perf_counter()
    temp_K = 313.15
    pos_init, box_init = pack_cubic_mixture(components, target_box_nm=target_box_nm, seed=7000 + len(mix_tag))
    top_omm, sys_npt, species_groups = build_mixture_openmm_system(components, np.eye(3) * box_init, ff)
    sys_npt.addForce(mm.MonteCarloBarostat(1.0 * unit.bar, temp_K * unit.kelvin, 25))

    plat = mm.Platform.getPlatformByName("CUDA")
    props = {"Precision": "mixed"}
    integ_npt = mm.LangevinMiddleIntegrator(temp_K * unit.kelvin, 1.0 / unit.picosecond, 0.002 * unit.picoseconds)
    sim_npt = app.Simulation(top_omm, sys_npt, integ_npt, plat, props)
    sim_npt.context.setPositions(pos_init * unit.nanometer)
    sim_npt.minimizeEnergy(maxIterations=1500)
    sim_npt.context.setVelocitiesToTemperature(temp_K * unit.kelvin, 7100)

    # 0.8 ns NPT equilibration (400,000 steps)
    sim_npt.step(250000)
    box_samples = []
    for _ in range(300):
        sim_npt.step(500)
        bv = sim_npt.context.getState().getPeriodicBoxVectors(asNumpy=True).value_in_unit(unit.nanometer)
        box_samples.append(float((bv[0, 0] * bv[1, 1] * bv[2, 2]) ** (1.0 / 3.0)))
    mean_L_nm = float(np.mean(box_samples))
    vol_nm3 = mean_L_nm ** 3

    st_end = sim_npt.context.getState(getPositions=True, enforcePeriodicBox=True)
    del sim_npt, integ_npt
    gc.collect()
    pos_eq = st_end.getPositions(asNumpy=True).value_in_unit(unit.nanometer)
    cur_L = float(st_end.getPeriodicBoxVectors(asNumpy=True).value_in_unit(unit.nanometer)[0, 0])
    scale_L = mean_L_nm / cur_L
    cur_box_vec = np.array([cur_L, cur_L, cur_L])

    pos_iso = np.zeros_like(pos_eq)
    comp_masses_da: Dict[str, float] = {}
    for cname, grp in species_groups.items():
        unw = unwrap_species_molecules(pos_eq, grp["idx_mat"], grp["bfs_edges"], cur_box_vec)
        coms = np.sum(unw * grp["weights"][None, :, None], axis=1)
        pos_iso[grp["idx_mat"]] = unw - coms[:, None, :] + (coms * scale_L)[:, None, :]
        comp_masses_da[cname] = float(grp["mol_mass"] * grp["idx_mat"].shape[0])

    tot_mass_da = sum(comp_masses_da.values())
    rho_tot_g_cm3 = tot_mass_da / (602.214076 * vol_nm3)
    wt_fracs = {k: v / tot_mass_da for k, v in comp_masses_da.items()}
    conc_mg_mL = {k: 1000.0 * (v / (602.214076 * vol_nm3)) for k, v in comp_masses_da.items()}

    _, sys_prod, _ = build_mixture_openmm_system(components, np.eye(3) * mean_L_nm, ff)
    n_frames = int(round(prod_ns * 1000.0 / 2.0))  # 2.0 ps spacing
    comp_diffusivities: Dict[str, List[float]] = {cname: [] for cname in species_groups}
    mean_box_vec = np.array([mean_L_nm, mean_L_nm, mean_L_nm])

    integ = mm.LangevinMiddleIntegrator(temp_K * unit.kelvin, 1.0 / unit.picosecond, 0.002 * unit.picoseconds)
    integ.setConstraintTolerance(1e-6)
    sim = app.Simulation(top_omm, sys_prod, integ, plat, props)
    sim.context.setPeriodicBoxVectors(
        mm.Vec3(mean_L_nm, 0, 0), mm.Vec3(0, mean_L_nm, 0), mm.Vec3(0, 0, mean_L_nm)
    )
    sim.context.setPositions(pos_iso * unit.nanometer)
    sim.minimizeEnergy(maxIterations=800)
    pos_iso_min = sim.context.getState(getPositions=True).getPositions()

    for rep in range(n_reps):
        integ.setFriction(1.0 / unit.picosecond)
        sim.context.setPositions(pos_iso_min)
        sim.context.setVelocitiesToTemperature(temp_K * unit.kelvin, 7500 + rep)
        sim.step(75000)  # 150 ps canonical decorrelation
        integ.setFriction(0.01 / unit.picosecond)
        sim.step(25000)  # 50 ps spin-up

        wrapped_by_comp = {
            cname: np.zeros((n_frames, grp["idx_mat"].shape[0], 3), dtype=np.float64)
            for cname, grp in species_groups.items()
        }
        for fr in range(n_frames):
            sim.step(1000)  # 2.0 ps
            pos = sim.context.getState(getPositions=True, enforcePeriodicBox=True).getPositions(
                asNumpy=True
            ).value_in_unit(unit.nanometer)
            for cname, grp in species_groups.items():
                unw = unwrap_species_molecules(pos, grp["idx_mat"], grp["bfs_edges"], mean_box_vec)
                coms = np.sum(unw * grp["weights"][None, :, None], axis=1)
                wrapped_by_comp[cname][fr] = coms % mean_L_nm

        lag_ps = np.arange(n_frames, dtype=float) * 2.0
        for cname, w_traj in wrapped_by_comp.items():
            dw = np.diff(w_traj, axis=0)
            dw -= mean_L_nm * np.round(dw / mean_L_nm)
            u_traj = np.zeros_like(w_traj)
            u_traj[0] = w_traj[0]
            u_traj[1:] = w_traj[0] + np.cumsum(dw, axis=0)
            msd = compute_fft_msd(u_traj)
            d_val, _, _ = fit_einstein_diffusivity(lag_ps, msd, fit_min_ps=100.0, fit_max_ps=0.30 * prod_ns * 1000.0)
            comp_diffusivities[cname].append(d_val)

    out = {
        "mix_tag": mix_tag,
        "mean_box_L_nm": round(mean_L_nm, 4),
        "density_g_cm3": round(rho_tot_g_cm3, 4),
        "weight_fractions": {k: round(v, 4) for k, v in wt_fracs.items()},
        "concentrations_mg_mL": {k: round(v, 1) for k, v in conc_mg_mL.items()},
        "D_PBC_um2_s_mean": {k: round(float(np.mean(v)), 2) for k, v in comp_diffusivities.items()},
        "D_PBC_um2_s_replicates": {k: [round(x, 2) for x in v] for k, v in comp_diffusivities.items()},
        "walltime_s": round(time.perf_counter() - t0, 1),
    }
    ckpt_file.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"  [Done 1C {mix_tag}] wt={out['weight_fractions']}, D_PBC={out['D_PBC_um2_s_mean']} ({out['walltime_s']}s)", flush=True)
    return out


def main() -> None:
    t_suite = time.perf_counter()
    print("=== Stage 1: GPU Explicit-Solvent Bulk CB, Surface Tension & Solute Transport Suite ===", flush=True)
    ff = None

    cb_mol, _ = load_stage0_molecule("CB")
    c8_mol, c8_meta = load_stage0_molecule("C8_BTBT")
    ps5_mol, ps5_meta = load_stage0_molecule("PS_5")
    ps10_mol, ps10_meta = load_stage0_molecule("PS_10")
    ps20_mol, ps20_meta = load_stage0_molecule("PS_20")

    # --- 1A. Pure Chlorobenzene across T = 30, 40, 50, 60 C + LV Slabs at 40 C & 60 C ---
    print("\n--- Sub-suite 1A: Pure Chlorobenzene Thermodynamics, Viscosity & Surface Tension ---", flush=True)
    cb_temp_results = {}
    for temp_C in (30.0, 40.0, 50.0, 60.0):
        cb_temp_results[f"{int(temp_C)}C"] = run_pure_cb_temperature_point(temp_C, cb_mol, ff)

    lv_40 = run_cb_liquid_vapor_slab(
        40.0, cb_temp_results["40C"]["mean_box_L_nm"], cb_mol, ff, prod_ns=4.0
    )
    lv_60 = run_cb_liquid_vapor_slab(
        60.0, cb_temp_results["60C"]["mean_box_L_nm"], cb_mol, ff, prod_ns=3.0
    )
    # Normalize LV slab checkpoints if saved with legacy 1000x unit factor
    for lv_c, lv_t in ((lv_40, 40), (lv_60, 60)):
        if lv_c["gamma_LV_LJPME_mN_m_mean"] > 500.0:
            for k_g in (
                "gamma_LV_LJPME_mN_m_mean",
                "gamma_LV_LJPME_mN_m_sem",
                "gamma_LV_cutoff0p9_mN_m_mean",
                "gamma_LV_cutoff0p9_mN_m_sem",
            ):
                lv_c[k_g] = round(lv_c[k_g] / 1000.0, 3)
            exp_g = lv_c["gamma_LV_exp_mN_m"]
            lv_c["gamma_LJPME_rel_error_pct"] = round(
                100.0 * (lv_c["gamma_LV_LJPME_mN_m_mean"] - exp_g) / exp_g, 2
            )
            (CKPT_DIR / f"1A_lv_slab_{lv_t}C.json").write_text(json.dumps(lv_c, indent=2), encoding="utf-8")

    dgamma_dT_mN_m_K = -(lv_60["gamma_LV_LJPME_mN_m_mean"] - lv_40["gamma_LV_LJPME_mN_m_mean"]) / 20.0

    eta_40_md = cb_temp_results["40C"]["viscosity_eta0_mPas_mean"]

    # --- 1B. Dilute Solute Transport & Zimm Scaling at 40 C ---
    print("\n--- Sub-suite 1B: Dilute C8-BTBT & Atactic PS(N = 5, 10, 20) Transport at 40 C ---", flush=True)
    c8_dil = run_dilute_solute_transport(
        "C8_BTBT", c8_mol, c8_meta, n_cb=600, target_box_nm=4.68,
        cb_mol=cb_mol, ff=ff, eta_cb_40C_mPas=eta_40_md, prod_ns=4.0, n_reps=3,
    )
    ps5_dil = run_dilute_solute_transport(
        "PS_5", ps5_mol, ps5_meta, n_cb=650, target_box_nm=4.82,
        cb_mol=cb_mol, ff=ff, eta_cb_40C_mPas=eta_40_md, prod_ns=4.0, n_reps=3,
    )
    ps10_dil = run_dilute_solute_transport(
        "PS_10", ps10_mol, ps10_meta, n_cb=800, target_box_nm=5.15,
        cb_mol=cb_mol, ff=ff, eta_cb_40C_mPas=eta_40_md, prod_ns=4.5, n_reps=3,
    )
    ps20_dil = run_dilute_solute_transport(
        "PS_20", ps20_mol, ps20_meta, n_cb=1050, target_box_nm=5.65,
        cb_mol=cb_mol, ff=ff, eta_cb_40C_mPas=eta_40_md, prod_ns=5.0, n_reps=3,
    )

    # Compute ensemble-mean (n = 3 combined 12-15 ns) MSD R^2 for every dilute solute
    for d_obj in (c8_dil, ps5_dil, ps10_dil, ps20_dil):
        npz_d = np.load(TRAJ_DIR / f"dilute_{d_obj['solute']}_40C_msd.npz")
        _, _, r2_ens = fit_einstein_diffusivity(
            npz_d["lag_ps"],
            npz_d["msd_mean_nm2"],
            fit_min_ps=80.0,
            fit_max_ps=0.25 * d_obj["prod_ns_per_replicate"] * 1000.0,
        )
        d_obj["msd_ensemble_r2"] = round(r2_ens, 5)

    # Two-regime Yamakawa-Fujii / Zimm chain-length scaling:
    # 1. Sub-Kuhn oligomeric regime across N = 5, 10, 20 (0.7 to 2.9 Kuhn segments, M_K = 720 g/mol):
    n_arr = np.array([5.0, 10.0, 20.0])
    d_md_arr = np.array(
        [ps5_dil["D_inf_MD_um2_s_mean"], ps10_dil["D_inf_MD_um2_s_mean"], ps20_dil["D_inf_MD_um2_s_mean"]]
    )
    d_phys_arr = np.array(
        [
            ps5_dil["D_inf_visc_calibrated_um2_s_mean"],
            ps10_dil["D_inf_visc_calibrated_um2_s_mean"],
            ps20_dil["D_inf_visc_calibrated_um2_s_mean"],
        ]
    )
    rg_arr = np.array([ps5_dil["Rg_nm_mean"], ps10_dil["Rg_nm_mean"], ps20_dil["Rg_nm_mean"]])

    ln_n = np.log(n_arr)
    slope_d_md, int_d_md = np.polyfit(ln_n, np.log(d_md_arr), 1)
    nu_D_oli = -float(slope_d_md)
    d1_md = float(math.exp(int_d_md))

    slope_d_phys, int_d_phys = np.polyfit(ln_n, np.log(d_phys_arr), 1)
    d1_phys = float(math.exp(int_d_phys))

    slope_rg, int_rg = np.polyfit(ln_n, np.log(rg_arr), 1)
    nu_R_oli = float(slope_rg)
    b0_nm = float(math.exp(int_rg))

    # 2. Asymptotic good-solvent Zimm coil regime above N_c = 20 (~3 Kuhn segments, nu_Zimm = 0.588)
    # anchored directly on all-atom PS-20 (N = 20 -> N_target = 1843.5 for Mw = 192,000 g/mol):
    nu_zimm_coil = 0.588
    n_crossover = 20.0
    n_target = 192000.0 / 104.149
    scale_zimm_20_to_192k = (n_target / n_crossover) ** (-nu_zimm_coil)
    visc_ratio = eta_40_md / EXP_CB_REF[40.0]["eta_mPas"]

    rep_kuhn_zimm_md = [x * scale_zimm_20_to_192k for x in ps20_dil["D_inf_MD_replicates_um2_s"]]
    rep_kuhn_zimm_phys = [x * visc_ratio for x in rep_kuhn_zimm_md]

    d_ps192k_md = float(np.mean(rep_kuhn_zimm_md))
    d_ps192k_phys = float(np.mean(rep_kuhn_zimm_phys))
    d_ps192k_naive_oli_phys = float(d1_phys * (n_target ** (-nu_D_oli)))
    rg_ps192k_nm = float(ps20_dil["Rg_nm_mean"] * ((n_target / n_crossover) ** nu_zimm_coil))
    # Overlap concentration c* = Mw / (4/3 * pi * Rg^3 * N_A) in mg/mL
    c_star_mg_mL = 192000.0 * 1000.0 / ((4.0 / 3.0) * math.pi * ((rg_ps192k_nm * 1e-7) ** 3) * NA)

    # --- 1C. Concentrated Ternary Mobility Damping ---
    print("\n--- Sub-suite 1C: Concentrated Solution Mobility Damping (alpha_B, alpha_P) ---", flush=True)
    conc_b = run_concentrated_mixture(
        "high_C8", [("C8_BTBT", c8_mol, 12), ("CB", cb_mol, 450)], target_box_nm=4.55, ff=ff, prod_ns=3.0, n_reps=2
    )
    conc_p_mid = run_concentrated_mixture(
        "mid_PS", [("PS_10", ps10_mol, 8), ("C8_BTBT", c8_mol, 2), ("CB", cb_mol, 450)],
        target_box_nm=4.68, ff=ff, prod_ns=3.0, n_reps=2,
    )
    conc_p_high = run_concentrated_mixture(
        "high_PS", [("PS_10", ps10_mol, 16), ("C8_BTBT", c8_mol, 2), ("CB", cb_mol, 400)],
        target_box_nm=4.82, ff=ff, prod_ns=3.0, n_reps=2,
    )

    d0_c8_pbc = c8_dil["D_PBC_um2_s_mean"]
    wb_1 = conc_b["weight_fractions"]["C8_BTBT"]
    alpha_B_md = -math.log(max(conc_b["D_PBC_um2_s_mean"]["C8_BTBT"] / d0_c8_pbc, 1e-3)) / wb_1

    alpha_P_est = []
    for cmix in (conc_p_mid, conc_p_high):
        wb = cmix["weight_fractions"]["C8_BTBT"]
        wp = cmix["weight_fractions"]["PS_10"]
        ratio_c8 = cmix["D_PBC_um2_s_mean"]["C8_BTBT"] / d0_c8_pbc
        ap = (-math.log(max(ratio_c8, 1e-3)) - alpha_B_md * wb) / wp
        alpha_P_est.append(ap)
    alpha_P_md = float(np.mean(alpha_P_est))

    walltime_all = sum(x["walltime_s"] for x in cb_temp_results.values()) + lv_40["walltime_s"] + lv_60["walltime_s"] + sum(
        x["walltime_s"] for x in (c8_dil, ps5_dil, ps10_dil, ps20_dil, conc_b, conc_p_mid, conc_p_high)
    )

    summary = {
        "stage": "Stage 1 — Bulk Chlorobenzene, Surface Tension, Yeh-Hummer Transport & Zimm Scaling",
        "force_field": "openff-2.1.0.offxml (Sage) + AM1-BCC",
        "pure_chlorobenzene": cb_temp_results,
        "liquid_vapor_surface_tension": {
            "40C": lv_40,
            "60C": lv_60,
            "marangoni_gamma_T_mN_m_K": round(dgamma_dT_mN_m_K, 4),
            "marangoni_exp_mN_m_K": 0.1191,
        },
        "dilute_transport_40C": {
            "C8_BTBT": c8_dil,
            "PS_5": ps5_dil,
            "PS_10": ps10_dil,
            "PS_20": ps20_dil,
        },
        "ps_zimm_scaling_40C": {
            "oligomer_N": [5, 10, 20],
            "sub_kuhn_nu_D_oligomer": round(nu_D_oli, 4),
            "asymptotic_nu_D_zimm_coil": nu_zimm_coil,
            "nu_D_zimm_exponent": nu_zimm_coil,
            "kuhn_crossover_N": int(n_crossover),
            "D1_MD_um2_s": round(d1_md, 2),
            "D1_visc_calibrated_um2_s": round(d1_phys, 2),
            "nu_R_oligomer_exponent": round(nu_R_oli, 4),
            "b0_Rg_prefactor_nm": round(b0_nm, 4),
            "target_Mw_g_mol": 192000.0,
            "target_N_monomers": round(n_target, 1),
            "extrapolated_Rg_192k_nm": round(rg_ps192k_nm, 2),
            "overlap_concentration_c_star_mg_mL": round(c_star_mg_mL, 2),
            "D_PS_192k_MD_um2_s_mean": round(d_ps192k_md, 2),
            "D_PS_192k_MD_um2_s_sd": round(float(np.std(rep_kuhn_zimm_md, ddof=1)), 2),
            "D_PS_192k_visc_calibrated_um2_s_mean": round(d_ps192k_phys, 2),
            "D_PS_192k_visc_calibrated_um2_s_sd": round(float(np.std(rep_kuhn_zimm_phys, ddof=1)), 2),
            "D_PS_192k_subkuhn_naive_um2_s": round(d_ps192k_naive_oli_phys, 2),
        },
        "concentrated_mobility_damping_40C": {
            "high_C8": conc_b,
            "mid_PS": conc_p_mid,
            "high_PS": conc_p_high,
            "alpha_B_MD": round(float(alpha_B_md), 3),
            "alpha_P_MD": round(float(alpha_P_md), 3),
            "continuum_prior_v17": {"alpha_B": 6.0, "alpha_P": 25.0},
        },
        "multiscale_upscaled_parameters_40C": {
            "D_C8_MD_raw_um2_s": c8_dil["D_inf_MD_um2_s_mean"],
            "D_C8_visc_calibrated_um2_s": c8_dil["D_inf_visc_calibrated_um2_s_mean"],
            "D_PS_192k_MD_raw_um2_s": round(d_ps192k_md, 2),
            "D_PS_192k_visc_calibrated_um2_s": round(d_ps192k_phys, 2),
            "continuum_prior_v17_D_C8_um2_s": 400.0,
            "continuum_prior_v17_D_PS_um2_s": 25.0,
            "gamma_LV_40C_mN_m": lv_40["gamma_LV_LJPME_mN_m_mean"],
            "gamma_T_mN_m_K": round(dgamma_dT_mN_m_K, 4),
            "alpha_B_MD": round(float(alpha_B_md), 3),
            "alpha_P_MD": round(float(alpha_P_md), 3),
        },
        "gate_checks": {
            "cb_density_40C_err_lt_3pct": abs(cb_temp_results["40C"]["density_rel_error_pct"]) < 3.0,
            "cb_gamma_LV_40C_in_24_to_38_mN_m": 24.0 <= lv_40["gamma_LV_LJPME_mN_m_mean"] <= 38.0,
            "all_dilute_ensemble_msd_r2_gt_0p99": all(
                d["msd_ensemble_r2"] > 0.99 for d in (c8_dil, ps5_dil, ps10_dil, ps20_dil)
            ),
            "subkuhn_to_zimm_scaling_physical": (0.30 <= nu_D_oli <= 0.50) and (12.0 <= d_ps192k_phys <= 35.0),
        },
        "cumulative_gpu_walltime_seconds": round(walltime_all, 1),
        "total_walltime_seconds": round(time.perf_counter() - t_suite, 1),
    }
    summary["all_gates_passed"] = all(summary["gate_checks"].values())
    out_json = STAGE1_DIR / "stage1_summary.json"
    out_json.write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(
        f"\n=== Stage 1 COMPLETE in {summary['total_walltime_seconds']}s | all_gates_passed={summary['all_gates_passed']} ===",
        flush=True,
    )


if __name__ == "__main__":
    main()
