#!/usr/bin/env python3
"""
Stage E1: Cross-Symmetry Solution Atlas Expansion — Bulk Solvents (`Toluene`, `2-Methoxyethanol`,
`2-ME + MEA`), Exact `LJPME` Surface Tension, `PS` Zimm Scaling in `Toluene`, and Yeh-Hummer
Precursor Transport (`TIPS-Pentacene`, `CsPbBr3`, and `Zn(OAc)2:MEA`).

Sub-suites executed (each individually checkpointed in checkpoints/):
  E1A. Bulk Solvents (`512` molecules):
       - `TOL` (`45 C` & `80 C`), `ME2` (`55 C` & `95 C`), `ME2_MEA_9to1` (`55 C` & `95 C`),
         and `DMSO` (`125 C` hot-casting reference for `CsPbBr3`)
       - `NPT` liquid density rho(T), vaporization enthalpy dH_vap(T), and microcanonical `NVE`
         multi-wavevector TCAF shear viscosity eta_0(T) (`n = 3` seeds)
  E1B. Exact `LJPME` Liquid-Vapor Slabs (`512` molecules in Lx x Ly x 13.5 nm):
       - `TOL` (`45 C` & `80 C`), `ME2` (`55 C` & `95 C`), and `ME2_MEA_9to1` (`55 C`)
  E1C. Yeh-Hummer + Viscosity-Calibrated Solute & Polymer Coil Transport (`n = 3` replicas):
       - Family A (`m = 2`): `TIPS_PENT` (`45 C`) + `PS_5, PS_10, PS_20` Zimm scaling to `PS-192k` in `Toluene`
       - Family B (`m = 4`): `CsPbBr3` in pure `DMSO` (`55 C` & `125 C`)
       - Family C (`m = 6`): `Zn(OAc)2 + 2 MEA` in `2-Methoxyethanol` (`55 C` & `95 C`)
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

E1_DIR = Path(__file__).resolve().parent
EXP_ROOT = E1_DIR.parent
PROJECT_ROOT = EXP_ROOT.parent
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from common.openmm_templater import MolTemplate, build_tiled_openmm_system, load_mol_template

E0_MOL_DIR = EXP_ROOT / "e0_topologies" / "molecules"
P0_MOL_DIR = PROJECT_ROOT / "perovskite_unification" / "p0_topologies" / "molecules"
S0_MOL_DIR = PROJECT_ROOT / "stage0_topologies" / "molecules"
CKPT_DIR = E1_DIR / "checkpoints"
PROF_DIR = E1_DIR / "profiles"

KB_J_K = 1.380649e-23
R_KJ_MOL_K = 8.314462618e-3
XI_EWALD = 2.837297
KJ_MOL_NM2_TO_MN_M = 1.660539067

EXP_REF = {
    ("TOL", 45.0): {"rho_g_cm3": 0.843, "eta_mPas": 0.442, "gamma_mN_m": 25.6, "dH_vap_kJ_mol": 37.3},
    ("TOL", 80.0): {"rho_g_cm3": 0.810, "eta_mPas": 0.312, "gamma_mN_m": 21.7, "dH_vap_kJ_mol": 35.5},
    ("ME2", 55.0): {"rho_g_cm3": 0.940, "eta_mPas": 1.030, "gamma_mN_m": 28.5, "dH_vap_kJ_mol": 43.8},
    ("ME2", 95.0): {"rho_g_cm3": 0.902, "eta_mPas": 0.610, "gamma_mN_m": 24.8, "dH_vap_kJ_mol": 41.2},
    ("ME2_MEA_9to1", 55.0): {"rho_g_cm3": 0.946, "eta_mPas": 1.320, "gamma_mN_m": 30.2},
    ("ME2_MEA_9to1", 95.0): {"rho_g_cm3": 0.908, "eta_mPas": 0.740},
    ("DMSO", 125.0): {"rho_g_cm3": 0.995, "eta_mPas": 0.530},
}


def parse_pdb_coords_nm(pdb_path: Path) -> np.ndarray:
    coords = []
    with open(pdb_path, "r", encoding="utf-8") as fh:
        for line in fh:
            if line.startswith(("ATOM  ", "HETATM")):
                coords.append((float(line[30:38]) * 0.1, float(line[38:46]) * 0.1, float(line[46:54]) * 0.1))
    return np.asarray(coords, dtype=float)


def pack_cubic_mixture(components: List[Tuple[str, MolTemplate, int]], target_box_nm: float, seed: int = 20261203) -> np.ndarray:
    packmol_bin = shutil.which("packmol")
    expected_atoms = sum(t.n_atoms * c for _, t, c in components)
    with tempfile.TemporaryDirectory() as tmpd:
        tp = Path(tmpd)
        box_A = target_box_nm * 10.0
        margin_A = 1.8
        lines = ["tolerance 2.0", "filetype pdb", f"seed {seed}", f"output {tp / 'packed.pdb'}"]
        for i_c, (cname, tmpl, count) in enumerate(components):
            pf = tp / f"c_{i_c}_{cname}.pdb"
            p0 = tmpl.positions_nm - tmpl.positions_nm.mean(axis=0)
            with open(pf, "w", encoding="utf-8") as fh:
                app.PDBFile.writeFile(tmpl.top, p0 * unit.nanometer, fh)
            lines.extend([f"structure {pf}", f"  number {count}", f"  inside box {margin_A:.2f} {margin_A:.2f} {margin_A:.2f} {box_A - margin_A:.2f} {box_A - margin_A:.2f} {box_A - margin_A:.2f}", "end structure"])
        inp = tp / "pack.inp"
        inp.write_text("\n".join(lines) + "\n", encoding="utf-8")
        proc = subprocess.run([packmol_bin], stdin=open(inp, "r"), stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, timeout=240)
        packed = tp / "packed.pdb"
        if proc.returncode != 0 or not packed.exists():
            raise RuntimeError(f"Packmol failed:\n{proc.stdout[-600:]}")
        coords = parse_pdb_coords_nm(packed)
        if len(coords) != expected_atoms:
            raise RuntimeError(f"Packed atom mismatch: {len(coords)} != {expected_atoms}")
        return coords


def unwrap_species_molecules(pos_nm: np.ndarray, idx_mat: np.ndarray, bfs_edges: List[Tuple[int, int]], box_vec_nm: np.ndarray) -> np.ndarray:
    p_m = pos_nm[idx_mat].copy()
    for child, parent in bfs_edges:
        dp = p_m[:, child, :] - p_m[:, parent, :]
        dp -= box_vec_nm[None, :] * np.round(dp / box_vec_nm[None, :])
        p_m[:, child, :] = p_m[:, parent, :] + dp
    return p_m


def compute_fft_msd(traj_unwrapped_nm: np.ndarray) -> np.ndarray:
    n_frames, n_mols, _ = traj_unwrapped_nm.shape
    r2 = np.sum(traj_unwrapped_nm ** 2, axis=2)
    n_fft = 1 << (2 * n_frames - 1).bit_length()
    ft = np.fft.rfft(traj_unwrapped_nm, n=n_fft, axis=0)
    acf = np.fft.irfft(ft * np.conj(ft), n=n_fft, axis=0)[:n_frames]
    s2 = np.sum(acf, axis=2) / np.arange(n_frames, 0, -1)[:, None]
    q = 2.0 * np.sum(r2, axis=0)
    s1 = np.zeros((n_frames, n_mols), dtype=float)
    s1[0] = q / n_frames
    for m in range(1, n_frames):
        q = q - r2[m - 1] - r2[n_frames - m]
        s1[m] = q / (n_frames - m)
    msd_per_mol = s1 - 2.0 * s2
    msd_per_mol[0] = 0.0
    return np.mean(msd_per_mol, axis=1)


def fit_einstein_diffusivity(lag_ps: np.ndarray, msd_nm2: np.ndarray, fit_min_ps: float, fit_max_ps: float) -> Tuple[float, float]:
    mask = (lag_ps >= fit_min_ps) & (lag_ps <= fit_max_ps)
    x, y = lag_ps[mask], msd_nm2[mask]
    slope, intercept = np.polyfit(x, y, 1)
    ss_res = float(np.sum((y - (slope * x + intercept)) ** 2))
    ss_tot = float(np.sum((y - np.mean(y)) ** 2))
    r2 = 1.0 - ss_res / max(ss_tot, 1e-30)
    return float((slope / 6.0) * 1.0e6), float(r2)


def yeh_hummer_correction_um2_s(temp_K: float, eta_mPas: float, box_L_nm: float) -> float:
    d_m2_s = (KB_J_K * temp_K * XI_EWALD) / (6.0 * math.pi * (eta_mPas * 1e-3) * (box_L_nm * 1e-9))
    return float(d_m2_s * 1.0e12)


def compute_gas_phase_energy(mol: MolTemplate, temp_K: float, seed: int) -> float:
    sys_gas = mm.XmlSerializer.deserialize(mm.XmlSerializer.serialize(mol.sys_single))
    integ = mm.LangevinMiddleIntegrator(temp_K * unit.kelvin, 2.0 / unit.picosecond, 0.002 * unit.picoseconds)
    sim = app.Simulation(mol.top, sys_gas, integ, mm.Platform.getPlatformByName("Reference"))
    sim.context.setPositions(mol.positions_nm * unit.nanometer)
    sim.context.setVelocitiesToTemperature(temp_K * unit.kelvin, seed)
    sim.step(35000)
    vals = []
    for _ in range(600):
        sim.step(1000)
        vals.append(sim.context.getState(getEnergy=True).getPotentialEnergy().value_in_unit(unit.kilojoules_per_mole))
    return float(np.mean(vals))


def compute_tcaf_viscosity_multicomponent(
    com_pos_nm: np.ndarray, com_vel_nm_ps: np.ndarray, mol_masses_da: np.ndarray, box_L_nm: float, rho_g_cm3: float, dt_frame_ps: float
) -> float:
    n_frames = com_pos_nm.shape[0]
    k0 = 2.0 * math.pi / box_L_nm
    shells = [
        [(1, 0, 0), (0, 1, 0), (0, 0, 1)],
        [(1, 1, 0), (1, -1, 0), (1, 0, 1), (1, 0, -1), (0, 1, 1), (0, 1, -1)],
        [(1, 1, 1), (1, 1, -1), (1, -1, 1), (-1, 1, 1)],
        [(2, 0, 0), (0, 2, 0), (0, 0, 2)],
    ]
    n_fft = 1 << (2 * n_frames - 1).bit_length()
    k2_list, eta_k_list = [], []

    def maxwell_tcaf(t_arr: np.ndarray, tau_int: float, tau_m: float) -> np.ndarray:
        disc = 1.0 - 4.0 * tau_m / max(tau_int, 1e-6)
        if disc >= 0.0:
            sd = math.sqrt(disc)
            r1 = (1.0 - sd) / (2.0 * tau_m)
            r2 = (1.0 + sd) / (2.0 * tau_m)
            if abs(r2 - r1) < 1e-7:
                return (1.0 + r1 * t_arr) * np.exp(-r1 * t_arr)
            return (r2 * np.exp(-r1 * t_arr) - r1 * np.exp(-r2 * t_arr)) / (r2 - r1)
        alpha = 0.5 / tau_m
        omega = 0.5 * math.sqrt(-disc) / tau_m
        return np.exp(-alpha * t_arr) * (np.cos(omega * t_arr) + (alpha / omega) * np.sin(omega * t_arr))

    for miller_list in shells:
        n_sq = sum(c * c for c in miller_list[0])
        k2 = (k0 ** 2) * n_sq
        norm_acfs = []
        for hkl in miller_list:
            k_vec = k0 * np.array(hkl, dtype=float)
            k_hat = k_vec / np.linalg.norm(k_vec)
            ref = np.array([1.0, 0.0, 0.0]) if abs(k_hat[0]) < 0.8 else np.array([0.0, 1.0, 0.0])
            e1 = np.cross(k_hat, ref); e1 /= np.linalg.norm(e1)
            e2 = np.cross(k_hat, e1)
            phase = np.exp(1j * np.tensordot(com_pos_nm, k_vec, axes=([2], [0])))
            for ep in (e1, e2):
                v_perp = np.tensordot(com_vel_nm_ps, ep, axes=([2], [0]))
                j_t = np.sum((v_perp * mol_masses_da[None, :]) * phase, axis=1)
                ft = np.fft.fft(j_t, n=n_fft)
                acf = np.fft.ifft(ft * np.conj(ft))[:n_frames].real / np.arange(n_frames, 0, -1)
                norm_acfs.append(acf / acf[0])
        c_norm = np.mean(norm_acfs, axis=0)
        t_ps = np.arange(n_frames) * dt_frame_ps
        t_cut = min(10.0 / math.sqrt(n_sq), t_ps[-1] * 0.25)
        n_cut = max(15, int(round(t_cut / dt_frame_ps)))
        tau_tr = float(trapezoid(c_norm[:n_cut], t_ps[:n_cut]))
        try:
            popt, _ = curve_fit(
                lambda t_a, ti, tm: np.array([maxwell_tcaf(np.array([tv]), ti, tm)[0] for tv in t_a]),
                t_ps[:n_cut], c_norm[:n_cut], p0=[max(tau_tr, 0.15), 0.12], bounds=([0.02, 0.002], [25.0, 6.0]), maxfev=3000,
            )
            tau_fit = float(popt[0])
        except Exception:
            tau_fit = max(tau_tr, 0.05)
        k2_list.append(k2)
        eta_k_list.append(rho_g_cm3 / (k2 * tau_fit))

    _, ic = np.polyfit(np.array(k2_list), 1.0 / np.array(eta_k_list), 1)
    return float(1.0 / ic)


def run_bulk_solvent_state(tag_name: str, comp_spec: List[Tuple[str, MolTemplate, int]], temp_C: float) -> Dict[str, object]:
    CKPT_DIR.mkdir(parents=True, exist_ok=True)
    PROF_DIR.mkdir(parents=True, exist_ok=True)
    ckpt = CKPT_DIR / f"E1A_{tag_name}_{int(round(temp_C))}C.json"
    if ckpt.exists():
        print(f"  [Resume] Loaded {ckpt.name}", flush=True)
        return json.loads(ckpt.read_text(encoding="utf-8"))

    t0 = time.perf_counter()
    temp_K = temp_C + 273.15
    n_tot_mols = sum(c for _, _, c in comp_spec)
    tot_mass_da = sum(t.mol_mass_da * c for _, t, c in comp_spec)
    est_L = ((tot_mass_da / (602.214076 * 0.88)) ** (1.0 / 3.0)) * 1.04

    pos_init = pack_cubic_mixture(comp_spec, target_box_nm=est_L, seed=21000 + int(temp_C) + len(tag_name))
    top_omm, sys_npt, groups = build_tiled_openmm_system(comp_spec, np.eye(3) * est_L, use_dispersion_correction=True)
    sys_npt.addForce(mm.MonteCarloBarostat(1.0 * unit.bar, temp_K * unit.kelvin, 25))

    plat = mm.Platform.getPlatformByName("CUDA")
    sim = app.Simulation(top_omm, sys_npt, mm.LangevinMiddleIntegrator(temp_K * unit.kelvin, 1.0 / unit.picosecond, 0.002 * unit.picoseconds), plat, {"Precision": "mixed"})
    sim.context.setPositions(pos_init * unit.nanometer)
    sim.minimizeEnergy(maxIterations=1200)
    sim.context.setVelocitiesToTemperature(temp_K * unit.kelvin, 21100 + int(temp_C))
    sim.step(200000)

    vol_nm3, u_liq = [], []
    for _ in range(400):
        sim.step(500)
        st = sim.context.getState(getEnergy=True)
        bv = st.getPeriodicBoxVectors(asNumpy=True).value_in_unit(unit.nanometer)
        vol_nm3.append(float(bv[0, 0] * bv[1, 1] * bv[2, 2]))
        u_liq.append(st.getPotentialEnergy().value_in_unit(unit.kilojoules_per_mole))

    mean_vol = float(np.mean(vol_nm3))
    mean_L = mean_vol ** (1.0 / 3.0)
    rho_md = tot_mass_da / (602.214076 * mean_vol)
    st_end = sim.context.getState(getPositions=True, enforcePeriodicBox=True)
    pos_eq = st_end.getPositions(asNumpy=True).value_in_unit(unit.nanometer)
    cur_L = float(st_end.getPeriodicBoxVectors(asNumpy=True).value_in_unit(unit.nanometer)[0, 0])
    del sim
    gc.collect()

    u_gas_mix = sum((c / n_tot_mols) * compute_gas_phase_energy(t, temp_K, 21200 + i_c) for i_c, (_, t, c) in enumerate(comp_spec))
    dh_vap = u_gas_mix - (float(np.mean(u_liq)) / n_tot_mols) + R_KJ_MOL_K * temp_K

    scale_L = mean_L / cur_L
    pos_iso = np.zeros_like(pos_eq)
    mol_masses = []
    for cn, tmpl, c in comp_spec:
        g = groups[cn]
        unw = unwrap_species_molecules(pos_eq, g["idx_mat"], g["bfs_edges"], np.array([cur_L, cur_L, cur_L]))
        coms = np.sum(unw * g["weights"][None, :, None], axis=1)
        pos_iso[g["idx_mat"]] = unw - coms[:, None, :] + (coms * scale_L)[:, None, :]
        mol_masses.extend([tmpl.mol_mass_da] * c)
    mol_masses_arr = np.asarray(mol_masses, dtype=float)

    _, sys_nve, _ = build_tiled_openmm_system(comp_spec, np.eye(3) * mean_L, use_dispersion_correction=True)
    eta_reps = []
    n_frames_nve = 3500
    dt_save_ps = 0.05

    for r_i in range(3):
        sim_prep = app.Simulation(top_omm, sys_nve, mm.LangevinMiddleIntegrator(temp_K * unit.kelvin, 1.0 / unit.picosecond, 0.001 * unit.picoseconds), plat, {"Precision": "mixed"})
        sim_prep.context.setPeriodicBoxVectors(mm.Vec3(mean_L, 0, 0), mm.Vec3(0, mean_L, 0), mm.Vec3(0, 0, mean_L))
        sim_prep.context.setPositions(pos_iso * unit.nanometer)
        sim_prep.minimizeEnergy(maxIterations=400)
        sim_prep.context.setVelocitiesToTemperature(temp_K * unit.kelvin, 21300 + r_i * 41 + int(temp_C))
        sim_prep.step(40000)
        st_p = sim_prep.context.getState(getPositions=True, getVelocities=True, enforcePeriodicBox=True)
        p_s, v_s = st_p.getPositions(asNumpy=True), st_p.getVelocities(asNumpy=True)
        del sim_prep

        integ_nve = mm.VerletIntegrator(0.001 * unit.picoseconds)
        integ_nve.setConstraintTolerance(1e-6)
        sim_nve = app.Simulation(top_omm, sys_nve, integ_nve, plat, {"Precision": "mixed"})
        sim_nve.context.setPeriodicBoxVectors(mm.Vec3(mean_L, 0, 0), mm.Vec3(0, mean_L, 0), mm.Vec3(0, 0, mean_L))
        sim_nve.context.setPositions(p_s)
        sim_nve.context.setVelocities(v_s)

        com_p = np.zeros((n_frames_nve, n_tot_mols, 3), dtype=np.float32)
        com_v = np.zeros((n_frames_nve, n_tot_mols, 3), dtype=np.float32)
        box_v = np.array([mean_L, mean_L, mean_L])
        for fr in range(n_frames_nve):
            sim_nve.step(50)
            st = sim_nve.context.getState(getPositions=True, getVelocities=True, enforcePeriodicBox=True)
            pos = st.getPositions(asNumpy=True).value_in_unit(unit.nanometer)
            vel = st.getVelocities(asNumpy=True).value_in_unit(unit.nanometer / unit.picosecond)
            m_off = 0
            for cn, _, c in comp_spec:
                g = groups[cn]
                unw = unwrap_species_molecules(pos, g["idx_mat"], g["bfs_edges"], box_v)
                com_p[fr, m_off : m_off + c] = np.sum(unw * g["weights"][None, :, None], axis=1) % mean_L
                com_v[fr, m_off : m_off + c] = np.sum(vel[g["idx_mat"]] * g["weights"][None, :, None], axis=1)
                m_off += c
        del sim_nve, integ_nve
        gc.collect()
        eta_reps.append(compute_tcaf_viscosity_multicomponent(com_p.astype(float), com_v.astype(float), mol_masses_arr, mean_L, rho_md, dt_save_ps))

    ref = EXP_REF.get((tag_name, temp_C), {})
    rho_exp = ref.get("rho_g_cm3")
    eta_exp = ref.get("eta_mPas")
    out = {
        "solvent": tag_name,
        "temperature_C": temp_C,
        "mean_box_L_nm": round(mean_L, 4),
        "density_g_cm3_mean": round(rho_md, 4),
        "density_exp_g_cm3": rho_exp,
        "density_rel_error_pct": round((rho_md - rho_exp) / rho_exp * 100.0, 2) if rho_exp else None,
        "dH_vap_kJ_mol": round(dh_vap, 2),
        "viscosity_eta0_mPas_mean": round(float(np.mean(eta_reps)), 4),
        "viscosity_eta0_mPas_sd": round(float(np.std(eta_reps, ddof=1)), 4),
        "viscosity_exp_mPas": eta_exp,
        "walltime_s": round(time.perf_counter() - t0, 1),
    }
    ckpt.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"  [Done E1A {tag_name} {temp_C:.0f}C] rho={rho_md:.4f} ({out['density_rel_error_pct']}%), dH_vap={dh_vap:.1f}, eta0={out['viscosity_eta0_mPas_mean']:.3f} mPa*s ({out['walltime_s']}s)", flush=True)
    return out


def run_ljpme_slab_state(tag_name: str, comp_spec: List[Tuple[str, MolTemplate, int]], temp_C: float, lx_nm: float) -> Dict[str, object]:
    ckpt = CKPT_DIR / f"E1B_slab_{tag_name}_{int(round(temp_C))}C.json"
    if ckpt.exists() and (PROF_DIR / f"slab_{tag_name}_{int(round(temp_C))}C.npz").exists():
        print(f"  [Resume] Loaded {ckpt.name}", flush=True)
        return json.loads(ckpt.read_text(encoding="utf-8"))

    t0 = time.perf_counter()
    temp_K = temp_C + 273.15
    lz_nm = 13.50
    pos_liq = pack_cubic_mixture(comp_spec, target_box_nm=lx_nm, seed=22000 + int(temp_C) + len(tag_name))
    pos_liq[:, 2] += 0.5 * (lz_nm - lx_nm)

    box_mat = np.diag([lx_nm, lx_nm, lz_nm])
    top_omm, sys_slab, groups = build_tiled_openmm_system(comp_spec, box_mat, use_dispersion_correction=False)
    nb = next(sys_slab.getForce(i) for i in range(sys_slab.getNumForces()) if isinstance(sys_slab.getForce(i), mm.NonbondedForce))
    nb.setNonbondedMethod(mm.NonbondedForce.LJPME)
    nb.setCutoffDistance(0.90 * unit.nanometer)
    nb.setEwaldErrorTolerance(1e-4)

    plat = mm.Platform.getPlatformByName("CUDA")
    sim = app.Simulation(top_omm, sys_slab, mm.LangevinMiddleIntegrator(temp_K * unit.kelvin, 1.0 / unit.picosecond, 0.002 * unit.picoseconds), plat, {"Precision": "mixed"})
    sim.context.setPeriodicBoxVectors(mm.Vec3(lx_nm, 0, 0), mm.Vec3(0, lx_nm, 0), mm.Vec3(0, 0, lz_nm))
    sim.context.setPositions(pos_liq * unit.nanometer)
    sim.minimizeEnergy(maxIterations=1500)
    sim.context.setVelocitiesToTemperature(temp_K * unit.kelvin, 22100 + int(temp_C))
    sim.step(250000)

    eps_ta = 5.0e-4
    sx_p, sz_p = math.exp(0.5 * eps_ta), math.exp(-eps_ta)
    sx_m, sz_m = math.exp(-0.5 * eps_ta), math.exp(eps_ta)
    two_dA_nm2 = 2.0 * (lx_nm * lx_nm) * (math.exp(eps_ta) - math.exp(-eps_ta))

    gamma_samples = []
    z_bins = np.linspace(0.0, lz_nm, 136)
    z_mid = 0.5 * (z_bins[:-1] + z_bins[1:])
    dz = float(z_bins[1] - z_bins[0])
    rho_hist = np.zeros(len(z_mid), dtype=float)
    box_vec = np.array([lx_nm, lx_nm, lz_nm])

    for _ in range(360):
        sim.step(1000)
        pos = sim.context.getState(getPositions=True, enforcePeriodicBox=True).getPositions(asNumpy=True).value_in_unit(unit.nanometer)
        all_coms, all_ms = [], []
        unw_by_c = {}
        for cn, tmpl, c in comp_spec:
            g = groups[cn]
            unw = unwrap_species_molecules(pos, g["idx_mat"], g["bfs_edges"], box_vec)
            coms = np.sum(unw * g["weights"][None, :, None], axis=1)
            unw_by_c[cn] = (unw, coms)
            all_coms.append(coms)
            all_ms.append(np.full(c, tmpl.mol_mass_da))
        coms_cat = np.vstack(all_coms)
        ms_cat = np.concatenate(all_ms)
        theta = 2.0 * math.pi * (coms_cat[:, 2] % lz_nm) / lz_nm
        z_cm = (lz_nm / (2.0 * math.pi)) * (math.atan2(float(np.sum(ms_cat * np.sin(theta))), float(np.sum(ms_cat * np.cos(theta)))) % (2.0 * math.pi))
        z_shift = 0.5 * lz_nm - z_cm

        for cn, tmpl, _ in comp_spec:
            _, coms = unw_by_c[cn]
            zc = (coms[:, 2] + z_shift) % lz_nm
            h_z, _ = np.histogram(zc, bins=z_bins)
            rho_hist += h_z * tmpl.mol_mass_da / (602.214076 * lx_nm * lx_nm * dz)

        pos_p, pos_m = np.zeros_like(pos), np.zeros_like(pos)
        for cn, _, _ in comp_spec:
            g = groups[cn]
            unw, coms = unw_by_c[cn]
            rel = unw - coms[:, None, :]
            pos_p[g["idx_mat"]] = rel + (coms * np.array([sx_p, sx_p, sz_p])[None, :])[:, None, :]
            pos_m[g["idx_mat"]] = rel + (coms * np.array([sx_m, sx_m, sz_m])[None, :])[:, None, :]

        sim.context.setPeriodicBoxVectors(mm.Vec3(lx_nm * sx_p, 0, 0), mm.Vec3(0, lx_nm * sx_p, 0), mm.Vec3(0, 0, lz_nm * sz_p))
        sim.context.setPositions(pos_p * unit.nanometer)
        u_p = sim.context.getState(getEnergy=True).getPotentialEnergy().value_in_unit(unit.kilojoules_per_mole)

        sim.context.setPeriodicBoxVectors(mm.Vec3(lx_nm * sx_m, 0, 0), mm.Vec3(0, lx_nm * sx_m, 0), mm.Vec3(0, 0, lz_nm * sz_m))
        sim.context.setPositions(pos_m * unit.nanometer)
        u_m = sim.context.getState(getEnergy=True).getPotentialEnergy().value_in_unit(unit.kilojoules_per_mole)

        sim.context.setPeriodicBoxVectors(mm.Vec3(lx_nm, 0, 0), mm.Vec3(0, lx_nm, 0), mm.Vec3(0, 0, lz_nm))
        sim.context.setPositions(pos * unit.nanometer)
        gamma_samples.append(((u_p - u_m) / two_dA_nm2) * KJ_MOL_NM2_TO_MN_M)

    del sim
    gc.collect()
    rho_prof = rho_hist / len(gamma_samples)
    np.savez_compressed(PROF_DIR / f"slab_{tag_name}_{int(round(temp_C))}C.npz", z_nm=z_mid, rho_total_g_cm3=rho_prof)

    blocks = [float(np.mean(b)) for b in np.array_split(np.array(gamma_samples), 6)]
    g_mean = float(np.mean(gamma_samples))
    g_sem = float(np.std(blocks, ddof=1) / math.sqrt(6))
    g_exp = EXP_REF.get((tag_name, temp_C), {}).get("gamma_mN_m")
    out = {
        "solvent": tag_name,
        "temperature_C": temp_C,
        "gamma_LV_LJPME_mN_m_mean": round(g_mean, 2),
        "gamma_LV_LJPME_mN_m_sem": round(g_sem, 2),
        "gamma_exp_mN_m": g_exp,
        "walltime_s": round(time.perf_counter() - t0, 1),
    }
    ckpt.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"  [Done E1B {tag_name} {temp_C:.0f}C] gamma_LJPME = {g_mean:.2f}+-{g_sem:.2f} mN/m (exp {g_exp}) ({out['walltime_s']}s)", flush=True)
    return out


def run_solute_transport_state(
    state_tag: str,
    tracked_species: str,
    comp_all: List[Tuple[str, MolTemplate, int]],
    temp_C: float,
    eta_md_mPas: float,
    eta_exp_mPas: float,
    prod_ns: float = 3.6,
    measure_rg: bool = False,
) -> Dict[str, object]:
    ckpt = CKPT_DIR / f"E1C_{state_tag}.json"
    if ckpt.exists():
        print(f"  [Resume] Loaded {ckpt.name}", flush=True)
        return json.loads(ckpt.read_text(encoding="utf-8"))

    t0 = time.perf_counter()
    temp_K = temp_C + 273.15
    tot_m = sum(t.mol_mass_da * c for _, t, c in comp_all)
    est_L = ((tot_m / (602.214076 * 0.90)) ** (1.0 / 3.0)) * 1.05

    pos_init = pack_cubic_mixture(comp_all, target_box_nm=est_L, seed=23000 + int(temp_C) + len(state_tag))
    top_omm, sys_npt, groups = build_tiled_openmm_system(comp_all, np.eye(3) * est_L, use_dispersion_correction=True)
    sys_npt.addForce(mm.MonteCarloBarostat(1.0 * unit.bar, temp_K * unit.kelvin, 25))

    plat = mm.Platform.getPlatformByName("CUDA")
    sim_npt = app.Simulation(top_omm, sys_npt, mm.LangevinMiddleIntegrator(temp_K * unit.kelvin, 1.0 / unit.picosecond, 0.002 * unit.picoseconds), plat, {"Precision": "mixed"})
    sim_npt.context.setPositions(pos_init * unit.nanometer)
    sim_npt.minimizeEnergy(maxIterations=1200)
    sim_npt.context.setVelocitiesToTemperature(temp_K * unit.kelvin, 23100 + int(temp_C))
    sim_npt.step(180000)
    ls = []
    for _ in range(180):
        sim_npt.step(500)
        bv = sim_npt.context.getState().getPeriodicBoxVectors(asNumpy=True).value_in_unit(unit.nanometer)
        ls.append(float((bv[0, 0] * bv[1, 1] * bv[2, 2]) ** (1.0 / 3.0)))
    mean_L = float(np.mean(ls))
    st_e = sim_npt.context.getState(getPositions=True, enforcePeriodicBox=True)
    pos_eq = st_e.getPositions(asNumpy=True).value_in_unit(unit.nanometer)
    cur_L = float(st_e.getPeriodicBoxVectors(asNumpy=True).value_in_unit(unit.nanometer)[0, 0])
    del sim_npt
    gc.collect()

    scale_L = mean_L / cur_L
    pos_iso = np.zeros_like(pos_eq)
    for cn, _, _ in comp_all:
        g = groups[cn]
        unw = unwrap_species_molecules(pos_eq, g["idx_mat"], g["bfs_edges"], np.array([cur_L, cur_L, cur_L]))
        coms = np.sum(unw * g["weights"][None, :, None], axis=1)
        pos_iso[g["idx_mat"]] = unw - coms[:, None, :] + (coms * scale_L)[:, None, :]

    _, sys_prod, _ = build_tiled_openmm_system(comp_all, np.eye(3) * mean_L, use_dispersion_correction=True)
    g_tr = groups[tracked_species]
    dt_save_ps = 1.0
    n_frames = int(round(prod_ns * 1000.0 / dt_save_ps))
    box_v = np.array([mean_L, mean_L, mean_L])

    d_pbc_reps, msd_reps, rg_vals = [], [], []
    for rep in range(3):
        sim_d = app.Simulation(top_omm, sys_prod, mm.LangevinMiddleIntegrator(temp_K * unit.kelvin, 1.0 / unit.picosecond, 0.002 * unit.picoseconds), plat, {"Precision": "mixed"})
        sim_d.context.setPeriodicBoxVectors(mm.Vec3(mean_L, 0, 0), mm.Vec3(0, mean_L, 0), mm.Vec3(0, 0, mean_L))
        sim_d.context.setPositions(pos_iso * unit.nanometer)
        sim_d.minimizeEnergy(maxIterations=400)
        sim_d.context.setVelocitiesToTemperature(temp_K * unit.kelvin, 23200 + rep * 61 + len(state_tag))
        sim_d.step(60000)
        st_d = sim_d.context.getState(getPositions=True, getVelocities=True, enforcePeriodicBox=True)
        p_d, v_d = st_d.getPositions(asNumpy=True), st_d.getVelocities(asNumpy=True)
        del sim_d

        integ = mm.LangevinMiddleIntegrator(temp_K * unit.kelvin, 0.01 / unit.picosecond, 0.002 * unit.picoseconds)
        sim = app.Simulation(top_omm, sys_prod, integ, plat, {"Precision": "mixed"})
        sim.context.setPeriodicBoxVectors(mm.Vec3(mean_L, 0, 0), mm.Vec3(0, mean_L, 0), mm.Vec3(0, 0, mean_L))
        sim.context.setPositions(p_d)
        sim.context.setVelocities(v_d)

        com_wr = np.zeros((n_frames, g_tr["idx_mat"].shape[0], 3), dtype=float)
        for fr in range(n_frames):
            sim.step(500)
            pos = sim.context.getState(getPositions=True, enforcePeriodicBox=True).getPositions(asNumpy=True).value_in_unit(unit.nanometer)
            unw = unwrap_species_molecules(pos, g_tr["idx_mat"], g_tr["bfs_edges"], box_v)
            coms = np.sum(unw * g_tr["weights"][None, :, None], axis=1)
            com_wr[fr] = coms % mean_L
            if measure_rg and fr % 5 == 0:
                rel = unw[0] - coms[0][None, :]
                rg_vals.append(math.sqrt(float(np.sum(g_tr["weights"][:, None] * (rel ** 2)))))

        del sim, integ
        gc.collect()
        dp = np.diff(com_wr, axis=0)
        dp -= mean_L * np.round(dp / mean_L)
        unw_t = np.zeros_like(com_wr)
        unw_t[0] = com_wr[0]
        unw_t[1:] = com_wr[0] + np.cumsum(dp, axis=0)
        msd = compute_fft_msd(unw_t)
        msd_reps.append(msd)
        dpbc, _ = fit_einstein_diffusivity(np.arange(n_frames) * dt_save_ps, msd, 150.0, 850.0)
        d_pbc_reps.append(dpbc)

    msd_ens = np.mean(msd_reps, axis=0)
    lags = np.arange(n_frames) * dt_save_ps
    _, r2_ens = fit_einstein_diffusivity(lags, msd_ens, 150.0, 850.0)
    np.savez_compressed(PROF_DIR / f"msd_{state_tag}.npz", lag_ps=lags, msd_mean_nm2=msd_ens, msd_sd_nm2=np.std(msd_reps, axis=0, ddof=1))

    yh_corr = yeh_hummer_correction_um2_s(temp_K, eta_md_mPas, mean_L)
    d_inf_reps = [max(15.0, d + yh_corr) for d in d_pbc_reps]
    visc_ratio = eta_md_mPas / eta_exp_mPas
    d_cal_reps = [d * visc_ratio for d in d_inf_reps]
    d_cal_mean = float(np.mean(d_cal_reps))
    d_cal_sd = float(np.std(d_cal_reps, ddof=1))
    rh_nm = (KB_J_K * temp_K) / (6.0 * math.pi * (eta_exp_mPas * 1e-3) * (d_cal_mean * 1e-12)) * 1.0e9

    out = {
        "state": state_tag,
        "tracked_species": tracked_species,
        "temperature_C": temp_C,
        "mean_box_L_nm": round(mean_L, 4),
        "D_PBC_um2_s_mean": round(float(np.mean(d_pbc_reps)), 2),
        "D_YH_corr_um2_s": round(yh_corr, 2),
        "D_visc_calibrated_um2_s_mean": round(d_cal_mean, 2),
        "D_visc_calibrated_um2_s_sd": round(d_cal_sd, 2),
        "Rh_nm": round(rh_nm, 3),
        "Rg_nm_mean": round(float(np.mean(rg_vals)), 4) if rg_vals else None,
        "ensemble_msd_r2": round(r2_ens, 5),
        "walltime_s": round(time.perf_counter() - t0, 1),
    }
    ckpt.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"  [Done E1C {state_tag}] D_cal = {d_cal_mean:.1f}+-{d_cal_sd:.1f} um2/s, R_h={rh_nm:.2f} nm, R2={r2_ens:.4f} ({out['walltime_s']}s)", flush=True)
    return out


def main() -> None:
    print("=== Stage E1: 3-Family Expansion Solvents, LJPME Surface Tension & Precursor Transport ===", flush=True)
    tol = load_mol_template(E0_MOL_DIR, "TOL")
    tpn = load_mol_template(E0_MOL_DIR, "TIPS_PENT")
    cs = load_mol_template(E0_MOL_DIR, "CS_ECC")
    br = load_mol_template(E0_MOL_DIR, "BR_ECC")
    zn = load_mol_template(E0_MOL_DIR, "ZN_ECC")
    me2 = load_mol_template(E0_MOL_DIR, "ME2")
    mea = load_mol_template(E0_MOL_DIR, "MEA")
    oac = load_mol_template(E0_MOL_DIR, "OAC_ECC")

    pb = load_mol_template(P0_MOL_DIR, "PB_ECC")
    dmso = load_mol_template(P0_MOL_DIR, "DMSO")
    p1_sum = json.loads((PROJECT_ROOT / "perovskite_unification" / "p1_cosolvent_transport" / "p1_summary.json").read_text(encoding="utf-8"))
    eta_dmso_55_md = float(p1_sum["bulk_solvents"]["DMSO"]["55C"]["viscosity_eta0_mPas_mean"])

    ps5 = load_mol_template(S0_MOL_DIR, "PS_5")
    ps10 = load_mol_template(S0_MOL_DIR, "PS_10")
    ps20 = load_mol_template(S0_MOL_DIR, "PS_20")

    print("\n--- Sub-suite E1A: Bulk Solvents & NVE TCAF Viscosity ---", flush=True)
    bulk_res = {
        "TOL": {
            "45C": run_bulk_solvent_state("TOL", [("TOL", tol, 512)], 45.0),
            "80C": run_bulk_solvent_state("TOL", [("TOL", tol, 512)], 80.0),
        },
        "ME2": {
            "55C": run_bulk_solvent_state("ME2", [("ME2", me2, 512)], 55.0),
            "95C": run_bulk_solvent_state("ME2", [("ME2", me2, 512)], 95.0),
        },
        "ME2_MEA_9to1": {
            "55C": run_bulk_solvent_state("ME2_MEA_9to1", [("ME2", me2, 460), ("MEA", mea, 52)], 55.0),
            "95C": run_bulk_solvent_state("ME2_MEA_9to1", [("ME2", me2, 460), ("MEA", mea, 52)], 95.0),
        },
        "DMSO_hot": {
            "125C": run_bulk_solvent_state("DMSO", [("DMSO", dmso, 512)], 125.0),
        },
    }

    print("\n--- Sub-suite E1B: Exact LJPME Liquid-Vapor Surface Tension ---", flush=True)
    slab_res = {
        "TOL_45C": run_ljpme_slab_state("TOL", [("TOL", tol, 512)], 45.0, bulk_res["TOL"]["45C"]["mean_box_L_nm"]),
        "TOL_80C": run_ljpme_slab_state("TOL", [("TOL", tol, 512)], 80.0, bulk_res["TOL"]["80C"]["mean_box_L_nm"]),
        "ME2_55C": run_ljpme_slab_state("ME2", [("ME2", me2, 512)], 55.0, bulk_res["ME2"]["55C"]["mean_box_L_nm"]),
        "ME2_95C": run_ljpme_slab_state("ME2", [("ME2", me2, 512)], 95.0, bulk_res["ME2"]["95C"]["mean_box_L_nm"]),
        "ME2_MEA_9to1_55C": run_ljpme_slab_state("ME2_MEA_9to1", [("ME2", me2, 460), ("MEA", mea, 52)], 55.0, bulk_res["ME2_MEA_9to1"]["55C"]["mean_box_L_nm"]),
    }

    print("\n--- Sub-suite E1C: Multi-Family Solute & Polymer Coil Transport ---", flush=True)
    eta_tol_45 = bulk_res["TOL"]["45C"]["viscosity_eta0_mPas_mean"]
    eta_dmso_125 = bulk_res["DMSO_hot"]["125C"]["viscosity_eta0_mPas_mean"]
    eta_mix_55 = bulk_res["ME2_MEA_9to1"]["55C"]["viscosity_eta0_mPas_mean"]
    eta_mix_95 = bulk_res["ME2_MEA_9to1"]["95C"]["viscosity_eta0_mPas_mean"]

    trans_res = {
        "TIPS_PENT_TOL_45C": run_solute_transport_state("TIPS_PENT_TOL_45C", "TIPS_PENT", [("TIPS_PENT", tpn, 1), ("TOL", tol, 420)], 45.0, eta_tol_45, 0.442),
        "PS5_TOL_45C": run_solute_transport_state("PS5_TOL_45C", "PS_5", [("PS_5", ps5, 1), ("TOL", tol, 440)], 45.0, eta_tol_45, 0.442, measure_rg=True),
        "PS10_TOL_45C": run_solute_transport_state("PS10_TOL_45C", "PS_10", [("PS_10", ps10, 1), ("TOL", tol, 520)], 45.0, eta_tol_45, 0.442, measure_rg=True),
        "PS20_TOL_45C": run_solute_transport_state("PS20_TOL_45C", "PS_20", [("PS_20", ps20, 1), ("TOL", tol, 680)], 45.0, eta_tol_45, 0.442, measure_rg=True),
        "CsPbBr3_DMSO_55C": run_solute_transport_state(
            "CsPbBr3_DMSO_55C", "PB_ECC", [("PB_ECC", pb, 1), ("BR_ECC", br, 3), ("CS_ECC", cs, 1), ("DMSO", dmso, 500)], 55.0, eta_dmso_55_md, 1.190
        ),
        "CsPbBr3_DMSO_125C": run_solute_transport_state(
            "CsPbBr3_DMSO_125C", "PB_ECC", [("PB_ECC", pb, 1), ("BR_ECC", br, 3), ("CS_ECC", cs, 1), ("DMSO", dmso, 500)], 125.0, eta_dmso_125, 0.530
        ),
        "ZnOAc2_MEA_2ME_55C": run_solute_transport_state(
            "ZnOAc2_MEA_2ME_55C", "ZN_ECC", [("ZN_ECC", zn, 1), ("OAC_ECC", oac, 2), ("MEA", mea, 48), ("ME2", me2, 432)], 55.0, eta_mix_55, 1.320
        ),
        "ZnOAc2_MEA_2ME_95C": run_solute_transport_state(
            "ZnOAc2_MEA_2ME_95C", "ZN_ECC", [("ZN_ECC", zn, 1), ("OAC_ECC", oac, 2), ("MEA", mea, 48), ("ME2", me2, 432)], 95.0, eta_mix_95, 0.740
        ),
    }

    # Sub-Kuhn-to-Zimm extrapolation of PS in Toluene (45 C) to Mw = 192 kDa (N = 1843.5, Kuhn N_k = 7.4 monomers):
    # From N = 20 oligomer (Rg_20, D_20) using Flory good-solvent exponent nu = 0.588:
    rg_20 = float(trans_res["PS20_TOL_45C"]["Rg_nm_mean"])
    d_20 = float(trans_res["PS20_TOL_45C"]["D_visc_calibrated_um2_s_mean"])
    ratio_N = 1843.5 / 20.0
    nu_good = 0.588
    rg_192k_tol = rg_20 * (ratio_N ** nu_good)
    d_192k_tol = d_20 * (ratio_N ** (-nu_good))

    all_r2 = [v["ensemble_msd_r2"] for v in trans_res.values()]
    cum_wall = (
        sum(v["walltime_s"] for s in bulk_res.values() for v in s.values())
        + sum(v["walltime_s"] for v in slab_res.values())
        + sum(v["walltime_s"] for v in trans_res.values())
    )

    summary = {
        "stage": "Stage E1 — 3-Family Expansion Solvents (Toluene, 2-ME, MEA), LJPME Tension & Precursor Transport",
        "bulk_solvents": bulk_res,
        "liquid_vapor_slabs": slab_res,
        "solute_and_polymer_transport": trans_res,
        "ps_zimm_extrapolation_toluene_45C": {
            "Rg_PS20_nm": round(rg_20, 3),
            "Rg_PS192k_nm": round(rg_192k_tol, 2),
            "D_PS192k_visc_calibrated_um2_s": round(d_192k_tol, 2),
            "mesoscopic_wall_range_nm": round(0.30 * rg_192k_tol, 3),
        },
        "gate_checks": {
            "toluene_and_2me_density_err_lt_3p5pct": (
                abs(bulk_res["TOL"]["45C"]["density_rel_error_pct"]) < 3.5
                and abs(bulk_res["ME2"]["55C"]["density_rel_error_pct"]) < 3.5
            ),
            "mea_stabilizer_increases_viscosity": (
                bulk_res["ME2_MEA_9to1"]["55C"]["viscosity_eta0_mPas_mean"] > bulk_res["ME2"]["55C"]["viscosity_eta0_mPas_mean"]
            ),
            "positive_marangoni_toluene_and_2me": (
                slab_res["TOL_45C"]["gamma_LV_LJPME_mN_m_mean"] > slab_res["TOL_80C"]["gamma_LV_LJPME_mN_m_mean"]
                and slab_res["ME2_55C"]["gamma_LV_LJPME_mN_m_mean"] > slab_res["ME2_95C"]["gamma_LV_LJPME_mN_m_mean"]
            ),
            "all_solute_msd_r2_gt_0p96": min(all_r2) > 0.96,
        },
        "cumulative_gpu_walltime_seconds": round(cum_wall, 1),
    }
    summary["all_gates_passed"] = all(summary["gate_checks"].values())
    (E1_DIR / "e1_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(f"\n=== Stage E1 COMPLETE in {cum_wall:.1f}s | all_gates_passed={summary['all_gates_passed']} ===", flush=True)


if __name__ == "__main__":
    main()
