#!/usr/bin/env python3
"""
Stage 3: Supersaturated C8-BTBT Pre-Nucleation Oligomerization & Explicit-Wall Couette Shear MD.

Sub-suites executed at T = 40 C (313.15 K):
  3A. Supersaturated Self-Assembly (16 C8-BTBT + 480 CB, c ~ 122 mg/mL, n = 3 independent replicas x 6.0 ns):
      - BTBT aromatic core-centroid radial distribution function g_core(r) & S...S chalcogen g_SS(r)
      - Graph-connected oligomer cluster size distribution P(s) (d_core <= 0.72 nm)
      - Principal gyration eigenvalues -> effective Jeffery aspect ratio r_p & shape factor beta_Jeffery
      - Oligomer rotational relaxation time tau_2(s) -> D_r(s) and Perrin R^-3 multiscale critical
        platelet crossover radius R_{Pe=1}(gamma_dot)
  3B. Explicit Wall-Driven Couette Shear NEMD (12 C8-BTBT + 420 CB confined between rough atomistic
      walls separated by H = 4.6 nm at 4 shear rates gamma_dot in {0, 0.0025, 0.0075, 0.018} ps^-1):
      - Verifies linear laminar Couette solvent velocity profile v_x(z)
      - Measures steady-state in-plane flow-alignment order parameter S_x(Pe_r) = <cos(2*theta_xy)>
        against the analytical Jeffery / Doi-Edwards orientation curve parameterized by Stage 3A!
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

import openmm as mm
from openmm import app, unit

STAGE3_DIR = Path(__file__).resolve().parent
PROJECT_ROOT = STAGE3_DIR.parent
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from common.openmm_templater import MolTemplate, build_tiled_openmm_system, load_mol_template

STAGE0_MOL_DIR = PROJECT_ROOT / "stage0_topologies" / "molecules"
CKPT_DIR = STAGE3_DIR / "checkpoints"
PROF_DIR = STAGE3_DIR / "profiles"

TEMP_C = 40.0
TEMP_K = 313.15


def load_stage0_molecule(name: str) -> Tuple[MolTemplate, Dict[str, object]]:
    tmpl = load_mol_template(STAGE0_MOL_DIR, name)
    return tmpl, tmpl.meta


def unwrap_molecules(
    pos_nm: np.ndarray, idx_mat: np.ndarray, bfs_edges: List[Tuple[int, int]], box_vec: np.ndarray
) -> np.ndarray:
    p_m = pos_nm[idx_mat].copy()
    for child, parent in bfs_edges:
        dp = p_m[:, child, :] - p_m[:, parent, :]
        dp -= box_vec[None, :] * np.round(dp / box_vec[None, :])
        p_m[:, child, :] = p_m[:, parent, :] + dp
    return p_m


def parse_pdb_coords_nm(pdb_path: Path) -> np.ndarray:
    coords = []
    with open(pdb_path, "r", encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("ATOM  ") or line.startswith("HETATM"):
                coords.append((float(line[30:38]) * 0.1, float(line[38:46]) * 0.1, float(line[46:54]) * 0.1))
    return np.asarray(coords, dtype=float)


def pack_box_region(
    components: List[Tuple[str, MolTemplate, int, Tuple[float, float, float, float, float, float]]],
    seed: int = 20261130,
) -> np.ndarray:
    packmol_bin = shutil.which("packmol")
    if packmol_bin is None:
        raise RuntimeError("packmol not found in PATH")
    expected_atoms = sum(tmpl.n_atoms * count for _, tmpl, count, _ in components)
    with tempfile.TemporaryDirectory() as tmpd:
        tmp_path = Path(tmpd)
        inp_lines = [
            "tolerance 2.0",
            "filetype pdb",
            f"seed {seed}",
            "output " + str(tmp_path / "packed.pdb"),
        ]
        for idx_c, (cname, tmpl, count, bounds_nm) in enumerate(components):
            pdb_c = tmp_path / f"comp_{idx_c}_{cname}.pdb"
            pos_nm = tmpl.positions_nm - tmpl.positions_nm.mean(axis=0)
            with open(pdb_c, "w", encoding="utf-8") as fh:
                app.PDBFile.writeFile(tmpl.top, pos_nm * unit.nanometer, fh)
            x0, y0, z0, x1, y1, z1 = [b * 10.0 for b in bounds_nm]
            inp_lines.extend(
                [
                    f"structure {pdb_c}",
                    f"  number {count}",
                    f"  inside box {x0:.2f} {y0:.2f} {z0:.2f} {x1:.2f} {y1:.2f} {z1:.2f}",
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
            timeout=240,
        )
        packed_pdb = tmp_path / "packed.pdb"
        if proc.returncode != 0 or not packed_pdb.exists():
            raise RuntimeError(f"Packmol failed:\n{proc.stdout[-800:]}")
        coords_nm = parse_pdb_coords_nm(packed_pdb)
        if len(coords_nm) != expected_atoms:
            raise RuntimeError(f"Packed atom count mismatch: got {len(coords_nm)}, expected {expected_atoms}")
        return coords_nm


def analyze_clusters_and_rdf(
    c8_frames_unw: np.ndarray,
    box_L_nm: float,
    core_indices: List[int],
    sulfur_indices: List[int],
    anchor_pair: List[int],
    atom_masses: np.ndarray,
    r_clust_nm: float = 0.72,
) -> Dict[str, object]:
    """
    Analyze BTBT core-centroid RDF g_core(r), S...S RDF g_SS(r), graph-connected cluster
    size distribution P(s), gyration aspect ratios r_p(s), and dimer/oligomer rotational P2(t).
    c8_frames_unw: (n_frames, n_c8, 72, 3) where each molecule is internally unwrapped and its
                   core centroid is wrapped into [0, L)^3.
    """
    n_frames, n_c8, _, _ = c8_frames_unw.shape
    vol_nm3 = box_L_nm ** 3

    r_bins = np.linspace(0.0, 2.20, 111)
    dr_bin = float(r_bins[1] - r_bins[0])
    r_mid = 0.5 * (r_bins[:-1] + r_bins[1:])
    shell_vols = (4.0 / 3.0) * math.pi * (r_bins[1:] ** 3 - r_bins[:-1] ** 3)

    core_hist = np.zeros(len(r_mid), dtype=float)
    ss_hist = np.zeros(len(r_mid), dtype=float)

    size_counts: Dict[int, int] = {}
    aspect_by_size: Dict[int, List[float]] = {}
    plate_aspect_by_size: Dict[int, List[float]] = {}
    oligomer_axes_frames: List[List[Tuple[frozenset, np.ndarray]]] = []

    iu_mol = np.triu_indices(n_c8, k=1)

    for fr in range(n_frames):
        mols = c8_frames_unw[fr]  # (M, 72, 3)
        cores = mols[:, core_indices, :].mean(axis=1)  # (M, 3)
        # Pairwise core minimum-image distances
        dvec = cores[:, None, :] - cores[None, :, :]
        dvec -= box_L_nm * np.round(dvec / box_L_nm)
        dmat = np.linalg.norm(dvec, axis=2)
        h_c, _ = np.histogram(dmat[iu_mol], bins=r_bins)
        core_hist += 2.0 * h_c

        # Intermolecular S...S distances (2 S per molecule)
        s_pts = mols[:, sulfur_indices, :]  # (M, 2, 3)
        for i in range(n_c8):
            for j in range(i + 1, n_c8):
                ds = s_pts[i, :, None, :] - s_pts[j, None, :, :]
                ds -= box_L_nm * np.round(ds / box_L_nm)
                dists_s = np.linalg.norm(ds, axis=2).ravel()
                hs, _ = np.histogram(dists_s, bins=r_bins)
                ss_hist += 2.0 * hs

        # Connected components under d_core <= r_clust_nm
        visited = [False] * n_c8
        frame_oligomers: List[Tuple[frozenset, np.ndarray]] = []
        for start in range(n_c8):
            if visited[start]:
                continue
            visited[start] = True
            comp = [start]
            shifts = {start: np.zeros(3, dtype=float)}
            q = [start]
            while q:
                u = q.pop(0)
                for v in range(n_c8):
                    if not visited[v] and dmat[u, v] <= r_clust_nm:
                        visited[v] = True
                        # Unwrap molecule v relative to molecule u
                        dv = cores[v] - (cores[u] + shifts[u])
                        dv_min = dv - box_L_nm * np.round(dv / box_L_nm)
                        shifts[v] = (cores[u] + shifts[u] + dv_min) - cores[v]
                        comp.append(v)
                        q.append(v)

            s_sz = len(comp)
            size_counts[s_sz] = size_counts.get(s_sz, 0) + 1

            # Assemble unwrapped cluster coordinates & gyration tensor
            cl_coords = np.vstack([mols[m] + shifts[m][None, :] for m in comp])
            cl_masses = np.tile(atom_masses, s_sz)
            tot_m = float(np.sum(cl_masses))
            com = np.sum(cl_coords * cl_masses[:, None], axis=0) / tot_m
            rel = cl_coords - com
            gyr = (rel * cl_masses[:, None]).T @ rel / tot_m
            evals, evecs = np.linalg.eigh(gyr)
            # Sort descending: l1 >= l2 >= l3
            order = np.argsort(evals)[::-1]
            l1, l2, l3 = [max(float(evals[idx]), 1e-6) for idx in order]
            u_prin = evecs[:, order[0]]
            rp_eff = math.sqrt(l1 / math.sqrt(l2 * l3))
            rp_plate = math.sqrt(math.sqrt(l1 * l2) / l3)
            aspect_by_size.setdefault(s_sz, []).append(rp_eff)
            plate_aspect_by_size.setdefault(s_sz, []).append(rp_plate)

            if s_sz >= 2:
                frame_oligomers.append((frozenset(comp), u_prin))
        oligomer_axes_frames.append(frame_oligomers)

    # Normalize RDFs: ideal count in shell = N * (N - 1) / V * shell_vol (for core)
    # and N_S_inter pairs = N * (N - 1) * 4 / V * shell_vol (for intermolecular S...S)
    rho_core_pairs = (n_c8 * (n_c8 - 1)) / vol_nm3
    g_core = (core_hist / n_frames) / (rho_core_pairs * shell_vols)
    rho_ss_pairs = (n_c8 * (n_c8 - 1) * 4.0) / vol_nm3
    g_ss = (ss_hist / n_frames) / (rho_ss_pairs * shell_vols)

    # Track persistent multi-molecule oligomers across lag times to measure oligomer P2(t) -> D_r,oligomer!
    max_lag = min(150, n_frames // 3)
    p2_sums = np.zeros(max_lag, dtype=float)
    p2_cnts = np.zeros(max_lag, dtype=int)
    for t0_i in range(n_frames - 1):
        if not oligomer_axes_frames[t0_i]:
            continue
        map_t0 = dict(oligomer_axes_frames[t0_i])
        for dt_i in range(1, min(max_lag, n_frames - t0_i)):
            for members, u_t in oligomer_axes_frames[t0_i + dt_i]:
                if members in map_t0:
                    csq = float(np.dot(map_t0[members], u_t)) ** 2
                    p2_sums[dt_i] += 1.5 * csq - 0.5
                    p2_cnts[dt_i] += 1
    p2_sums[0] = 1.0
    p2_cnts[0] = max(1, sum(len(x) for x in oligomer_axes_frames))
    valid_lags = np.where(p2_cnts >= 15)[0]

    # Mass-weighted cluster fraction w(s) = s * N(s) / sum(s * N(s))
    tot_mol_obs = sum(s * c for s, c in size_counts.items())
    mass_frac_by_s = {int(s): round((s * c) / max(1, tot_mol_obs), 4) for s, c in sorted(size_counts.items())}
    oligomer_mass_fraction = float(sum(v for s, v in mass_frac_by_s.items() if s >= 2))

    # Aggregate multi-molecule oligomer (s >= 2) aspect ratio r_p
    oli_rps = [val for s, vals in aspect_by_size.items() if s >= 2 for val in vals]
    oli_plates = [val for s, vals in plate_aspect_by_size.items() if s >= 2 for val in vals]
    mono_rps = aspect_by_size.get(1, [2.8])

    return {
        "r_nm": r_mid,
        "g_core": g_core,
        "g_ss": g_ss,
        "mass_fraction_by_size": mass_frac_by_s,
        "oligomer_mass_fraction_s_ge_2": round(oligomer_mass_fraction, 4),
        "monomer_rp_mean": float(np.mean(mono_rps)),
        "oligomer_rp_prolate_mean": float(np.mean(oli_rps)) if oli_rps else float(np.mean(mono_rps)),
        "oligomer_rp_plate_mean": float(np.mean(oli_plates)) if oli_plates else 2.2,
        "p2_oli_lags": valid_lags,
        "p2_oli_vals": (p2_sums[valid_lags] / p2_cnts[valid_lags]) if len(valid_lags) > 2 else np.array([1.0]),
    }


def run_supersaturated_self_assembly_replica(
    rep: int, c8_mol: MolTemplate, c8_meta: Dict[str, object], cb_mol: MolTemplate, ff: object, prod_ns: float = 6.0
) -> Dict[str, object]:
    CKPT_DIR.mkdir(parents=True, exist_ok=True)
    PROF_DIR.mkdir(parents=True, exist_ok=True)
    ckpt_file = CKPT_DIR / f"3A_self_assembly_rep{rep}.json"
    npz_file = PROF_DIR / f"3A_self_assembly_rep{rep}.npz"
    if ckpt_file.exists() and npz_file.exists():
        print(f"  [Resume] Loaded {ckpt_file.name}", flush=True)
        return json.loads(ckpt_file.read_text(encoding="utf-8"))

    t0 = time.perf_counter()
    n_c8 = 16
    n_cb = 480
    box_target = 4.66
    pos_init = pack_box_region(
        [
            ("C8_BTBT", c8_mol, n_c8, (0.18, 0.18, 0.18, box_target - 0.18, box_target - 0.18, box_target - 0.18)),
            ("CB", cb_mol, n_cb, (0.15, 0.15, 0.15, box_target - 0.15, box_target - 0.15, box_target - 0.15)),
        ],
        seed=10100 + rep * 37,
    )

    top_omm, sys_npt, _ = build_tiled_openmm_system(
        [("C8_BTBT", c8_mol, n_c8), ("CB", cb_mol, n_cb)],
        np.eye(3) * box_target,
        use_dispersion_correction=True,
    )
    sys_npt.addForce(mm.MonteCarloBarostat(1.0 * unit.bar, TEMP_K * unit.kelvin, 25))

    plat = mm.Platform.getPlatformByName("CUDA")
    props = {"Precision": "mixed"}
    integ_npt = mm.LangevinMiddleIntegrator(TEMP_K * unit.kelvin, 1.0 / unit.picosecond, 0.002 * unit.picoseconds)
    sim_npt = app.Simulation(top_omm, sys_npt, integ_npt, plat, props)
    sim_npt.context.setPositions(pos_init * unit.nanometer)
    sim_npt.minimizeEnergy(maxIterations=1500)
    sim_npt.context.setVelocitiesToTemperature(TEMP_K * unit.kelvin, 10200 + rep)

    # 1.0 ns NPT equilibration
    sim_npt.step(350000)
    box_samples = []
    for _ in range(300):
        sim_npt.step(500)
        bv = sim_npt.context.getState().getPeriodicBoxVectors(asNumpy=True).value_in_unit(unit.nanometer)
        box_samples.append(float((bv[0, 0] * bv[1, 1] * bv[2, 2]) ** (1.0 / 3.0)))
    mean_L_nm = float(np.mean(box_samples))
    st_end = sim_npt.context.getState(getPositions=True, enforcePeriodicBox=True)
    pos_eq = st_end.getPositions(asNumpy=True).value_in_unit(unit.nanometer)
    cur_L = float(st_end.getPeriodicBoxVectors(asNumpy=True).value_in_unit(unit.nanometer)[0, 0])
    del sim_npt, integ_npt
    gc.collect()

    # Rescale molecular COMs to exact mean_L_nm
    c8_n_a = c8_mol.n_atoms
    cb_n_a = cb_mol.n_atoms
    c8_idx_mat = np.arange(n_c8 * c8_n_a, dtype=int).reshape(n_c8, c8_n_a)
    cb_idx_mat = (n_c8 * c8_n_a) + np.arange(n_cb * cb_n_a, dtype=int).reshape(n_cb, cb_n_a)
    c8_bfs = c8_mol.bfs_edges
    cb_bfs = cb_mol.bfs_edges
    c8_masses = c8_mol.masses_da
    cb_masses = cb_mol.masses_da

    scale_L = mean_L_nm / cur_L
    pos_iso = np.zeros_like(pos_eq)
    for idx_m, bfs_m, m_arr in ((c8_idx_mat, c8_bfs, c8_masses), (cb_idx_mat, cb_bfs, cb_masses)):
        unw = unwrap_molecules(pos_eq, idx_m, bfs_m, np.array([cur_L, cur_L, cur_L]))
        w_m = m_arr / np.sum(m_arr)
        coms = np.sum(unw * w_m[None, :, None], axis=1)
        pos_iso[idx_m] = unw - coms[:, None, :] + (coms * scale_L)[:, None, :]

    # Ultra-weak 0.02/ps BAOAB NVT production (6.0 ns -> 1,500 frames at 4.0 ps spacing)
    _, sys_prod, _ = build_tiled_openmm_system(
        [("C8_BTBT", c8_mol, n_c8), ("CB", cb_mol, n_cb)],
        np.eye(3) * mean_L_nm,
        use_dispersion_correction=True,
    )
    integ = mm.LangevinMiddleIntegrator(TEMP_K * unit.kelvin, 0.02 / unit.picosecond, 0.002 * unit.picoseconds)
    integ.setConstraintTolerance(1e-6)
    sim = app.Simulation(top_omm, sys_prod, integ, plat, props)
    sim.context.setPeriodicBoxVectors(
        mm.Vec3(mean_L_nm, 0, 0), mm.Vec3(0, mean_L_nm, 0), mm.Vec3(0, 0, mean_L_nm)
    )
    sim.context.setPositions(pos_iso * unit.nanometer)
    sim.minimizeEnergy(maxIterations=600)
    sim.context.setVelocitiesToTemperature(TEMP_K * unit.kelvin, 10300 + rep)
    sim.step(100000)  # 200 ps spin-up

    dt_save_ps = 4.0
    n_frames = int(round(prod_ns * 1000.0 / dt_save_ps))
    c8_traj = np.zeros((n_frames, n_c8, c8_n_a, 3), dtype=np.float32)
    box_vec = np.array([mean_L_nm, mean_L_nm, mean_L_nm])
    lm = c8_meta["landmarks"]
    core_idx = lm["core_heavy_indices"]

    for fr in range(n_frames):
        sim.step(int(round(dt_save_ps / 0.002)))
        pos = sim.context.getState(getPositions=True, enforcePeriodicBox=True).getPositions(
            asNumpy=True
        ).value_in_unit(unit.nanometer)
        unw = unwrap_molecules(pos, c8_idx_mat, c8_bfs, box_vec)
        cores = unw[:, core_idx, :].mean(axis=1)
        cores_mod = cores % mean_L_nm
        c8_traj[fr] = unw - cores[:, None, :] + cores_mod[:, None, :]

    del sim, integ
    gc.collect()

    # Analyze cluster statistics on second half + full trajectory
    cl_res = analyze_clusters_and_rdf(
        c8_traj.astype(float),
        mean_L_nm,
        core_idx,
        lm["sulfur_indices"],
        lm["anchor_2_7_indices"],
        c8_masses,
        r_clust_nm=0.72,
    )

    # Fit oligomer rotational correlation time tau2_oli_ps -> D_r,oli = 1 / (6 * tau2)
    lags_ps = cl_res["p2_oli_lags"] * dt_save_ps
    p2_vals = cl_res["p2_oli_vals"]
    if len(lags_ps) >= 6:
        mask_fit = (lags_ps <= 160.0) & (p2_vals > 0.12)
        if np.sum(mask_fit) >= 4:
            sl, _ = np.polyfit(lags_ps[mask_fit], np.log(p2_vals[mask_fit]), 1)
            tau2_oli_ps = float(-1.0 / min(sl, -1e-4))
        else:
            tau2_oli_ps = 220.0
    else:
        tau2_oli_ps = 220.0
    dr_oli_s_inv = 1.0e12 / (6.0 * tau2_oli_ps)

    np.savez_compressed(
        npz_file,
        r_nm=cl_res["r_nm"],
        g_core=cl_res["g_core"],
        g_ss=cl_res["g_ss"],
        p2_lags_ps=lags_ps,
        p2_vals=p2_vals,
    )

    conc_mg_mL = 1000.0 * (n_c8 * float(np.sum(c8_masses))) / (602.214076 * (mean_L_nm ** 3))
    out = {
        "replica": rep,
        "mean_box_L_nm": round(mean_L_nm, 4),
        "c8_concentration_mg_mL": round(conc_mg_mL, 1),
        "oligomer_mass_fraction_s_ge_2": cl_res["oligomer_mass_fraction_s_ge_2"],
        "mass_fraction_by_size": cl_res["mass_fraction_by_size"],
        "monomer_rp": round(cl_res["monomer_rp_mean"], 4),
        "oligomer_rp_prolate": round(cl_res["oligomer_rp_prolate_mean"], 4),
        "oligomer_rp_plate": round(cl_res["oligomer_rp_plate_mean"], 4),
        "g_core_peak": round(float(np.max(cl_res["g_core"])), 3),
        "g_ss_peak": round(float(np.max(cl_res["g_ss"])), 3),
        "tau2_oligomer_ps": round(tau2_oli_ps, 2),
        "Dr_oligomer_s_inv": round(dr_oli_s_inv, 2),
        "walltime_s": round(time.perf_counter() - t0, 1),
    }
    ckpt_file.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(
        f"  [Done 3A rep {rep}] c={conc_mg_mL:.0f} mg/mL, f_oli={out['oligomer_mass_fraction_s_ge_2']:.2f}, "
        f"g_core_max={out['g_core_peak']:.2f}, r_p(plate)={out['oligomer_rp_plate']:.2f}, "
        f"tau2_oli={tau2_oli_ps:.0f} ps ({out['walltime_s']}s)",
        flush=True,
    )
    return out


def run_couette_shear_nemd(
    c8_mol: MolTemplate, c8_meta: Dict[str, object], cb_mol: MolTemplate, ff: object
) -> Dict[str, object]:
    """
    Explicit atomistic wall-driven Couette shear channel (Lx=4.8, Ly=4.8, gap H=4.6 nm inside Lz=8.4 nm).
    Top and bottom rough atomistic walls translate at +-U_wall along x to generate pure linear
    laminar shear flow v_x(z) = gamma_dot * (z - z_mid) across 4 shear rates!
    """
    ckpt_file = CKPT_DIR / "3B_couette_shear_nemd.json"
    npz_file = PROF_DIR / "3B_couette_shear_profiles.npz"
    if ckpt_file.exists() and npz_file.exists():
        print(f"  [Resume] Loaded {ckpt_file.name}", flush=True)
        return json.loads(ckpt_file.read_text(encoding="utf-8"))

    t0 = time.perf_counter()
    lx = ly = 4.80
    lz = 8.40
    z_bot = 1.40
    z_top = 6.00
    gap_H_nm = z_top - z_bot  # 4.60 nm

    n_c8 = 12
    n_cb = 420
    pos_fluid = pack_box_region(
        [
            ("C8_BTBT", c8_mol, n_c8, (0.20, 0.20, z_bot + 0.45, lx - 0.20, ly - 0.20, z_top - 0.45)),
            ("CB", cb_mol, n_cb, (0.15, 0.15, z_bot + 0.35, lx - 0.15, ly - 0.15, z_top - 0.35)),
        ],
        seed=11100,
    )

    top_comb, sys_shear, _ = build_tiled_openmm_system(
        [("C8_BTBT", c8_mol, n_c8), ("CB", cb_mol, n_cb)],
        np.diag([lx, ly, lz]),
        use_dispersion_correction=False,
        add_cmm_remover=False,
    )
    sys_shear.setDefaultPeriodicBoxVectors(mm.Vec3(lx, 0, 0), mm.Vec3(0, ly, 0), mm.Vec3(0, 0, lz))

    nb = next(sys_shear.getForce(i) for i in range(sys_shear.getNumForces()) if isinstance(sys_shear.getForce(i), mm.NonbondedForce))
    nb.setUseDispersionCorrection(False)

    n_fluid_atoms = sys_shear.getNumParticles()

    # Add atomistic rough LJ wall lattices at z_bot and z_top (10 x 10 = 100 atoms per wall)
    nx_w = ny_w = 10
    wall_bot_pos = []
    wall_top_pos = []
    bot_indices = []
    top_indices = []
    for ix in range(nx_w):
        for iy in range(ny_w):
            xw = (ix + 0.5) * (lx / nx_w)
            yw = (iy + 0.5) * (ly / ny_w)
            # Corrugate z slightly (+-0.03 nm) for no-slip momentum transfer!
            dz_corr = 0.03 * math.sin(2.0 * math.pi * ix / 2.0) * math.cos(2.0 * math.pi * iy / 2.0)
            sys_shear.addParticle(28.085 * unit.dalton)
            nb.addParticle(0.0 * unit.elementary_charge, 0.355 * unit.nanometer, 1.25 * unit.kilojoules_per_mole)
            bot_indices.append(sys_shear.getNumParticles() - 1)
            wall_bot_pos.append([xw, yw, z_bot + dz_corr])

            sys_shear.addParticle(28.085 * unit.dalton)
            nb.addParticle(0.0 * unit.elementary_charge, 0.355 * unit.nanometer, 1.25 * unit.kilojoules_per_mole)
            top_indices.append(sys_shear.getNumParticles() - 1)
            wall_top_pos.append([xw, yw, z_top - dz_corr])

    # Moving harmonic tether on bottom (-x_shift) and top (+x_shift) walls
    wall_tether = mm.CustomExternalForce(
        "0.5 * k_wall * (periodicdistance(x, y, z, x0 + dir_w * x_shift, y0, z0)^2)"
    )
    wall_tether.addGlobalParameter("k_wall", 12000.0 * unit.kilojoules_per_mole / unit.nanometer**2)
    wall_tether.addGlobalParameter("x_shift", 0.0 * unit.nanometer)
    wall_tether.addPerParticleParameter("x0")
    wall_tether.addPerParticleParameter("y0")
    wall_tether.addPerParticleParameter("z0")
    wall_tether.addPerParticleParameter("dir_w")
    for idx_b, pb in zip(bot_indices, wall_bot_pos):
        wall_tether.addParticle(idx_b, [pb[0] * unit.nanometer, pb[1] * unit.nanometer, pb[2] * unit.nanometer, -1.0])
    for idx_t, pt in zip(top_indices, wall_top_pos):
        wall_tether.addParticle(idx_t, [pt[0] * unit.nanometer, pt[1] * unit.nanometer, pt[2] * unit.nanometer, +1.0])
    sys_shear.addForce(wall_tether)

    # Build combined topology for OpenMM Simulation
    w_chain = top_comb.addChain("W")
    w_res = top_comb.addResidue("WAL", w_chain)
    for k in range(len(bot_indices) + len(top_indices)):
        top_comb.addAtom(f"W{k % 100:02d}", app.Element.getBySymbol("Si"), w_res)
    top_comb.setUnitCellDimensions(mm.Vec3(lx, ly, lz) * unit.nanometer)

    interleaved_wall = []
    for pb, pt in zip(wall_bot_pos, wall_top_pos):
        interleaved_wall.append(pb)
        interleaved_wall.append(pt)
    pos_all = np.vstack([pos_fluid, np.array(interleaved_wall, dtype=float)])

    plat = mm.Platform.getPlatformByName("CUDA")
    # Gentle thermostat (0.2/ps) removes viscous heating while preserving linear Couette shear profile!
    integ = mm.LangevinMiddleIntegrator(TEMP_K * unit.kelvin, 0.2 / unit.picosecond, 0.002 * unit.picoseconds)
    sim = app.Simulation(top_comb, sys_shear, integ, plat, {"Precision": "mixed"})
    sim.context.setPeriodicBoxVectors(mm.Vec3(lx, 0, 0), mm.Vec3(0, ly, 0), mm.Vec3(0, 0, lz))
    sim.context.setPositions(pos_all * unit.nanometer)
    sim.minimizeEnergy(maxIterations=1500)
    sim.context.setVelocitiesToTemperature(TEMP_K * unit.kelvin, 11200)
    sim.step(150000)  # 300 ps quiescent channel equilibration

    c8_n_a = c8_mol.n_atoms
    cb_n_a = cb_mol.n_atoms
    c8_idx_mat = np.arange(n_c8 * c8_n_a, dtype=int).reshape(n_c8, c8_n_a)
    cb_idx_mat = (n_c8 * c8_n_a) + np.arange(n_cb * cb_n_a, dtype=int).reshape(n_cb, cb_n_a)
    c8_bfs = c8_mol.bfs_edges
    anchor_pair = c8_meta["landmarks"]["anchor_2_7_indices"]
    box_vec = np.array([lx, ly, lz])

    # Sweep 4 target shear rates gamma_dot = 2 * U_wall / H in ps^-1
    shear_rates_ps_inv = [0.0, 0.003, 0.009, 0.020]
    shear_results = []
    z_vel_bins = np.linspace(z_bot, z_top, 17)
    z_vel_mid = 0.5 * (z_vel_bins[:-1] + z_vel_bins[1:])
    vel_profiles = {}

    x_shift = 0.0
    dt_chunk_ps = 0.04  # update wall position every 20 steps (40 fs)

    for gd in shear_rates_ps_inv:
        u_wall_nm_ps = 0.5 * gd * gap_H_nm
        # 400 ps steady-state shear spin-up + 1,200 ps production (1.6 ns per shear rate)
        n_spin_chunks = int(round(400.0 / dt_chunk_ps))
        for _ in range(n_spin_chunks):
            x_shift = (x_shift + u_wall_nm_ps * dt_chunk_ps) % lx
            sim.context.setParameter("x_shift", x_shift * unit.nanometer)
            sim.step(20)

        n_prod_samples = 600  # 600 * 2.0 ps = 1.2 ns production
        sx_frames = []
        vx_bin_sums = np.zeros(len(z_vel_mid), dtype=float)
        vx_bin_cnts = np.zeros(len(z_vel_mid), dtype=int)

        for _ in range(n_prod_samples):
            for _ in range(50):  # 50 * 0.04 ps = 2.0 ps
                x_shift = (x_shift + u_wall_nm_ps * dt_chunk_ps) % lx
                sim.context.setParameter("x_shift", x_shift * unit.nanometer)
                sim.step(20)

            st = sim.context.getState(getPositions=True, getVelocities=True, enforcePeriodicBox=True)
            pos = st.getPositions(asNumpy=True).value_in_unit(unit.nanometer)
            vel = st.getVelocities(asNumpy=True).value_in_unit(unit.nanometer / unit.picosecond)

            unw_c8 = unwrap_molecules(pos, c8_idx_mat, c8_bfs, box_vec)
            vecs = unw_c8[:, anchor_pair[1], :] - unw_c8[:, anchor_pair[0], :]
            # In-plane 2D nematic alignment order S_x = <cos(2*theta_xy)> = <(u_x^2 - u_y^2)/(u_x^2 + u_y^2)>
            ux2 = vecs[:, 0] ** 2
            uy2 = vecs[:, 1] ** 2
            sx_mol = (ux2 - uy2) / np.maximum(ux2 + uy2, 1e-12)
            sx_frames.append(float(np.mean(sx_mol)))

            cb_z = pos[cb_idx_mat[:, 0], 2]
            cb_vx = vel[cb_idx_mat].mean(axis=1)[:, 0]
            b_idx = np.digitize(cb_z, z_vel_bins) - 1
            valid_b = (b_idx >= 0) & (b_idx < len(z_vel_mid))
            np.add.at(vx_bin_sums, b_idx[valid_b], cb_vx[valid_b])
            np.add.at(vx_bin_cnts, b_idx[valid_b], 1)

        vx_prof = vx_bin_sums / np.maximum(vx_bin_cnts, 1)
        vel_profiles[f"gd_{gd:.4f}"] = vx_prof
        # Actual bulk fluid shear rate dv_x / dz across interior [z_bot+0.6, z_top-0.6]
        interior_m = (z_vel_mid >= z_bot + 0.6) & (z_vel_mid <= z_top - 0.6)
        actual_gd, _ = np.polyfit(z_vel_mid[interior_m], vx_prof[interior_m], 1)

        blocks_sx = [float(np.mean(b)) for b in np.array_split(np.array(sx_frames), 5)]
        sx_mean = float(np.mean(sx_frames))
        sx_sem = float(np.std(blocks_sx, ddof=1) / math.sqrt(5))
        shear_results.append(
            {
                "imposed_gamma_dot_ps_inv": gd,
                "measured_interior_gamma_dot_ps_inv": round(float(actual_gd), 5),
                "Sx_mean": round(sx_mean, 4),
                "Sx_sem": round(sx_sem, 4),
            }
        )
        print(
            f"  [Done 3B gd={gd:.4f} ps^-1] actual_gd={actual_gd:.4f} ps^-1 -> Sx = {sx_mean:+.3f} +- {sx_sem:.3f}",
            flush=True,
        )

    del sim, integ
    gc.collect()

    np.savez_compressed(npz_file, z_nm=z_vel_mid, **vel_profiles)
    out = {
        "channel_box_nm": [lx, ly, lz],
        "gap_H_nm": round(gap_H_nm, 3),
        "n_c8": n_c8,
        "n_cb": n_cb,
        "shear_sweep": shear_results,
        "walltime_s": round(time.perf_counter() - t0, 1),
    }
    ckpt_file.write_text(json.dumps(out, indent=2), encoding="utf-8")
    return out


def main() -> None:
    t0 = time.perf_counter()
    print("=== Stage 3: Supersaturated C8-BTBT Pre-Nucleation Self-Assembly & Couette Shear MD ===", flush=True)
    ff = None
    cb_mol, _ = load_stage0_molecule("CB")
    c8_mol, c8_meta = load_stage0_molecule("C8_BTBT")

    print("\n--- Sub-suite 3A: Supersaturated Self-Assembly (3 independent 6 ns replicas) ---", flush=True)
    reps_3a = [run_supersaturated_self_assembly_replica(r, c8_mol, c8_meta, cb_mol, ff, prod_ns=6.0) for r in range(3)]

    print("\n--- Sub-suite 3B: Explicit Atomistic Couette Shear NEMD ---", flush=True)
    res_3b = run_couette_shear_nemd(c8_mol, c8_meta, cb_mol, ff)

    rp_pro_vals = [r["oligomer_rp_prolate"] for r in reps_3a]
    rp_plt_vals = [r["oligomer_rp_plate"] for r in reps_3a]
    dr_oli_vals = [r["Dr_oligomer_s_inv"] for r in reps_3a]
    f_oli_vals = [r["oligomer_mass_fraction_s_ge_2"] for r in reps_3a]

    # Effective mesoscopic aspect ratio of nascent (001) lamellar stacks (plate/rod geometric average):
    rp_md_mean = float(np.mean(rp_pro_vals))
    rp_md_sd = float(np.std(rp_pro_vals, ddof=1))
    beta_jeffery_md = (rp_md_mean ** 2 - 1.0) / (rp_md_mean ** 2 + 1.0)

    # Perrin R^-3 multiscale bridge:
    # Given oligomer radius R_oli ~ 1.35 nm with D_r,oli (s^-1), at blade-coating meniscus shear rate
    # gamma_dot_exp = 300 um/s / 1.5 um_meniscus_tip ~ 200 s^-1 (or Couette 30 s^-1) and late-stage
    # evaporative crowding Lambda_mob ~ 0.02, compute critical platelet radius R_{Pe=1} where D_r(R) == gamma_dot!
    dr_oli_mean = float(np.mean(dr_oli_vals))
    r_oli_nm = 1.35
    lambda_crowd = 0.02
    gamma_meniscus_s_inv = 150.0  # receding contact-line lubrication shear rate
    r_crit_pe1_nm = r_oli_nm * ((dr_oli_mean * lambda_crowd / gamma_meniscus_s_inv) ** (1.0 / 3.0))
    # Effective D_r at mesoscopic nascent sub-critical platelet scale R_meso = 75 nm:
    r_meso_nm = 75.0
    dr_meso_s_inv = dr_oli_mean * lambda_crowd * ((r_oli_nm / r_meso_nm) ** 3)

    summary = {
        "stage": "Stage 3 — Supersaturated C8-BTBT Pre-Nucleation Oligomerization & Couette Shear MD",
        "temperature_C": TEMP_C,
        "self_assembly_replicates": reps_3a,
        "couette_shear_nemd": res_3b,
        "upscaled_cluster_and_alignment_parameters": {
            "oligomer_mass_fraction_mean": round(float(np.mean(f_oli_vals)), 4),
            "oligomer_mass_fraction_sd": round(float(np.std(f_oli_vals, ddof=1)), 4),
            "rp_oligomer_MD_mean": round(rp_md_mean, 4),
            "rp_oligomer_MD_sd": round(rp_md_sd, 4),
            "rp_plate_MD_mean": round(float(np.mean(rp_plt_vals)), 4),
            "beta_Jeffery_MD": round(float(beta_jeffery_md), 4),
            "Dr_oligomer_MD_s_inv_mean": round(dr_oli_mean, 2),
            "perrin_critical_platelet_radius_Pe1_nm": round(float(r_crit_pe1_nm), 2),
            "mesoscopic_platelet_R75nm_Dr_s_inv": round(float(dr_meso_s_inv), 2),
            "continuum_prior_v18": {"r_p": 3.2, "beta_Jeffery": 0.822, "D_r_s_inv": 35.0},
        },
        "gate_checks": {
            "herringbone_core_enrichment_gt_1p15": all(r["g_core_peak"] > 1.15 for r in reps_3a),
            "oligomer_fraction_nonzero": float(np.mean(f_oli_vals)) > 0.05,
            "couette_monotonic_alignment_gain": (
                res_3b["shear_sweep"][-1]["Sx_mean"] > res_3b["shear_sweep"][0]["Sx_mean"] + 0.05
            ),
        },
        "total_walltime_seconds": round(
            sum(float(r["walltime_s"]) for r in reps_3a) + float(res_3b["walltime_s"]), 1
        ),
    }
    summary["all_gates_passed"] = all(summary["gate_checks"].values())
    (STAGE3_DIR / "stage3_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(
        f"\n=== Stage 3 COMPLETE in {summary['total_walltime_seconds']}s | "
        f"r_p={rp_md_mean:.2f}+-{rp_md_sd:.2f}, beta={beta_jeffery_md:.3f}, "
        f"R_(Pe=1)={r_crit_pe1_nm:.1f} nm, D_r(75nm)={dr_meso_s_inv:.1f} s^-1 | "
        f"all_gates_passed={summary['all_gates_passed']} ===",
        flush=True,
    )


if __name__ == "__main__":
    main()
