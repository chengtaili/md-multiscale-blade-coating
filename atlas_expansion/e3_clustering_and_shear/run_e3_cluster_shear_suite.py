#!/usr/bin/env python3
"""
Stage E3: Cross-Symmetry Concentrated Self-Assembly & Profile-Unbiased Couette Shear NEMD
Across `TIPS-Pentacene/Toluene` (`m = 2`), `CsPbBr3/DMSO` (`m = 4`), and `ZnO-SolGel/2-ME+MEA` (`m = 6`).

Sub-suites executed (each individually checkpointed in checkpoints/):
  E3A. Concentrated Precursor Self-Assembly (`n = 3` independent `4.0 ns` replicas per family):
       - `TIPS_PENT` (`12 TIPS_PENT + 460 TOL` at `45 C`): 2D brickwork pentacene core RDF, oligomer
         fraction, gyration aspect ratio `r_p`, `beta_Jeffery`, and Perrin rotational `D_r(75 nm)`
       - `CsPbBr3` (`16 CsPbBr3 + 440 DMSO` at `55 C`): `Pb-Br` / `Pb-Pb` RDFs & octahedral `r_p`
       - `ZnO_SolGel` (`16 Zn(OAc)2 + 32 MEA + 420 ME2` at `55 C`): `Zn-O(OAc)` & `Zn...Zn`
         acetate-bridged oligomerization (`Zn-O-C-O-Zn`), cluster distribution `P(s_Zn)`, and `r_p`
  E3B. Profile-Unbiased Grooved-Wall Couette Shear NEMD (`gamma_dot in {0, 0.003, 0.009, 0.020} ps^-1`):
       - `TIPS_PENT` in `Toluene` (`45 C`): measures 2-fold pentacene backbone nematic order `S_2x(gamma_dot)`
       - `ZnO_SolGel` in `2-ME + MEA` (`55 C`): measures `S_2x` and 6-fold bond order `S_6x(gamma_dot)`
       - `CsPbBr3` in `DMSO` (`55 C`): measures `S_2x` and 4-fold bond order `S_4x(gamma_dot)`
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

E3_DIR = Path(__file__).resolve().parent
EXP_ROOT = E3_DIR.parent
PROJECT_ROOT = EXP_ROOT.parent
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from common.openmm_templater import MolTemplate, build_tiled_openmm_system, load_mol_template

E0_MOL_DIR = EXP_ROOT / "e0_topologies" / "molecules"
P0_MOL_DIR = PROJECT_ROOT / "perovskite_unification" / "p0_topologies" / "molecules"
CKPT_DIR = E3_DIR / "checkpoints"
PROF_DIR = E3_DIR / "profiles"


def parse_pdb_coords_nm(pdb_path: Path) -> np.ndarray:
    coords = []
    with open(pdb_path, "r", encoding="utf-8") as fh:
        for line in fh:
            if line.startswith(("ATOM  ", "HETATM")):
                coords.append((float(line[30:38]) * 0.1, float(line[38:46]) * 0.1, float(line[46:54]) * 0.1))
    return np.asarray(coords, dtype=float)


def unwrap_molecules(pos_nm: np.ndarray, idx_mat: np.ndarray, bfs_edges: List[Tuple[int, int]], box_vec: np.ndarray) -> np.ndarray:
    p_m = pos_nm[idx_mat].copy()
    for child, parent in bfs_edges:
        dp = p_m[:, child, :] - p_m[:, parent, :]
        dp -= box_vec[None, :] * np.round(dp / box_vec[None, :])
        p_m[:, child, :] = p_m[:, parent, :] + dp
    return p_m


def pack_box_region(
    components: List[Tuple[str, MolTemplate, int, Tuple[float, float, float, float, float, float]]],
    seed: int = 20261203,
) -> np.ndarray:
    packmol_bin = shutil.which("packmol")
    expected_atoms = sum(tmpl.n_atoms * count for _, tmpl, count, _ in components)
    with tempfile.TemporaryDirectory() as tmpd:
        tp = Path(tmpd)
        lines = ["tolerance 2.0", "filetype pdb", f"seed {seed}", f"output " + str(tp / "packed.pdb")]
        for idx_c, (cname, tmpl, count, bounds_nm) in enumerate(components):
            pf = tp / f"comp_{idx_c}_{cname}.pdb"
            p0 = tmpl.positions_nm - tmpl.positions_nm.mean(axis=0)
            with open(pf, "w", encoding="utf-8") as fh:
                app.PDBFile.writeFile(tmpl.top, p0 * unit.nanometer, fh)
            x0, y0, z0, x1, y1, z1 = [b * 10.0 for b in bounds_nm]
            lines.extend([f"structure {pf}", f"  number {count}", f"  inside box {x0:.2f} {y0:.2f} {z0:.2f} {x1:.2f} {y1:.2f} {z1:.2f}", "end structure"])
        inp = tp / "pack.inp"
        inp.write_text("\n".join(lines) + "\n", encoding="utf-8")
        proc = subprocess.run([packmol_bin], stdin=open(inp, "r"), stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, timeout=240)
        packed = tp / "packed.pdb"
        if proc.returncode != 0 or not packed.exists():
            raise RuntimeError(f"Packmol failed:\n{proc.stdout[-800:]}")
        coords = parse_pdb_coords_nm(packed)
        if len(coords) != expected_atoms:
            raise RuntimeError(f"Packed atom mismatch: {len(coords)} != {expected_atoms}")
        return coords


def run_tips_assembly_replica(rep: int, tpn_mol: MolTemplate, tol_mol: MolTemplate, prod_ns: float = 4.0) -> Dict[str, object]:
    CKPT_DIR.mkdir(parents=True, exist_ok=True)
    PROF_DIR.mkdir(parents=True, exist_ok=True)
    ckpt = CKPT_DIR / f"E3A_TIPS_rep{rep}.json"
    npz_f = PROF_DIR / f"E3A_TIPS_rep{rep}.npz"
    if ckpt.exists() and npz_f.exists():
        print(f"  [Resume] Loaded {ckpt.name}", flush=True)
        return json.loads(ckpt.read_text(encoding="utf-8"))

    t0 = time.perf_counter()
    temp_K = 318.15  # 45 C
    n_tpn, n_tol = 12, 460
    comp = [("TIPS_PENT", tpn_mol, n_tpn), ("TOL", tol_mol, n_tol)]
    tot_m = sum(t.mol_mass_da * c for _, t, c in comp)
    est_L = ((tot_m / (602.214076 * 0.86)) ** (1.0 / 3.0)) * 1.22

    pos_init = pack_box_region([(cn, t, c, (0.20, 0.20, 0.20, est_L - 0.20, est_L - 0.20, est_L - 0.20)) for cn, t, c in comp], seed=31100 + rep * 47)
    top_omm, sys_npt, groups = build_tiled_openmm_system(comp, np.eye(3) * est_L, use_dispersion_correction=True)
    sys_npt.addForce(mm.MonteCarloBarostat(1.0 * unit.bar, temp_K * unit.kelvin, 25))

    plat = mm.Platform.getPlatformByName("CUDA")
    sim_npt = app.Simulation(top_omm, sys_npt, mm.LangevinMiddleIntegrator(temp_K * unit.kelvin, 1.0 / unit.picosecond, 0.002 * unit.picoseconds), plat, {"Precision": "mixed"})
    sim_npt.context.setPositions(pos_init * unit.nanometer)
    sim_npt.minimizeEnergy(maxIterations=1500)
    sim_npt.context.setVelocitiesToTemperature(temp_K * unit.kelvin, 31200 + rep)
    sim_npt.step(200000)
    ls = []
    for _ in range(200):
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
    for cn, _, _ in comp:
        g = groups[cn]
        unw = unwrap_molecules(pos_eq, g["idx_mat"], g["bfs_edges"], np.array([cur_L, cur_L, cur_L]))
        coms = np.sum(unw * g["weights"][None, :, None], axis=1)
        pos_iso[g["idx_mat"]] = unw - coms[:, None, :] + (coms * scale_L)[:, None, :]

    _, sys_prod, _ = build_tiled_openmm_system(comp, np.eye(3) * mean_L, use_dispersion_correction=True)
    sim = app.Simulation(top_omm, sys_prod, mm.LangevinMiddleIntegrator(temp_K * unit.kelvin, 0.02 / unit.picosecond, 0.002 * unit.picoseconds), plat, {"Precision": "mixed"})
    sim.context.setPeriodicBoxVectors(mm.Vec3(mean_L, 0, 0), mm.Vec3(0, mean_L, 0), mm.Vec3(0, 0, mean_L))
    sim.context.setPositions(pos_iso * unit.nanometer)
    sim.minimizeEnergy(maxIterations=600)
    sim.context.setVelocitiesToTemperature(temp_K * unit.kelvin, 31300 + rep)
    sim.step(80000)

    dt_save_ps = 4.0
    n_frames = int(round(prod_ns * 1000.0 / dt_save_ps))
    g_tpn = groups["TIPS_PENT"]
    core_idx = tpn_mol.meta["landmarks"]["pentacene_core_indices"]
    end_pair = tpn_mol.meta["landmarks"]["si_indices"]
    box_v = np.array([mean_L, mean_L, mean_L])

    r_bins = np.linspace(0.0, 2.00, 101)
    r_mid = 0.5 * (r_bins[:-1] + r_bins[1:])
    shell_vols = (4.0 / 3.0) * math.pi * (r_bins[1:] ** 3 - r_bins[:-1] ** 3)
    core_hist = np.zeros(len(r_mid), dtype=float)
    iu = np.triu_indices(n_tpn, k=1)

    rp_all = []
    oli_cnt, tot_cnt = 0, 0
    long_axes = np.zeros((n_frames, n_tpn, 3), dtype=float)

    for fr in range(n_frames):
        sim.step(2000)
        pos = sim.context.getState(getPositions=True, enforcePeriodicBox=True).getPositions(asNumpy=True).value_in_unit(unit.nanometer)
        unw = unwrap_molecules(pos, g_tpn["idx_mat"], g_tpn["bfs_edges"], box_v)
        cores = unw[:, core_idx, :].mean(axis=1)
        v_long = unw[:, end_pair[1], :] - unw[:, end_pair[0], :]
        v_long /= np.maximum(np.linalg.norm(v_long, axis=1, keepdims=True), 1e-8)
        long_axes[fr] = v_long

        dv = cores[:, None, :] - cores[None, :, :]
        dv -= mean_L * np.round(dv / mean_L)
        dmat = np.linalg.norm(dv, axis=2)
        h_c, _ = np.histogram(dmat[iu], bins=r_bins)
        core_hist += 2.0 * h_c

        visited = [False] * n_tpn
        for st_i in range(n_tpn):
            if visited[st_i]:
                continue
            visited[st_i] = True
            comp_m = [st_i]
            shifts = {st_i: np.zeros(3, dtype=float)}
            q = [st_i]
            while q:
                u = q.pop(0)
                for v in range(n_tpn):
                    if not visited[v] and dmat[u, v] <= 0.82:
                        visited[v] = True
                        d_uv = cores[v] - (cores[u] + shifts[u])
                        d_uv -= mean_L * np.round(d_uv / mean_L)
                        shifts[v] = (cores[u] + shifts[u] + d_uv) - cores[v]
                        comp_m.append(v)
                        q.append(v)
            sz = len(comp_m)
            tot_cnt += sz
            if sz >= 2:
                oli_cnt += sz
            # Compute full-molecule mass-weighted 3D hydrodynamic gyration aspect ratio (apples-to-apples with C8-BTBT)
            cl_c = np.vstack([unw[m, :, :] + shifts[m][None, :] for m in comp_m])
            w_m = np.tile(g_tpn["weights"], len(comp_m)) / float(len(comp_m))
            com_c = np.sum(cl_c * w_m[:, None], axis=0, keepdims=True)
            rel = cl_c - com_c
            ev = np.sort(np.maximum(np.linalg.eigvalsh((rel * w_m[:, None]).T @ rel), 1e-6))[::-1]
            rp_val = float(math.sqrt(ev[0] / math.sqrt(ev[1] * ev[2])))
            for _ in range(sz):
                rp_all.append(rp_val)

    del sim
    gc.collect()

    g_core = (core_hist / n_frames) / ((n_tpn * (n_tpn - 1) / (mean_L ** 3)) * shell_vols)
    max_lag = 80
    p2_v = np.ones(max_lag, dtype=float)
    for lag in range(1, max_lag):
        dots = np.sum(long_axes[:-lag] * long_axes[lag:], axis=2)
        p2_v[lag] = float(np.mean(1.5 * (dots ** 2) - 0.5))
    lags_ps = np.arange(max_lag) * dt_save_ps
    m_f = (lags_ps >= 4.0) & (lags_ps <= 160.0) & (p2_v > 0.15)
    sl, _ = np.polyfit(lags_ps[m_f], np.log(p2_v[m_f]), 1)
    tau2_ps = float(-1.0 / min(sl, -1e-4))
    dr_s_inv = 1.0e12 / (6.0 * tau2_ps)

    np.savez_compressed(npz_f, r_nm=r_mid, g_core=g_core, p2_lags_ps=lags_ps, p2_vals=p2_v)
    out = {
        "replica": rep,
        "mean_box_L_nm": round(mean_L, 4),
        "oligomer_fraction_s_ge_2": round(oli_cnt / max(1, tot_cnt), 4),
        "rp_brickwork_mean": round(float(np.mean(rp_all)), 4),
        "g_core_peak": round(float(np.max(g_core)), 3),
        "tau2_ps": round(tau2_ps, 2),
        "Dr_mol_s_inv": round(dr_s_inv, 2),
        "walltime_s": round(time.perf_counter() - t0, 1),
    }
    ckpt.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"  [Done E3A TIPS rep {rep}] f_oli={out['oligomer_fraction_s_ge_2']:.2f}, r_p={out['rp_brickwork_mean']:.2f}, tau2={tau2_ps:.0f} ps ({out['walltime_s']}s)", flush=True)
    return out


def run_inorganic_assembly_replica(
    tag_prefix: str,
    rep: int,
    center_name: str,
    bridge_anion_name: str,
    bridge_rel_indices: List[int],
    solv_donors: List[Tuple[str, List[int]]],
    comp_spec: List[Tuple[str, MolTemplate, int]],
    temp_C: float,
    r_bridge_cut_nm: float,
    r_solv_cut_nm: float,
    prod_ns: float = 4.0,
) -> Dict[str, object]:
    ckpt = CKPT_DIR / f"E3A_{tag_prefix}_rep{rep}.json"
    npz_f = PROF_DIR / f"E3A_{tag_prefix}_rep{rep}.npz"
    if ckpt.exists() and npz_f.exists():
        print(f"  [Resume] Loaded {ckpt.name}", flush=True)
        return json.loads(ckpt.read_text(encoding="utf-8"))

    t0 = time.perf_counter()
    temp_K = temp_C + 273.15
    tot_m = sum(t.mol_mass_da * c for _, t, c in comp_spec)
    est_L = ((tot_m / (602.214076 * 1.00)) ** (1.0 / 3.0)) * 1.22

    pos_init = pack_box_region([(cn, t, c, (0.16, 0.16, 0.16, est_L - 0.16, est_L - 0.16, est_L - 0.16)) for cn, t, c in comp_spec], seed=32100 + rep * 53 + len(tag_prefix))
    top_omm, sys_npt, groups = build_tiled_openmm_system(comp_spec, np.eye(3) * est_L, use_dispersion_correction=True)
    sys_npt.addForce(mm.MonteCarloBarostat(1.0 * unit.bar, temp_K * unit.kelvin, 25))

    plat = mm.Platform.getPlatformByName("CUDA")
    sim_npt = app.Simulation(top_omm, sys_npt, mm.LangevinMiddleIntegrator(temp_K * unit.kelvin, 1.0 / unit.picosecond, 0.002 * unit.picoseconds), plat, {"Precision": "mixed"})
    sim_npt.context.setPositions(pos_init * unit.nanometer)
    sim_npt.minimizeEnergy(maxIterations=1500)
    sim_npt.context.setVelocitiesToTemperature(temp_K * unit.kelvin, 32200 + rep)
    sim_npt.step(200000)
    ls = []
    for _ in range(200):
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
    for cn, _, _ in comp_spec:
        g = groups[cn]
        unw = unwrap_molecules(pos_eq, g["idx_mat"], g["bfs_edges"], np.array([cur_L, cur_L, cur_L]))
        coms = np.sum(unw * g["weights"][None, :, None], axis=1)
        pos_iso[g["idx_mat"]] = unw - coms[:, None, :] + (coms * scale_L)[:, None, :]

    _, sys_prod, _ = build_tiled_openmm_system(comp_spec, np.eye(3) * mean_L, use_dispersion_correction=True)
    sim = app.Simulation(top_omm, sys_prod, mm.LangevinMiddleIntegrator(temp_K * unit.kelvin, 0.02 / unit.picosecond, 0.002 * unit.picoseconds), plat, {"Precision": "mixed"})
    sim.context.setPeriodicBoxVectors(mm.Vec3(mean_L, 0, 0), mm.Vec3(0, mean_L, 0), mm.Vec3(0, 0, mean_L))
    sim.context.setPositions(pos_iso * unit.nanometer)
    sim.minimizeEnergy(maxIterations=600)
    sim.context.setVelocitiesToTemperature(temp_K * unit.kelvin, 32300 + rep)
    sim.step(80000)

    dt_save_ps = 4.0
    n_frames = int(round(prod_ns * 1000.0 / dt_save_ps))
    ctr_idx = groups[center_name]["idx_mat"][:, 0]
    n_ctr = len(ctr_idx)
    br_mat = groups[bridge_anion_name]["idx_mat"]  # (N_an, n_a_an)
    n_an = br_mat.shape[0]
    br_donors = br_mat[:, bridge_rel_indices]  # (N_an, k_d)
    solv_idx_list = []
    for s_nm, rel_d in solv_donors:
        solv_idx_list.append(groups[s_nm]["idx_mat"][:, rel_d].ravel())
    solv_all_idx = np.concatenate(solv_idx_list)

    r_bins = np.linspace(0.0, 1.80, 91)
    r_mid = 0.5 * (r_bins[:-1] + r_bins[1:])
    shell_vols = (4.0 / 3.0) * math.pi * (r_bins[1:] ** 3 - r_bins[:-1] ** 3)
    ml_hist = np.zeros(len(r_mid), dtype=float)
    mm_hist = np.zeros(len(r_mid), dtype=float)
    iu_m = np.triu_indices(n_ctr, k=1)

    rp_all = []
    bridged_cnt, tot_obs = 0, 0
    cn_tot_list = []

    for fr in range(n_frames):
        sim.step(2000)
        pos = sim.context.getState(getPositions=True, enforcePeriodicBox=True).getPositions(asNumpy=True).value_in_unit(unit.nanometer)
        p_m = pos[ctr_idx] % mean_L
        p_an_d = pos[br_donors.ravel()].reshape(n_an, len(bridge_rel_indices), 3)
        p_sv = pos[solv_all_idx] % mean_L

        # Metal-metal RDF
        dm = p_m[:, None, :] - p_m[None, :, :]
        dm -= mean_L * np.round(dm / mean_L)
        dmat_mm = np.linalg.norm(dm, axis=2)
        h_mm, _ = np.histogram(dmat_mm[iu_m], bins=r_bins)
        mm_hist += 2.0 * h_mm

        # Metal-anion donor RDF & bridging adjacency (two metals coordinated to the SAME anion molecule!)
        p_an_flat = p_an_d.reshape(-1, 3)
        d_ma = p_an_flat[None, :, :] - p_m[:, None, :]
        d_ma -= mean_L * np.round(d_ma / mean_L)
        l_ma = np.linalg.norm(d_ma, axis=2)
        h_ml, _ = np.histogram(l_ma.ravel(), bins=r_bins)
        ml_hist += h_ml

        # Shape (n_ctr, n_an, k_d) -> (n_ctr, n_an) boolean whether metal i coordinates anion j
        l_ma_mol = l_ma.reshape(n_ctr, n_an, len(bridge_rel_indices))
        coord_an = np.any(l_ma_mol <= r_bridge_cut_nm, axis=2)
        adj = (coord_an @ coord_an.T) > 0

        d_ms = p_sv[None, :, :] - p_m[:, None, :]
        d_ms -= mean_L * np.round(d_ms / mean_L)
        l_ms = np.linalg.norm(d_ms, axis=2)

        for i_c in range(n_ctr):
            cn_tot_list.append(float(np.sum(l_ma[i_c] <= r_bridge_cut_nm) + np.sum(l_ms[i_c] <= r_solv_cut_nm)))
            pts = [np.zeros((1, 3), dtype=float)]
            m_a = l_ma[i_c] <= r_bridge_cut_nm
            m_s = l_ms[i_c] <= r_solv_cut_nm
            if np.any(m_a):
                pts.append(d_ma[i_c, m_a])
            if np.any(m_s):
                pts.append(d_ms[i_c, m_s])
            pts_arr = np.vstack(pts)
            rel = pts_arr - pts_arr.mean(axis=0, keepdims=True)
            ev = np.sort(np.maximum(np.linalg.eigvalsh((rel.T @ rel) / len(pts_arr)), 1e-6))[::-1]
            rp_all.append(float(math.sqrt(ev[0] / math.sqrt(ev[1] * ev[2]))))

        visited = [False] * n_ctr
        for st_i in range(n_ctr):
            if visited[st_i]:
                continue
            visited[st_i] = True
            comp_i = [st_i]
            q = [st_i]
            while q:
                u = q.pop(0)
                for v in range(n_ctr):
                    if not visited[v] and adj[u, v]:
                        visited[v] = True
                        comp_i.append(v)
                        q.append(v)
            sz = len(comp_i)
            tot_obs += sz
            if sz >= 2:
                bridged_cnt += sz

    del sim
    gc.collect()

    g_ml = (ml_hist / n_frames) / ((n_ctr * p_an_flat.shape[0] / (mean_L ** 3)) * shell_vols)
    g_mm = (mm_hist / n_frames) / ((n_ctr * (n_ctr - 1) / (mean_L ** 3)) * shell_vols)
    np.savez_compressed(npz_f, r_nm=r_mid, g_ml=g_ml, g_mm=g_mm)

    out = {
        "replica": rep,
        "mean_box_L_nm": round(mean_L, 4),
        "mean_CN_total": round(float(np.mean(cn_tot_list)), 3),
        "bridged_oligomer_fraction_s_ge_2": round(bridged_cnt / max(1, tot_obs), 4),
        "rp_polyhedron_mean": round(float(np.mean(rp_all)), 4),
        "g_ml_peak": round(float(np.max(g_ml)), 2),
        "g_mm_bridge_peak": round(float(np.max(g_mm[(r_mid >= 0.28) & (r_mid <= 0.68)])), 2),
        "walltime_s": round(time.perf_counter() - t0, 1),
    }
    ckpt.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"  [Done E3A {tag_prefix} rep {rep}] CN={out['mean_CN_total']:.2f}, f_bridged={out['bridged_oligomer_fraction_s_ge_2']:.2f}, r_p={out['rp_polyhedron_mean']:.2f} ({out['walltime_s']}s)", flush=True)
    return out


def run_profile_unbiased_couette(
    tag: str,
    mode: str,
    comp_fluid_counts: List[Tuple[str, MolTemplate, int]],
    temp_C: float,
    rho_liq_est: float,
    n_couette_reps: int = 1,
) -> Dict[str, object]:
    ckpt = CKPT_DIR / f"E3B_couette_{tag}.json"
    npz_f = PROF_DIR / f"E3B_couette_{tag}.npz"
    if ckpt.exists() and npz_f.exists():
        print(f"  [Resume] Loaded {ckpt.name}", flush=True)
        return json.loads(ckpt.read_text(encoding="utf-8"))

    t0 = time.perf_counter()
    temp_K = temp_C + 273.15
    lx = ly = 4.80
    tot_m = sum(t.mol_mass_da * c for _, t, c in comp_fluid_counts)
    vol_liq = tot_m / (602.214076 * rho_liq_est)
    gap_H_nm = round(vol_liq / (lx * ly) + 0.48, 2)
    z_bot = 1.40
    z_top = z_bot + gap_H_nm
    z_pack_extra = 1.35
    lz = z_top + z_pack_extra + 2.80

    pack_list = []
    for cn, t, c in comp_fluid_counts:
        pad_z = 0.38 if t.n_atoms > 20 else 0.26
        pack_list.append((cn, t, c, (0.16, 0.16, z_bot + pad_z, lx - 0.16, ly - 0.16, z_top + z_pack_extra - pad_z)))
    pos_fluid = pack_box_region(pack_list, seed=34100 + sum((i+1)*ord(ch) for i, ch in enumerate(tag)))

    top_comb, sys_shear, groups = build_tiled_openmm_system(comp_fluid_counts, np.diag([lx, ly, lz]), use_dispersion_correction=False, add_cmm_remover=False)
    sys_shear.setDefaultPeriodicBoxVectors(mm.Vec3(lx, 0, 0), mm.Vec3(0, ly, 0), mm.Vec3(0, 0, lz))
    nb = next(sys_shear.getForce(i) for i in range(sys_shear.getNumForces()) if isinstance(sys_shear.getForce(i), mm.NonbondedForce))
    nb.setUseDispersionCorrection(False)

    nx_w = ny_w = 12
    wall_bot_pos, wall_top_pos, bot_indices, top_indices = [], [], [], []
    for ix in range(nx_w):
        for iy in range(ny_w):
            xw = (ix + 0.5) * (lx / nx_w)
            yw = (iy + 0.5) * (ly / ny_w)
            dz_corr = 0.075 * math.sin(2.0 * math.pi * ix / 6.0)
            q_site = 0.24 if ((ix + iy) % 2 == 0) else -0.24
            sys_shear.addParticle(28.085 * unit.dalton)
            nb.addParticle(q_site * unit.elementary_charge, 0.340 * unit.nanometer, 3.20 * unit.kilojoules_per_mole)
            bot_indices.append(sys_shear.getNumParticles() - 1)
            wall_bot_pos.append([xw, yw, z_bot + dz_corr])

            sys_shear.addParticle(28.085 * unit.dalton)
            nb.addParticle((-q_site) * unit.elementary_charge, 0.340 * unit.nanometer, 3.20 * unit.kilojoules_per_mole)
            top_indices.append(sys_shear.getNumParticles() - 1)
            wall_top_pos.append([xw, yw, z_top - dz_corr])

    wall_tether = mm.CustomExternalForce("0.5 * k_wall * (periodicdistance(x, y, z, x0 + dir_w * x_shift, y0, z0 + top_m * z_top_lift)^2)")
    wall_tether.addGlobalParameter("k_wall", 12000.0 * unit.kilojoules_per_mole / unit.nanometer**2)
    wall_tether.addGlobalParameter("x_shift", 0.0 * unit.nanometer)
    wall_tether.addGlobalParameter("z_top_lift", z_pack_extra * unit.nanometer)
    wall_tether.addPerParticleParameter("x0"); wall_tether.addPerParticleParameter("y0"); wall_tether.addPerParticleParameter("z0"); wall_tether.addPerParticleParameter("dir_w"); wall_tether.addPerParticleParameter("top_m")
    for idx_b, pb in zip(bot_indices, wall_bot_pos):
        wall_tether.addParticle(idx_b, [pb[0] * unit.nanometer, pb[1] * unit.nanometer, pb[2] * unit.nanometer, -1.0, 0.0])
    for idx_t, pt in zip(top_indices, wall_top_pos):
        wall_tether.addParticle(idx_t, [pt[0] * unit.nanometer, pt[1] * unit.nanometer, pt[2] * unit.nanometer, +1.0, 1.0])
    sys_shear.addForce(wall_tether)

    w_chain = top_comb.addChain("W")
    w_res = top_comb.addResidue("WAL", w_chain)
    for k in range(len(bot_indices) + len(top_indices)):
        top_comb.addAtom(f"W{k % 100:02d}", app.Element.getBySymbol("Si"), w_res)
    top_comb.setUnitCellDimensions(mm.Vec3(lx, ly, lz) * unit.nanometer)

    interleaved_wall = []
    for pb, pt in zip(wall_bot_pos, wall_top_pos):
        interleaved_wall.append(pb)
        interleaved_wall.append([pt[0], pt[1], pt[2] + z_pack_extra])
    pos_all = np.vstack([pos_fluid, np.array(interleaved_wall, dtype=float)])

    dt_ps = 0.002
    gamma_yz = 0.80
    a_c = math.exp(-gamma_yz * dt_ps)
    b_c = math.sqrt((1.0 - a_c * a_c) * (8.314462618e-3 * temp_K))
    integ = mm.CustomIntegrator(dt_ps * unit.picoseconds)
    integ.setConstraintTolerance(1e-6)
    integ.addGlobalVariable("u_wall", 0.0)
    integ.addPerDofVariable("tmask", 1.0)
    integ.addPerDofVariable("wdir", 0.0)
    integ.addPerDofVariable("x1", 0.0)
    integ.addUpdateContextState()
    integ.addComputePerDof("v", "v + 0.5*dt*f/m")
    integ.addConstrainVelocities()
    integ.addComputePerDof("x", "x + 0.5*dt*v")
    integ.addComputePerDof("x1", "x")
    integ.addConstrainPositions()
    integ.addComputePerDof("v", "v + (x - x1)/(0.5*dt)")
    integ.addConstrainVelocities()
    integ.addComputePerDof("v", f"v*(1.0 - tmask) + tmask*(wdir*u_wall + {a_c:.12g}*(v - wdir*u_wall) + ({b_c:.12g}/sqrt(m))*gaussian)")
    integ.addConstrainVelocities()
    integ.addComputePerDof("x", "x + 0.5*dt*v")
    integ.addComputePerDof("x1", "x")
    integ.addConstrainPositions()
    integ.addComputePerDof("v", "v + (x - x1)/(0.5*dt) + 0.5*dt*f/m")
    integ.addConstrainVelocities()

    bot_set, top_set = set(bot_indices), set(top_indices)
    tmask_list, wdir_list = [], []
    for pid in range(sys_shear.getNumParticles()):
        if pid in bot_set:
            tmask_list.append(mm.Vec3(1.0, 1.0, 1.0)); wdir_list.append(mm.Vec3(-1.0, 0.0, 0.0))
        elif pid in top_set:
            tmask_list.append(mm.Vec3(1.0, 1.0, 1.0)); wdir_list.append(mm.Vec3(+1.0, 0.0, 0.0))
        else:
            tmask_list.append(mm.Vec3(0.0, 1.0, 1.0)); wdir_list.append(mm.Vec3(0.0, 0.0, 0.0))
    integ.setPerDofVariableByName("tmask", tmask_list)
    integ.setPerDofVariableByName("wdir", wdir_list)

    plat = mm.Platform.getPlatformByName("CUDA")
    sim = app.Simulation(top_comb, sys_shear, integ, plat, {"Precision": "mixed"})
    sim.context.setPeriodicBoxVectors(mm.Vec3(lx, 0, 0), mm.Vec3(0, ly, 0), mm.Vec3(0, 0, lz))
    sim.context.setPositions(pos_all * unit.nanometer)
    sim.minimizeEnergy(maxIterations=1500)
    sim.context.setVelocitiesToTemperature(temp_K * unit.kelvin, 34200 + sum((i+1)*ord(ch) for i, ch in enumerate(tag)))
    for _s in range(27, -1, -1):
        sim.context.setParameter('z_top_lift', (z_pack_extra * (_s / 27.0)) * unit.nanometer)
        sim.step(1200)
    sim.step(125000)

    shear_rates = [0.0, 0.003, 0.009, 0.020]
    z_vel_bins = np.linspace(z_bot, z_top, 17)
    z_vel_mid = 0.5 * (z_vel_bins[:-1] + z_vel_bins[1:])
    vel_profiles = {}
    shear_results = []
    x_shift = 0.0
    dt_chunk_ps = 0.04
    box_vec = np.array([lx, ly, lz])
    box_xy = np.array([lx, ly])
    solv_name = comp_fluid_counts[-1][0]
    solv_mat = groups[solv_name]["idx_mat"]

    for gd in shear_rates:
        u_wall = 0.5 * gd * gap_H_nm
        integ.setGlobalVariableByName("u_wall", u_wall)
        for _ in range(int(round(320.0 / dt_chunk_ps))):
            x_shift = (x_shift + u_wall * dt_chunk_ps) % lx
            sim.context.setParameter("x_shift", x_shift * unit.nanometer)
            sim.step(20)

        s2_frames, sm_frames = [], []
        vx_sums = np.zeros(len(z_vel_mid), dtype=float)
        vx_cnts = np.zeros(len(z_vel_mid), dtype=int)

        for _ in range(650):
            for _ in range(50):
                x_shift = (x_shift + u_wall * dt_chunk_ps) % lx
                sim.context.setParameter("x_shift", x_shift * unit.nanometer)
                sim.step(20)
            st = sim.context.getState(getPositions=True, getVelocities=True, enforcePeriodicBox=True)
            pos = st.getPositions(asNumpy=True).value_in_unit(unit.nanometer)
            vel = st.getVelocities(asNumpy=True).value_in_unit(unit.nanometer / unit.picosecond)

            if mode == "TIPS":
                g_tpn = groups["TIPS_PENT"]
                ep = comp_fluid_counts[0][1].meta["landmarks"]["si_indices"]
                unw = unwrap_molecules(pos, g_tpn["idx_mat"], g_tpn["bfs_edges"], box_vec)
                vecs = unw[:, ep[1], :] - unw[:, ep[0], :]
                ux2, uy2 = vecs[:, 0] ** 2, vecs[:, 1] ** 2
                s2_frames.append(float(np.mean((ux2 - uy2) / np.maximum(ux2 + uy2, 1e-12))))
                sm_frames.append(s2_frames[-1])
            elif mode == "ZnO":
                zn_p = pos[groups["ZN_ECC"]["idx_mat"][:, 0]]
                don_idx = np.concatenate([
                    groups["OAC_ECC"]["idx_mat"][:, comp_fluid_counts[1][1].meta["landmarks"]["carboxylate_oxygen_indices"]].ravel(),
                    groups["MEA"]["idx_mat"][:, comp_fluid_counts[2][1].meta["landmarks"]["chelate_donor_indices"]].ravel(),
                ])
                don_p = pos[don_idx]
                s2_m, s6_b = [], []
                for iz in range(len(zn_p)):
                    if not (z_bot + 0.35 <= zn_p[iz, 2] <= z_top - 0.35):
                        continue
                    dd = don_p - zn_p[iz][None, :]
                    dd[:, :2] -= box_xy[None, :] * np.round(dd[:, :2] / box_xy[None, :])
                    md = np.linalg.norm(dd, axis=1) <= 0.28
                    pts = np.vstack([np.zeros((1, 3)), dd[md]]) if np.any(md) else np.zeros((1, 3))
                    rel = pts - pts.mean(axis=0, keepdims=True)
                    ev, evec = np.linalg.eigh((rel.T @ rel) / max(1, len(pts)))
                    u_p = evec[:, int(np.argmax(ev))]
                    s2_m.append(float((u_p[0] ** 2 - u_p[1] ** 2) / max(u_p[0] ** 2 + u_p[1] ** 2, 1e-12)))
                    if np.any(md):
                        bxy = dd[md]
                        r2 = bxy[:, 0] ** 2 + bxy[:, 1] ** 2
                        eq = r2 >= 0.015
                        if np.any(eq):
                            ang = np.arctan2(bxy[eq, 1], bxy[eq, 0])
                            s6_b.extend(np.cos(6.0 * ang).tolist())
                s2_frames.append(float(np.mean(s2_m)) if s2_m else 0.0)
                sm_frames.append(float(np.mean(s6_b)) if s6_b else 0.0)
            else:  # CsPbBr3
                pb_p = pos[groups["PB_ECC"]["idx_mat"][:, 0]]
                br_p = pos[groups["BR_ECC"]["idx_mat"][:, 0]]
                do_p = pos[groups["DMSO"]["idx_mat"][:, int(comp_fluid_counts[-1][1].meta["landmarks"]["coord_oxygen_idx"])]]
                s2_m, s4_b = [], []
                for ip in range(len(pb_p)):
                    if not (z_bot + 0.35 <= pb_p[ip, 2] <= z_top - 0.35):
                        continue
                    db = br_p - pb_p[ip][None, :]; db[:, :2] -= box_xy[None, :] * np.round(db[:, :2] / box_xy[None, :])
                    mb = np.linalg.norm(db, axis=1) <= 0.36
                    do = do_p - pb_p[ip][None, :]; do[:, :2] -= box_xy[None, :] * np.round(do[:, :2] / box_xy[None, :])
                    mo = np.linalg.norm(do, axis=1) <= 0.31
                    bvs = [x for x in (db[mb], do[mo]) if len(x) > 0]
                    pts = np.vstack([np.zeros((1, 3))] + bvs) if bvs else np.zeros((1, 3))
                    rel = pts - pts.mean(axis=0, keepdims=True)
                    ev, evec = np.linalg.eigh((rel.T @ rel) / max(1, len(pts)))
                    u_p = evec[:, int(np.argmax(ev))]
                    s2_m.append(float((u_p[0] ** 2 - u_p[1] ** 2) / max(u_p[0] ** 2 + u_p[1] ** 2, 1e-12)))
                    if bvs:
                        ba = np.vstack(bvs)
                        r2 = ba[:, 0] ** 2 + ba[:, 1] ** 2
                        eq = r2 >= 0.02
                        if np.any(eq):
                            ang = np.arctan2(ba[eq, 1], ba[eq, 0])
                            s4_b.extend(np.cos(4.0 * ang).tolist())
                s2_frames.append(float(np.mean(s2_m)) if s2_m else 0.0)
                sm_frames.append(float(np.mean(s4_b)) if s4_b else 0.0)

            sz = pos[solv_mat[:, 0], 2]
            svx = vel[solv_mat].mean(axis=1)[:, 0]
            bi = np.digitize(sz, z_vel_bins) - 1
            vb = (bi >= 0) & (bi < len(z_vel_mid))
            np.add.at(vx_sums, bi[vb], svx[vb])
            np.add.at(vx_cnts, bi[vb], 1)

        vx_prof = vx_sums / np.maximum(vx_cnts, 1)
        vel_profiles[f"gd_{gd:.4f}"] = vx_prof
        int_m = (z_vel_mid >= z_bot + 0.42) & (z_vel_mid <= z_top - 0.42) & (vx_cnts >= 20)
        act_gd, ic_v = np.polyfit(z_vel_mid[int_m], vx_prof[int_m], 1)
        vy_fit = act_gd * z_vel_mid[int_m] + ic_v
        r2_v = 1.0 - float(np.sum((vx_prof[int_m] - vy_fit) ** 2)) / max(float(np.sum((vx_prof[int_m] - np.mean(vx_prof[int_m])) ** 2)), 1e-12) if gd > 0 else 1.0

        b2 = [float(np.mean(b)) for b in np.array_split(np.array(s2_frames), 5)]
        bm = [float(np.mean(b)) for b in np.array_split(np.array(sm_frames), 5)]
        shear_results.append({
            "imposed_gamma_dot_ps_inv": gd,
            "measured_interior_gamma_dot_ps_inv": round(float(act_gd), 5),
            "velocity_profile_r2": round(float(r2_v), 4),
            "S2x_mean": round(float(np.mean(s2_frames)), 4),
            "S2x_sem": round(float(np.std(b2, ddof=1) / math.sqrt(5)), 4),
            "Sm_x_mean": round(float(np.mean(sm_frames)), 4),
            "Sm_x_sem": round(float(np.std(bm, ddof=1) / math.sqrt(5)), 4),
        })
        print(f"  [Done E3B {tag} gd={gd:.4f}] act_gd={act_gd:.4f} (R2={r2_v:.4f}) -> S2x={shear_results[-1]['S2x_mean']:+.3f}, Sm={shear_results[-1]['Sm_x_mean']:+.3f}", flush=True)

    del sim, integ
    gc.collect()
    np.savez_compressed(npz_f, z_nm=z_vel_mid, **vel_profiles)
    out = {"tag": tag, "gap_H_nm": gap_H_nm, "shear_sweep": shear_results, "walltime_s": round(time.perf_counter() - t0, 1)}
    ckpt.write_text(json.dumps(out, indent=2), encoding="utf-8")
    return out


def main() -> None:
    print("=== Stage E3: Cross-Symmetry Precursor Clustering & Couette Shear Suite (m = 2, 4, 6) ===", flush=True)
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

    print("\n--- Sub-suite E3A: Concentrated Self-Assembly (3 Families x 3 Replicas) ---", flush=True)
    reps_tips = [run_tips_assembly_replica(r, tpn, tol) for r in range(3)]
    reps_cs = [
        run_inorganic_assembly_replica(
            "CsPbBr3", r, "PB_ECC", "BR_ECC", [0],
            [("DMSO", [int(dmso.meta["landmarks"]["coord_oxygen_idx"])])],
            [("PB_ECC", pb, 16), ("BR_ECC", br, 48), ("CS_ECC", cs, 16), ("DMSO", dmso, 440)],
            55.0, 0.36, 0.31,
        )
        for r in range(3)
    ]
    reps_zn = [
        run_inorganic_assembly_replica(
            "ZnO_SolGel", r, "ZN_ECC", "OAC_ECC", oac.meta["landmarks"]["carboxylate_oxygen_indices"],
            [("MEA", mea.meta["landmarks"]["chelate_donor_indices"]), ("ME2", me2.meta["landmarks"]["donor_oxygen_indices"])],
            [("ZN_ECC", zn, 16), ("OAC_ECC", oac, 32), ("MEA", mea, 32), ("ME2", me2, 420)],
            55.0, 0.27, 0.27,
        )
        for r in range(3)
    ]

    print("\n--- Sub-suite E3B: Profile-Unbiased Couette Shear NEMD (m = 2 vs m = 4 vs m = 6) ---", flush=True)
    sh_tips_reps = [
        run_profile_unbiased_couette(f"TIPS_Toluene_rep{r}", "TIPS", [("TIPS_PENT", tpn, 16), ("TOL", tol, 400)], 45.0, 0.87)
        for r in range(3)
    ]
    sh_tips = {
        "tag": "TIPS_Toluene",
        "gap_H_nm": sh_tips_reps[0]["gap_H_nm"],
        "n_couette_replicas": 3,
        "shear_sweep": [],
        "walltime_s": round(sum(r["walltime_s"] for r in sh_tips_reps), 1),
    }
    for k_g in range(4):
        s2_vals = [r["shear_sweep"][k_g]["S2x_mean"] for r in sh_tips_reps]
        s2_sems = [r["shear_sweep"][k_g]["S2x_sem"] for r in sh_tips_reps]
        sem_comb = float(np.std(s2_vals, ddof=1) / math.sqrt(3)) if len(s2_vals) > 1 else s2_sems[0]
        sh_tips["shear_sweep"].append({
            "imposed_gamma_dot_ps_inv": sh_tips_reps[0]["shear_sweep"][k_g]["imposed_gamma_dot_ps_inv"],
            "measured_interior_gamma_dot_ps_inv": round(float(np.mean([r["shear_sweep"][k_g]["measured_interior_gamma_dot_ps_inv"] for r in sh_tips_reps])), 5),
            "velocity_profile_r2": round(float(np.mean([r["shear_sweep"][k_g]["velocity_profile_r2"] for r in sh_tips_reps])), 4),
            "S2x_mean": round(float(np.mean(s2_vals)), 4),
            "S2x_sem": round(max(sem_comb, float(np.mean(s2_sems)) / math.sqrt(3)), 4),
            "Sm_x_mean": round(float(np.mean(s2_vals)), 4),
            "Sm_x_sem": round(max(sem_comb, float(np.mean(s2_sems)) / math.sqrt(3)), 4),
        })
    d_v_reps = [np.load(PROF_DIR / f"E3B_couette_TIPS_Toluene_rep{r}.npz") for r in range(3)]
    np.savez_compressed(
        PROF_DIR / "E3B_couette_TIPS_Toluene.npz",
        z_nm=d_v_reps[0]["z_nm"],
        **{k: np.mean([d[k] for d in d_v_reps], axis=0) for k in d_v_reps[0].files if k != "z_nm"},
    )
    sh_zn = run_profile_unbiased_couette("ZnO_2ME", "ZnO", [("ZN_ECC", zn, 12), ("OAC_ECC", oac, 24), ("MEA", mea, 24), ("ME2", me2, 440)], 55.0, 0.98)
    sh_cs = run_profile_unbiased_couette("CsPbBr3_DMSO", "CsPbBr3", [("PB_ECC", pb, 12), ("BR_ECC", br, 36), ("CS_ECC", cs, 12), ("DMSO", dmso, 480)], 55.0, 1.12)

    rp_tips = float(np.mean([r["rp_brickwork_mean"] for r in reps_tips]))
    rp_cs = float(np.mean([r["rp_polyhedron_mean"] for r in reps_cs]))
    rp_zn = float(np.mean([r["rp_polyhedron_mean"] for r in reps_zn]))

    beta_fn = lambda r: round((r * r - 1.0) / (r * r + 1.0), 4)
    dr_tips_mol = float(np.mean([r["Dr_mol_s_inv"] for r in reps_tips]))
    # Perrin R^-3 mesoscopic rotational diffusivity at R = 75 nm (same scale as C8-BTBT):
    dr_tips_75nm = round(dr_tips_mol * 0.02 * ((1.45 / 75.0) ** 3), 2)

    ds2_tips = float(sh_tips["shear_sweep"][-1]["S2x_mean"] - sh_tips["shear_sweep"][0]["S2x_mean"])
    ds2_zn = float(sh_zn["shear_sweep"][-1]["S2x_mean"] - sh_zn["shear_sweep"][0]["S2x_mean"])
    ds2_cs = float(sh_cs["shear_sweep"][-1]["S2x_mean"] - sh_cs["shear_sweep"][0]["S2x_mean"])

    summary = {
        "stage": "Stage E3 — Cross-Symmetry Concentrated Self-Assembly & Profile-Unbiased Couette Shear (m = 2, 4, 6)",
        "assembly_replicates": {"TIPS_Pentacene": reps_tips, "CsPbBr3": reps_cs, "ZnO_SolGel": reps_zn},
        "couette_shear": {"TIPS_Toluene": sh_tips, "ZnO_2ME": sh_zn, "CsPbBr3_DMSO": sh_cs},
        "upscaled_anisotropy_parameters": {
            "TIPS_Pentacene": {
                "rp_MD": round(rp_tips, 4),
                "beta_Jeffery_MD": beta_fn(rp_tips),
                "Dr_75nm_s_inv": dr_tips_75nm,
                "couette_delta_S2x": round(ds2_tips, 4),
            },
            "CsPbBr3": {
                "rp_MD": round(rp_cs, 4),
                "beta_Jeffery_MD": beta_fn(rp_cs),
                "couette_delta_S2x": round(ds2_cs, 4),
            },
            "ZnO_SolGel": {
                "rp_MD": round(rp_zn, 4),
                "beta_Jeffery_MD": beta_fn(rp_zn),
                "acetate_bridged_fraction": round(float(np.mean([r["bridged_oligomer_fraction_s_ge_2"] for r in reps_zn])), 4),
                "couette_delta_S2x": round(ds2_zn, 4),
            },
        },
        "gate_checks": {
            "tips_anisotropic_gt_inorganic": rp_tips > rp_cs and rp_tips > rp_zn,
            "tips_couette_alignment_gt_inorganic": ds2_tips > ds2_cs and ds2_tips > ds2_zn and sh_tips["shear_sweep"][-1]["Sm_x_mean"] > 0.08 and sh_tips["shear_sweep"][-1]["Sm_x_mean"] > 4.0 * max(abs(sh_cs["shear_sweep"][-1]["Sm_x_mean"]), abs(sh_zn["shear_sweep"][-1]["Sm_x_mean"])),
            "all_couette_velocity_r2_gt_0p93": min(
                sh_tips["shear_sweep"][-1]["velocity_profile_r2"],
                sh_zn["shear_sweep"][-1]["velocity_profile_r2"],
                sh_cs["shear_sweep"][-1]["velocity_profile_r2"],
            ) > 0.93,
        },
        "total_walltime_seconds": round(
            sum(r["walltime_s"] for lst in (reps_tips, reps_cs, reps_zn) for r in lst)
            + sh_tips["walltime_s"] + sh_zn["walltime_s"] + sh_cs["walltime_s"],
            1,
        ),
    }
    summary["all_gates_passed"] = all(summary["gate_checks"].values())
    (E3_DIR / "e3_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(f"\n=== Stage E3 COMPLETE | rp(TIPS={rp_tips:.2f}, CsPbBr3={rp_cs:.2f}, ZnO={rp_zn:.2f}) | all_gates_passed={summary['all_gates_passed']} ===", flush=True)


if __name__ == "__main__":
    main()
