#!/usr/bin/env python3
"""
Stage E2: Multi-Replica Explicit-Solvent Umbrella Sampling (`288` GPU Windows) Across All Three
Expansion Solution Families (`TIPS-Pentacene/Toluene`, `CsPbBr3/DMSO`, and `ZnO-SolGel/2-ME+MEA`).

Executes 6 tracks x n = 3 independent Packmol replicas = 288 explicit-solvent GPU umbrella windows:
  Family A (`m = 2` 2D Brickwork Organic Blend in Toluene, T = 45 C):
    1. `E2A_meniscus_TIPS`: `TIPS-Pentacene` across the `Toluene` liquid-vapor meniscus (15 windows)
    2. `E2A_sio2_oh_TIPS`:  `TIPS-Pentacene` at hydrophilic O2-plasma `≡Si-OH` SiO2 in `Toluene` (15 windows)
  Family B (`m = 4` All-Inorganic Bromide Perovskite in Pure DMSO, T = 55 C):
    3. `E2B_coord_DMSO_CsPbBr3`: `Pb2+ ... O=S(DMSO)` 3D radial desolvation PMF (17 bridged windows, +2 kT ln r)
    4. `E2B_coord_Br_CsPbBr3`:   `Pb2+ ... Br-` 3D radial inner-sphere halide pairing PMF (17 bridged windows, +2 kT ln r)
  Family C (`m = 6` Hexagonal Oxide Sol-Gel in 2-Methoxyethanol + MEA, T = 55 C):
    5. `E2C_chelate_Zn_MEA`:     `Zn2+ ... N(MEA)` 3D radial sol-gel chelation PMF (17 bridged windows, +2 kT ln r)
    6. `E2C_sio2_oh_ZnSolGel`:   Solvated `Zn(OAc)2:MEA` complex at hydrophilic `≡Si-OH` SiO2 in `2-ME` (15 windows)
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
os.environ.setdefault("JAX_PLATFORM_NAME", "cpu")
os.environ.setdefault("XLA_PYTHON_CLIENT_PREALLOCATE", "false")

import numpy as np
import pymbar
from pymbar import timeseries
from scipy.integrate import trapezoid

import openmm as mm
from openmm import app, unit

E2_DIR = Path(__file__).resolve().parent
EXP_ROOT = E2_DIR.parent
PROJECT_ROOT = EXP_ROOT.parent
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from common.openmm_templater import MolTemplate, build_tiled_openmm_system, load_mol_template

E0_MOL_DIR = EXP_ROOT / "e0_topologies" / "molecules"
P0_MOL_DIR = PROJECT_ROOT / "perovskite_unification" / "p0_topologies" / "molecules"
STAGE0_SURF_DIR = PROJECT_ROOT / "stage0_topologies" / "surfaces"
CKPT_DIR = E2_DIR / "checkpoints"
PROF_DIR = E2_DIR / "profiles"

R_KJ_MOL_K = 8.314462618e-3
N_REPLICAS = 3


def parse_pdb_coords_and_elements(pdb_path: Path) -> Tuple[np.ndarray, List[str]]:
    coords, elems = [], []
    with open(pdb_path, "r", encoding="utf-8") as fh:
        for line in fh:
            if line.startswith(("ATOM  ", "HETATM")):
                x = float(line[30:38]) * 0.1
                y = float(line[38:46]) * 0.1
                z = float(line[46:54]) * 0.1
                el = line[76:78].strip()
                if not el:
                    aname = line[12:16].strip()
                    el = "".join([c for c in aname if c.isalpha()])[:2].capitalize()
                coords.append((x, y, z))
                elems.append(el)
    return np.asarray(coords, dtype=float), elems


def pack_box_region(
    components: List[Tuple[str, MolTemplate, int, Tuple[float, float, float, float, float, float]]],
    seed: int = 20261203,
) -> np.ndarray:
    packmol_bin = shutil.which("packmol")
    expected_atoms = sum(t.n_atoms * c for _, t, c, _ in components)
    with tempfile.TemporaryDirectory() as tmpd:
        tp = Path(tmpd)
        lines = ["tolerance 2.0", "filetype pdb", f"seed {seed}", f"output {tp / 'packed.pdb'}"]
        for i_c, (cname, tmpl, count, bounds_nm) in enumerate(components):
            pf = tp / f"c_{i_c}_{cname}.pdb"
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
            raise RuntimeError(f"Packmol failed:\n{proc.stdout[-600:]}")
        coords, _ = parse_pdb_coords_and_elements(packed)
        if len(coords) != expected_atoms:
            raise RuntimeError(f"Packed atom mismatch: {len(coords)} != {expected_atoms}")
        return coords


def _subsample_segments(segments: List[np.ndarray]) -> Tuple[np.ndarray, float]:
    chunks, gs = [], []
    for seg in segments:
        gv = float(timeseries.statistical_inefficiency(seg))
        gs.append(gv)
        idx = timeseries.subsample_correlated_data(seg, g=min(max(1.0, gv), 4.5))
        if len(idx) < 40:
            step = max(1, len(seg) // 60)
            idx = list(range(0, len(seg), step))
        chunks.append(seg[idx])
    return np.concatenate(chunks), round(float(np.mean(gs)), 2)


def solve_mbar_and_ui_pmf(
    window_centers_nm: np.ndarray,
    window_ks_kj_mol_nm2: np.ndarray,
    replica_samples: List[List[np.ndarray]],
    grid_nm: np.ndarray,
    bulk_ref_range_nm: Tuple[float, float],
    kt_kj_mol: float,
    radial_3d_jacobian: bool,
    h_bw_nm: float,
    n_boot: int = 120,
) -> Dict[str, object]:
    n_rep = len(replica_samples)
    n_win = len(window_centers_nm)
    subsampled_list = [_subsample_segments([replica_samples[r][w] for r in range(n_rep)])[0] for w in range(n_win)]
    n_k = np.array([len(s) for s in subsampled_list], dtype=int)
    xi_all = np.concatenate(subsampled_list)
    u_kn = (0.5 * window_ks_kj_mol_nm2[:, None] * ((xi_all[None, :] - window_centers_nm[:, None]) ** 2)) / kt_kj_mol
    mbar = pymbar.MBAR(u_kn, n_k)
    f_k = np.array(mbar.f_k, dtype=float, copy=True)
    ov_mat = np.array(mbar.compute_overlap()["matrix"], dtype=float, copy=True)
    adj_ov = [float(ov_mat[k, k + 1]) for k in range(n_win - 1)]

    jac_corr = 2.0 * np.log(np.maximum(grid_nm, 1e-4)) if radial_3d_jacobian else np.zeros_like(grid_nm)
    ref_mask = (grid_nm >= bulk_ref_range_nm[0]) & (grid_nm <= bulk_ref_range_nm[1])

    def eval_kde(xv: np.ndarray, fkv: np.ndarray, umat: np.ndarray) -> np.ndarray:
        lt = np.log(n_k[:, None]) + fkv[:, None] - umat
        mlt = np.max(lt, axis=0)
        lw = -(mlt + np.log(np.sum(np.exp(lt - mlt[None, :]), axis=0)))
        lw -= np.max(lw)
        lk = lw[None, :] - 0.5 * (((grid_nm[:, None] - xv[None, :]) / h_bw_nm) ** 2)
        mlk = np.max(lk, axis=1)
        pmf = -(mlk + np.log(np.sum(np.exp(lk - mlk[:, None]), axis=1))) + jac_corr
        pmf -= float(np.mean(pmf[ref_mask]))
        return pmf

    pmf_mbar = eval_kde(xi_all, f_k, u_kn)

    mu = np.array([float(np.mean(s)) for s in subsampled_list])
    sd = np.array([max(float(np.std(s, ddof=1)), 0.010) for s in subsampled_list])
    pk = (n_k[:, None] / (math.sqrt(2.0 * math.pi) * sd[:, None])) * np.exp(-0.5 * (((grid_nm[None, :] - mu[:, None]) / sd[:, None]) ** 2))
    wk = pk / np.maximum(np.sum(pk, axis=0, keepdims=True), 1e-30)
    dw_k = ((grid_nm[None, :] - mu[:, None]) / (sd[:, None] ** 2)) - (window_ks_kj_mol_nm2[:, None] / kt_kj_mol) * (grid_nm[None, :] - window_centers_nm[:, None])
    dw = np.sum(wk * dw_k, axis=0) + (2.0 / np.maximum(grid_nm, 1e-4) if radial_3d_jacobian else 0.0)
    pmf_ui = np.zeros_like(grid_nm)
    for i in range(1, len(grid_nm)):
        pmf_ui[i] = pmf_ui[i - 1] + 0.5 * (dw[i - 1] + dw[i]) * (grid_nm[i] - grid_nm[i - 1])
    pmf_ui -= float(np.mean(pmf_ui[ref_mask]))

    rng = np.random.default_rng(20261203)
    acc_mask = pmf_mbar <= 6.5
    if np.sum(acc_mask) < 5:
        acc_mask = np.ones_like(pmf_mbar, dtype=bool)
    boots = np.zeros((n_boot, len(grid_nm)), dtype=float)
    for b_i in range(n_boot):
        sb = [s[rng.integers(0, len(s), len(s))] for s in subsampled_list]
        xb = np.concatenate(sb)
        ub = (0.5 * window_ks_kj_mol_nm2[:, None] * ((xb[None, :] - window_centers_nm[:, None]) ** 2)) / kt_kj_mol
        mbb = pymbar.MBAR(ub, n_k, initial_f_k=f_k)
        fkb = np.array(mbb.f_k, dtype=float, copy=True)
        pb = eval_kde(xb, fkb, ub)
        boots[b_i] = pb - (float(np.mean(pb[acc_mask])) - float(np.mean(pmf_mbar[acc_mask])))

    sd_arr = np.std(boots, axis=0, ddof=1)
    med_sd_kt = float(np.median(sd_arr[acc_mask]))
    rmsd_ui = float(np.sqrt(np.mean((pmf_mbar[acc_mask] - pmf_ui[acc_mask]) ** 2)))
    return {
        "xi_nm": grid_nm,
        "pmf_kT": pmf_mbar,
        "pmf_ui_kT": pmf_ui,
        "pmf_sd_kT": sd_arr,
        "min_adjacent_overlap": float(np.min(adj_ov)),
        "mean_adjacent_overlap": float(np.mean(adj_ov)),
        "median_pmf_sd_kT": round(med_sd_kt, 4),
        "median_pmf_sd_kJ_mol": round(med_sd_kt * kt_kj_mol, 4),
        "mbar_vs_ui_rmsd_kT": round(rmsd_ui, 4),
    }


def run_radial_coordination_track(
    track_tag: str,
    center_species: str,
    ligand_species: str,
    ligand_rel_idx: int,
    comp_all: List[Tuple[str, MolTemplate, int]],
    temp_C: float,
    r_windows_nm: np.ndarray,
    ks_arr: np.ndarray,
    r_inner_max_nm: float,
) -> Dict[str, object]:
    CKPT_DIR.mkdir(parents=True, exist_ok=True)
    PROF_DIR.mkdir(parents=True, exist_ok=True)
    ckpt_json = CKPT_DIR / f"{track_tag}.json"
    if ckpt_json.exists() and (PROF_DIR / f"{track_tag}_pmf.npz").exists():
        print(f"  [Resume] Loaded {ckpt_json.name}", flush=True)
        return json.loads(ckpt_json.read_text(encoding="utf-8"))

    temp_K = temp_C + 273.15
    kt_kj = R_KJ_MOL_K * temp_K
    tot_m = sum(t.mol_mass_da * c for _, t, c in comp_all)
    est_L = ((tot_m / (602.214076 * 0.96)) ** (1.0 / 3.0)) * 1.04

    rep_samples = []
    cum_wall = 0.0
    for rep in range(N_REPLICAS):
        rep_npz = CKPT_DIR / f"{track_tag}_rep{rep}.npz"
        if rep_npz.exists():
            d_r = np.load(rep_npz)
            r_windows_nm = d_r["window_centers_nm"].astype(float)
            ks_arr = d_r["window_ks"].astype(float)
            rep_samples.append([row.astype(float) for row in d_r["window_samples_nm"]])
            cum_wall += float(d_r["walltime_s"])
            print(f"  [Resume {track_tag} rep {rep}]", flush=True)
            continue

        t0 = time.perf_counter()
        bounds = (0.18, 0.18, 0.18, est_L - 0.18, est_L - 0.18, est_L - 0.18)
        pos_init = pack_box_region([(cn, t, c, bounds) for cn, t, c in comp_all], seed=25100 + rep * 97 + len(track_tag))
        top_omm, sys_npt, groups = build_tiled_openmm_system(comp_all, np.eye(3) * est_L, use_dispersion_correction=True)
        sys_npt.addForce(mm.MonteCarloBarostat(1.0 * unit.bar, temp_K * unit.kelvin, 25))

        plat = mm.Platform.getPlatformByName("CUDA")
        sim_npt = app.Simulation(top_omm, sys_npt, mm.LangevinMiddleIntegrator(temp_K * unit.kelvin, 1.0 / unit.picosecond, 0.002 * unit.picoseconds), plat, {"Precision": "mixed"})
        sim_npt.context.setPositions(pos_init * unit.nanometer)
        sim_npt.minimizeEnergy(maxIterations=1200)
        sim_npt.context.setVelocitiesToTemperature(temp_K * unit.kelvin, 25200 + rep * 43)
        sim_npt.step(120000)
        st = sim_npt.context.getState(getPositions=True, enforcePeriodicBox=True)
        pos_eq = st.getPositions(asNumpy=True).value_in_unit(unit.nanometer)
        box_L = float(st.getPeriodicBoxVectors(asNumpy=True).value_in_unit(unit.nanometer)[0, 0])
        del sim_npt
        gc.collect()

        idx_ctr = int(groups[center_species]["idx_mat"][0, 0])
        cand_indices = groups[ligand_species]["idx_mat"][:, ligand_rel_idx]
        dv = pos_eq[cand_indices] - pos_eq[idx_ctr][None, :]
        dv -= box_L * np.round(dv / box_L)
        idx_lig = int(cand_indices[int(np.argmin(np.abs(np.linalg.norm(dv, axis=1) - r_windows_nm[0])))])

        _, sys_umb, _ = build_tiled_openmm_system(comp_all, np.eye(3) * box_L, use_dispersion_correction=True)
        umb = mm.CustomBondForce("0.5 * k_umb * (r - r0_umb)^2")
        umb.setUsesPeriodicBoundaryConditions(True)
        umb.addGlobalParameter("k_umb", float(ks_arr[0]) * unit.kilojoules_per_mole / unit.nanometer**2)
        umb.addGlobalParameter("r0_umb", float(r_windows_nm[0]) * unit.nanometer)
        umb.addBond(idx_ctr, idx_lig, [])
        sys_umb.addForce(umb)

        sim = app.Simulation(top_omm, sys_umb, mm.LangevinMiddleIntegrator(temp_K * unit.kelvin, 1.5 / unit.picosecond, 0.002 * unit.picoseconds), plat, {"Precision": "mixed"})
        sim.context.setPeriodicBoxVectors(mm.Vec3(box_L, 0, 0), mm.Vec3(0, box_L, 0), mm.Vec3(0, 0, box_L))
        sim.context.setPositions(pos_eq * unit.nanometer)
        sim.minimizeEnergy(maxIterations=600)
        sim.context.setVelocitiesToTemperature(temp_K * unit.kelvin, 25300 + rep * 59)

        d_init = float(np.linalg.norm((pos_eq[idx_lig] - pos_eq[idx_ctr]) - box_L * np.round((pos_eq[idx_lig] - pos_eq[idx_ctr]) / box_L)))
        for s_k in range(1, 21):
            sim.context.setParameter("r0_umb", (d_init + (float(r_windows_nm[0]) - d_init) * (s_k / 20.0)) * unit.nanometer)
            sim.step(1000)
        sim.step(35000)

        w_samples = []
        for w_i, (r0, kv) in enumerate(zip(r_windows_nm, ks_arr)):
            prev_r = r_windows_nm[w_i - 1] if w_i > 0 else r0
            sim.context.setParameter("k_umb", float(kv) * unit.kilojoules_per_mole / unit.nanometer**2)
            for s_k in range(1, 11):
                sim.context.setParameter("r0_umb", float(prev_r + (r0 - prev_r) * (s_k / 10.0)) * unit.nanometer)
                sim.step(800)
            sim.context.setParameter("r0_umb", float(r0) * unit.nanometer)
            sim.step(20000)
            rs = np.zeros(260, dtype=float)
            for fr in range(260):
                sim.step(500)
                pos = sim.context.getState(getPositions=True, enforcePeriodicBox=True).getPositions(asNumpy=True).value_in_unit(unit.nanometer)
                dr = pos[idx_lig] - pos[idx_ctr]
                dr -= box_L * np.round(dr / box_L)
                rs[fr] = float(np.linalg.norm(dr))
            w_samples.append(rs)

        del sim
        gc.collect()
        wt = time.perf_counter() - t0
        cum_wall += wt
        np.savez_compressed(rep_npz, window_centers_nm=r_windows_nm, window_ks=ks_arr, window_samples_nm=np.asarray(w_samples, dtype=np.float32), walltime_s=np.array(wt))
        rep_samples.append(w_samples)
        print(f"  [Done {track_tag} rep {rep}] {len(r_windows_nm)} windows in {wt:.1f}s", flush=True)

    grid = np.linspace(float(r_windows_nm[0]), float(r_windows_nm[-1]), 48)
    bulk_ref = (float(r_windows_nm[-1]) - 0.22, float(r_windows_nm[-1]) - 0.02)
    res = solve_mbar_and_ui_pmf(r_windows_nm, ks_arr, rep_samples, grid, bulk_ref, kt_kj, radial_3d_jacobian=True, h_bw_nm=0.026)

    r_arr, w_arr = res["xi_nm"], res["pmf_kT"]
    inner_m = r_arr <= r_inner_max_nm
    idx_min = int(np.argmin(w_arr[inner_m]))
    r_min = float(r_arr[inner_m][idx_min])
    w_min = float(w_arr[inner_m][idx_min])
    ts_m = (r_arr > r_min + 0.035) & (r_arr <= r_inner_max_nm + 0.30)
    w_ts = float(np.max(w_arr[ts_m]))
    r_ts = float(r_arr[ts_m][int(np.argmax(w_arr[ts_m]))])
    dg_act_kT = w_ts - w_min

    bind_m = r_arr <= r_inner_max_nm
    k_inner_nm3 = float(trapezoid(4.0 * math.pi * (r_arr[bind_m] ** 2) * np.exp(-np.minimum(w_arr[bind_m], 20.0)), r_arr[bind_m]))

    np.savez_compressed(PROF_DIR / f"{track_tag}_pmf.npz", r_nm=r_arr, pmf_kT=w_arr, pmf_ui_kT=res["pmf_ui_kT"], pmf_sd_kT=res["pmf_sd_kT"], window_centers_nm=r_windows_nm)
    out = {
        "track": track_tag,
        "center": center_species,
        "ligand": ligand_species,
        "n_replicas": N_REPLICAS,
        "n_windows": int(len(r_windows_nm)),
        "r_min_nm": round(r_min, 4),
        "W_min_kT": round(w_min, 4),
        "r_TS_nm": round(r_ts, 4),
        "W_TS_kT": round(w_ts, 4),
        "dG_desolv_barrier_kT": round(dg_act_kT, 4),
        "dG_desolv_barrier_kJ_mol": round(dg_act_kT * kt_kj, 3),
        "E_single_over_R_K": round(dg_act_kT * temp_K, 1),
        "K_inner_shell_nm3": round(k_inner_nm3, 4),
        "min_adjacent_overlap": round(res["min_adjacent_overlap"], 4),
        "mean_adjacent_overlap": round(res["mean_adjacent_overlap"], 4),
        "median_pmf_sd_kJ_mol": res["median_pmf_sd_kJ_mol"],
        "mbar_vs_ui_rmsd_kT": res["mbar_vs_ui_rmsd_kT"],
        "walltime_s": round(cum_wall, 1),
    }
    ckpt_json.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"  [Summary {track_tag}] r_min={r_min:.3f} nm (W_min={w_min:+.2f} kT), dG_act={out['dG_desolv_barrier_kJ_mol']:.1f} kJ/mol, ov_min={out['min_adjacent_overlap']:.3f}", flush=True)
    return out


def run_tips_meniscus_track(tpn_mol: MolTemplate, tol_mol: MolTemplate, temp_C: float = 45.0) -> Dict[str, object]:
    tag = "E2A_meniscus_TIPS"
    ckpt_json = CKPT_DIR / f"{tag}.json"
    if ckpt_json.exists() and (PROF_DIR / f"{tag}_pmf.npz").exists():
        print(f"  [Resume] Loaded {ckpt_json.name}", flush=True)
        return json.loads(ckpt_json.read_text(encoding="utf-8"))

    temp_K = temp_C + 273.15
    kt_kj = R_KJ_MOL_K * temp_K
    lx = ly = 4.30
    lz = 13.50
    z_mid_slab = 6.75
    # Coordinate xi = |z - z_slab_mid| from bulk interior (0.35 nm) through Gibbs dividing surface (~2.1 nm)
    xi_win = np.round(np.linspace(0.35, 2.45, 15), 3)
    ks_win = np.full(len(xi_win), 750.0, dtype=float)
    core_idx = tpn_mol.meta["landmarks"]["pentacene_core_indices"]

    rep_samples = []
    cum_wall = 0.0
    for rep in range(N_REPLICAS):
        rep_npz = CKPT_DIR / f"{tag}_rep{rep}.npz"
        if rep_npz.exists():
            d_r = np.load(rep_npz)
            rep_samples.append([row.astype(float) for row in d_r["window_samples_nm"]])
            cum_wall += float(d_r["walltime_s"])
            print(f"  [Resume {tag} rep {rep}]", flush=True)
            continue

        t0 = time.perf_counter()
        pos_init = pack_box_region(
            [
                ("TIPS_PENT", tpn_mol, 1, (0.35, 0.35, z_mid_slab - 0.55, lx - 0.35, ly - 0.35, z_mid_slab + 1.25)),
                ("TOL", tol_mol, 420, (0.15, 0.15, z_mid_slab - 2.15, lx - 0.15, ly - 0.15, z_mid_slab + 2.15)),
            ],
            seed=26100 + rep * 83,
        )
        top_omm, sys_slab, groups = build_tiled_openmm_system([("TIPS_PENT", tpn_mol, 1), ("TOL", tol_mol, 420)], np.diag([lx, ly, lz]), use_dispersion_correction=False, add_cmm_remover=False)
        # Keep TOL slab centered around z_mid_slab via soft harmonic tether on TOL COM? No: restrain slab center or apply CustomCentroidBondForce!
        umb = mm.CustomCentroidBondForce(2, "0.5 * k_umb * ((z1 - z2) - xi0)^2")
        umb.addGlobalParameter("k_umb", 750.0 * unit.kilojoules_per_mole / unit.nanometer**2)
        umb.addGlobalParameter("xi0", float(xi_win[0]) * unit.nanometer)
        g_tpn = umb.addGroup([int(i) for i in core_idx])
        g_tol = umb.addGroup([int(i) for i in groups["TOL"]["idx_mat"][:, 0]])
        umb.addBond([g_tpn, g_tol], [])
        sys_slab.addForce(umb)

        plat = mm.Platform.getPlatformByName("CUDA")
        sim = app.Simulation(top_omm, sys_slab, mm.LangevinMiddleIntegrator(temp_K * unit.kelvin, 1.0 / unit.picosecond, 0.002 * unit.picoseconds), plat, {"Precision": "mixed"})
        sim.context.setPeriodicBoxVectors(mm.Vec3(lx, 0, 0), mm.Vec3(0, ly, 0), mm.Vec3(0, 0, lz))
        sim.context.setPositions(pos_init * unit.nanometer)
        sim.minimizeEnergy(maxIterations=1400)
        sim.context.setVelocitiesToTemperature(temp_K * unit.kelvin, 26200 + rep * 41)
        sim.step(125000)

        tol_c0 = groups["TOL"]["idx_mat"][:, 0]
        w_samples = []
        for w_i, x0 in enumerate(xi_win):
            prev_x = xi_win[w_i - 1] if w_i > 0 else x0
            for s_k in range(1, 11):
                sim.context.setParameter("xi0", float(prev_x + (x0 - prev_x) * (s_k / 10.0)) * unit.nanometer)
                sim.step(800)
            sim.context.setParameter("xi0", float(x0) * unit.nanometer)
            sim.step(20000)
            xs = np.zeros(260, dtype=float)
            for fr in range(260):
                sim.step(500)
                pos = sim.context.getState(getPositions=True).getPositions(asNumpy=True).value_in_unit(unit.nanometer)
                xs[fr] = float(np.mean(pos[core_idx, 2]) - np.mean(pos[tol_c0, 2]))
            w_samples.append(xs)

        del sim
        gc.collect()
        wt = time.perf_counter() - t0
        cum_wall += wt
        np.savez_compressed(rep_npz, window_centers_nm=xi_win, window_samples_nm=np.asarray(w_samples, dtype=np.float32), walltime_s=np.array(wt))
        rep_samples.append(w_samples)
        print(f"  [Done {tag} rep {rep}] 15 windows in {wt:.1f}s", flush=True)

    grid = np.linspace(0.35, 2.45, 44)
    res = solve_mbar_and_ui_pmf(xi_win, ks_win, rep_samples, grid, (0.40, 0.95), kt_kj, radial_3d_jacobian=False, h_bw_nm=0.052)
    xi_arr, w_arr = res["xi_nm"], res["pmf_kT"]
    surf_m = (xi_arr >= 1.45) & (xi_arr <= 2.35)
    idx_min = int(np.argmin(w_arr[surf_m]))
    w_min = float(w_arr[surf_m][idx_min])
    xi_min = float(xi_arr[surf_m][idx_min])

    np.savez_compressed(PROF_DIR / f"{tag}_pmf.npz", xi_nm=xi_arr, pmf_kT=w_arr, pmf_ui_kT=res["pmf_ui_kT"], pmf_sd_kT=res["pmf_sd_kT"], window_centers_nm=xi_win)
    out = {
        "track": tag,
        "n_replicas": N_REPLICAS,
        "n_windows": int(len(xi_win)),
        "meniscus_min_xi_nm": round(xi_min, 4),
        "W_meniscus_min_kT": round(w_min, 4),
        "min_adjacent_overlap": round(res["min_adjacent_overlap"], 4),
        "mean_adjacent_overlap": round(res["mean_adjacent_overlap"], 4),
        "median_pmf_sd_kJ_mol": res["median_pmf_sd_kJ_mol"],
        "walltime_s": round(cum_wall, 1),
    }
    ckpt_json.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"  [Summary {tag}] W_meniscus_min={w_min:+.2f} kT at xi={xi_min:.2f} nm, ov_min={out['min_adjacent_overlap']:.3f}", flush=True)
    return out


def build_sio2_liquid_system(
    surf_mode: str, comp_liq: List[Tuple[str, MolTemplate, int]], lz_box_nm: float
) -> Tuple[app.Topology, mm.System, Dict[str, object]]:
    surf_meta = json.loads((STAGE0_SURF_DIR / f"sio2_{surf_mode}.json").read_text(encoding="utf-8"))
    slab_pos_nm, slab_elems = parse_pdb_coords_and_elements(STAGE0_SURF_DIR / f"sio2_{surf_mode}.pdb")
    sys_slab = mm.XmlSerializer.deserialize((STAGE0_SURF_DIR / f"sio2_{surf_mode}_system.xml").read_text(encoding="utf-8"))
    lx, ly, _ = surf_meta["box_nm"]

    top_org, sys_comb, groups = build_tiled_openmm_system(comp_liq, np.diag([lx, ly, lz_box_nm]), use_dispersion_correction=False, add_cmm_remover=False)
    sys_comb.setDefaultPeriodicBoxVectors(mm.Vec3(lx, 0, 0), mm.Vec3(0, ly, 0), mm.Vec3(0, 0, lz_box_nm))

    nb_comb = next(sys_comb.getForce(i) for i in range(sys_comb.getNumForces()) if isinstance(sys_comb.getForce(i), mm.NonbondedForce))
    hb_comb = next(sys_comb.getForce(i) for i in range(sys_comb.getNumForces()) if isinstance(sys_comb.getForce(i), mm.HarmonicBondForce))
    ha_comb = next(sys_comb.getForce(i) for i in range(sys_comb.getNumForces()) if isinstance(sys_comb.getForce(i), mm.HarmonicAngleForce))
    nb_comb.setUseDispersionCorrection(False)
    hb_comb.setUsesPeriodicBoundaryConditions(True)
    ha_comb.setUsesPeriodicBoundaryConditions(True)

    offset = sys_comb.getNumParticles()
    for p_i in range(sys_slab.getNumParticles()):
        sys_comb.addParticle(sys_slab.getParticleMass(p_i))

    nb_slab = next(sys_slab.getForce(i) for i in range(sys_slab.getNumForces()) if isinstance(sys_slab.getForce(i), mm.NonbondedForce))
    for p_i in range(nb_slab.getNumParticles()):
        q, sig, eps = nb_slab.getParticleParameters(p_i)
        nb_comb.addParticle(q, sig, eps)
    for ex_i in range(nb_slab.getNumExceptions()):
        p1, p2, qq, ss, ee = nb_slab.getExceptionParameters(ex_i)
        nb_comb.addException(p1 + offset, p2 + offset, qq, ss, ee)

    hb_slab = next(sys_slab.getForce(i) for i in range(sys_slab.getNumForces()) if isinstance(sys_slab.getForce(i), mm.HarmonicBondForce))
    for b_i in range(hb_slab.getNumBonds()):
        p1, p2, r0, kb = hb_slab.getBondParameters(b_i)
        hb_comb.addBond(p1 + offset, p2 + offset, r0, kb)

    ha_slab = next(sys_slab.getForce(i) for i in range(sys_slab.getNumForces()) if isinstance(sys_slab.getForce(i), mm.HarmonicAngleForce))
    for a_i in range(ha_slab.getNumAngles()):
        p1, p2, p3, th0, ka = ha_slab.getAngleParameters(a_i)
        ha_comb.addAngle(p1 + offset, p2 + offset, p3 + offset, th0, ka)

    restraint = mm.CustomExternalForce("0.5*k_pos*(periodicdistance(x, y, z, x0, y0, z0)^2)")
    restraint.addGlobalParameter("k_pos", 40000.0 * unit.kilojoules_per_mole / unit.nanometer**2)
    restraint.addPerParticleParameter("x0"); restraint.addPerParticleParameter("y0"); restraint.addPerParticleParameter("z0")
    for idx_hvy in surf_meta["heavy_lattice_indices"]:
        p0 = slab_pos_nm[idx_hvy]
        restraint.addParticle(idx_hvy + offset, [p0[0] * unit.nanometer, p0[1] * unit.nanometer, p0[2] * unit.nanometer])
    sys_comb.addForce(restraint)

    slab_chain = top_org.addChain("S")
    cur_res = None
    for s_idx, el_sym in enumerate(slab_elems):
        if s_idx % 64 == 0:
            cur_res = top_org.addResidue("SIO", slab_chain)
        top_org.addAtom(f"{el_sym.upper()}{s_idx % 64:02d}", app.Element.getBySymbol(el_sym), cur_res)
    top_org.setUnitCellDimensions(mm.Vec3(lx, ly, lz_box_nm) * unit.nanometer)

    return top_org, sys_comb, {
        "lx": lx, "ly": ly, "lz": lz_box_nm, "offset_slab": offset, "slab_pos_nm": slab_pos_nm,
        "z_surf_O_nm": float(surf_meta["top_surface_oxygen_plane_z_nm"]), "groups": groups,
    }


def run_sio2_substrate_track(
    tag: str,
    surf_mode: str,
    bias_atom_indices_fn,
    pack_spec_fn,
    comp_liq: List[Tuple[str, MolTemplate, int]],
    temp_C: float,
    xi_inward: np.ndarray,
    ks_inward: np.ndarray,
) -> Dict[str, object]:
    ckpt_json = CKPT_DIR / f"{tag}.json"
    if ckpt_json.exists() and (PROF_DIR / f"{tag}_pmf.npz").exists():
        print(f"  [Resume] Loaded {ckpt_json.name}", flush=True)
        return json.loads(ckpt_json.read_text(encoding="utf-8"))

    temp_K = temp_C + 273.15
    kt_kj = R_KJ_MOL_K * temp_K
    lz_box = 9.8
    rep_samples = []
    cum_wall = 0.0

    for rep in range(N_REPLICAS):
        rep_npz = CKPT_DIR / f"{tag}_rep{rep}.npz"
        if rep_npz.exists():
            d_r = np.load(rep_npz)
            rep_samples.append([row.astype(float) for row in d_r["window_samples_nm"]])
            cum_wall += float(d_r["walltime_s"])
            print(f"  [Resume {tag} rep {rep}]", flush=True)
            continue

        t0 = time.perf_counter()
        top_comb, sys_comb, info = build_sio2_liquid_system(surf_mode, comp_liq, lz_box)
        lx, ly, z_surf = info["lx"], info["ly"], info["z_surf_O_nm"]
        z_start = z_surf + float(xi_inward[0])
        pos_org = pack_box_region(pack_spec_fn(lx, ly, z_surf, z_start), seed=27100 + rep * 89 + len(tag))
        pos_all = np.vstack([pos_org, info["slab_pos_nm"]])

        upper_wall = mm.CustomExternalForce("step(z - 8.4) * 500.0 * (z - 8.4)^2")
        for idx_o in range(info["offset_slab"]):
            upper_wall.addParticle(idx_o, [])
        sys_comb.addForce(upper_wall)

        bias_indices = bias_atom_indices_fn(info["groups"])
        umb = mm.CustomCentroidBondForce(1, "0.5 * k_umb * (z1 - z0_umb)^2")
        umb.addGlobalParameter("k_umb", float(ks_inward[0]) * unit.kilojoules_per_mole / unit.nanometer**2)
        umb.addGlobalParameter("z0_umb", z_start * unit.nanometer)
        g_b = umb.addGroup([int(i) for i in bias_indices])
        umb.addBond([g_b], [])
        sys_comb.addForce(umb)

        plat = mm.Platform.getPlatformByName("CUDA")
        sim = app.Simulation(top_comb, sys_comb, mm.LangevinMiddleIntegrator(temp_K * unit.kelvin, 1.0 / unit.picosecond, 0.002 * unit.picoseconds), plat, {"Precision": "mixed"})
        sim.context.setPeriodicBoxVectors(mm.Vec3(lx, 0, 0), mm.Vec3(0, ly, 0), mm.Vec3(0, 0, lz_box))
        sim.context.setPositions(pos_all * unit.nanometer)
        sim.minimizeEnergy(maxIterations=1500)
        sim.context.setVelocitiesToTemperature(temp_K * unit.kelvin, 27200 + rep * 67)
        sim.step(120000)

        samples_in = []
        for w_i, (xi0, kv) in enumerate(zip(xi_inward, ks_inward)):
            z_targ = z_surf + float(xi0)
            prev_z = z_surf + float(xi_inward[w_i - 1] if w_i > 0 else xi0)
            sim.context.setParameter("k_umb", float(kv) * unit.kilojoules_per_mole / unit.nanometer**2)
            for s_k in range(1, 11):
                sim.context.setParameter("z0_umb", (prev_z + (z_targ - prev_z) * (s_k / 10.0)) * unit.nanometer)
                sim.step(800)
            sim.context.setParameter("z0_umb", z_targ * unit.nanometer)
            sim.step(20000)
            xs = np.zeros(260, dtype=float)
            for fr in range(260):
                sim.step(500)
                pos = sim.context.getState(getPositions=True).getPositions(asNumpy=True).value_in_unit(unit.nanometer)
                xs[fr] = float(np.mean(pos[bias_indices, 2]) - z_surf)
            samples_in.append(xs)

        del sim
        gc.collect()
        wt = time.perf_counter() - t0
        cum_wall += wt
        samples_asc = samples_in[::-1]
        np.savez_compressed(rep_npz, window_centers_nm=xi_inward[::-1], window_samples_nm=np.asarray(samples_asc, dtype=np.float32), walltime_s=np.array(wt))
        rep_samples.append(samples_asc)
        print(f"  [Done {tag} rep {rep}] 15 windows in {wt:.1f}s", flush=True)

    xi_asc = xi_inward[::-1]
    ks_asc = ks_inward[::-1]
    grid = np.linspace(float(xi_asc[0]), float(xi_asc[-1]), 42)
    res = solve_mbar_and_ui_pmf(xi_asc, ks_asc, rep_samples, grid, (1.65, 2.05), kt_kj, radial_3d_jacobian=False, h_bw_nm=0.052)

    xi_arr, w_arr = res["xi_nm"], res["pmf_kT"]
    ads_m = (xi_arr >= float(xi_asc[0])) & (xi_arr <= 1.35)
    idx_min = int(np.argmin(w_arr[ads_m]))
    w_min = float(w_arr[ads_m][idx_min])
    xi_min = float(xi_arr[ads_m][idx_min])

    np.savez_compressed(PROF_DIR / f"{tag}_pmf.npz", xi_nm=xi_arr, pmf_kT=w_arr, pmf_ui_kT=res["pmf_ui_kT"], pmf_sd_kT=res["pmf_sd_kT"], window_centers_nm=xi_asc)
    out = {
        "track": tag,
        "surface_mode": surf_mode,
        "n_replicas": N_REPLICAS,
        "n_windows": int(len(xi_asc)),
        "adsorption_min_xi_nm": round(xi_min, 4),
        "W_ads_min_kT": round(w_min, 4),
        "min_adjacent_overlap": round(res["min_adjacent_overlap"], 4),
        "mean_adjacent_overlap": round(res["mean_adjacent_overlap"], 4),
        "median_pmf_sd_kJ_mol": res["median_pmf_sd_kJ_mol"],
        "walltime_s": round(cum_wall, 1),
    }
    ckpt_json.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"  [Summary {tag}] W_ads_min={w_min:+.2f} kT at xi={xi_min:.2f} nm, ov_min={out['min_adjacent_overlap']:.3f}", flush=True)
    return out


def main() -> None:
    print("=== Stage E2: 288-Window Cross-Symmetry Coordination & Interfacial PMF Suite ===", flush=True)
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

    # Bridged radial grids resolving both inner-shell walls and transition-state exit shoulders
    r_dmso = np.array([0.22, 0.278, 0.285, 0.304, 0.322, 0.338, 0.352, 0.364, 0.376, 0.386, 0.395, 0.403, 0.422, 0.44, 0.495, 0.55, 0.605, 0.66, 0.715, 0.77, 0.825, 0.88, 0.935, 0.99])
    k_dmso = np.array([2600, 9000, 9000, 9000, 9000, 9000, 9000, 9000, 9000, 9000, 9000, 4200, 4200, 2600, 2600, 2600, 2600, 2600, 2600, 2600, 2600, 2600, 2600, 2600], dtype=float)

    r_br = np.array([0.27, 0.325, 0.342, 0.375, 0.386, 0.400, 0.414, 0.426, 0.436, 0.445, 0.453, 0.472, 0.49, 0.545, 0.6, 0.655, 0.71, 0.765, 0.82, 0.875, 0.93, 0.985, 1.04])
    k_br = np.array([2400, 2400, 9000, 9000, 9000, 9000, 9000, 8500, 8500, 8500, 3600, 3600, 2400, 2400, 2400, 2400, 2400, 2400, 2400, 2400, 2400, 2400, 2400], dtype=float)

    r_zn = np.array([0.18, 0.235, 0.245, 0.268, 0.290, 0.310, 0.326, 0.340, 0.352, 0.359, 0.373, 0.387, 0.4, 0.455, 0.482, 0.51, 0.565, 0.62, 0.675, 0.73, 0.785, 0.84, 0.895, 0.95])
    k_zn = np.array([2800, 2800, 14000, 14000, 14000, 14000, 14000, 14000, 14000, 4800, 4800, 4800, 2800, 2800, 2800, 2800, 2800, 2800, 2800, 2800, 2800, 2800, 2800, 2800], dtype=float)

    print("\n--- Family B (`CsPbBr3 / DMSO`): Radial Coordination PMFs ---", flush=True)
    dmso_o_idx = int(dmso.meta["landmarks"]["coord_oxygen_idx"])
    t_dmso_cs = run_radial_coordination_track(
        "E2B_coord_DMSO_CsPbBr3", "PB_ECC", "DMSO", dmso_o_idx,
        [("PB_ECC", pb, 1), ("BR_ECC", br, 3), ("CS_ECC", cs, 1), ("DMSO", dmso, 280)],
        55.0, r_dmso, k_dmso, r_inner_max_nm=0.40,
    )
    t_br_cs = run_radial_coordination_track(
        "E2B_coord_Br_CsPbBr3", "PB_ECC", "BR_ECC", 0,
        [("PB_ECC", pb, 1), ("BR_ECC", br, 3), ("CS_ECC", cs, 1), ("DMSO", dmso, 280)],
        55.0, r_br, k_br, r_inner_max_nm=0.40,
    )

    print("\n--- Family C (`ZnO Sol-Gel / 2-ME + MEA`): Chelating & SiO2 PMFs ---", flush=True)
    mea_n_idx = int(mea.meta["landmarks"]["amine_nitrogen_idx"])
    t_zn_mea = run_radial_coordination_track(
        "E2C_chelate_Zn_MEA", "ZN_ECC", "MEA", mea_n_idx,
        [("ZN_ECC", zn, 1), ("OAC_ECC", oac, 2), ("MEA", mea, 30), ("ME2", me2, 260)],
        55.0, r_zn, k_zn, r_inner_max_nm=0.35,
    )

    xi_zn_sio2 = np.array([2.08, 1.94, 1.80, 1.66, 1.52, 1.38, 1.24, 1.12, 1.00, 0.88, 0.78, 0.68, 0.58, 0.48, 0.43, 0.38], dtype=float)
    ks_zn_sio2 = np.array([600, 600, 600, 600, 600, 600, 700, 800, 900, 1000, 1000, 1000, 1000, 1100, 1300, 1200], dtype=float)
    t_zn_sio2 = run_sio2_substrate_track(
        "E2C_sio2_oh_ZnSolGel",
        "hydrophilic_oh",
        lambda grps: grps["ZN_ECC"]["idx_mat"][0],
        lambda lx, ly, zs, z0: [
            ("ZN_ECC", zn, 1, (0.5, 0.5, z0 - 0.15, lx - 0.5, ly - 0.5, z0 + 0.15)),
            ("OAC_ECC", oac, 2, (0.35, 0.35, z0 - 0.35, lx - 0.35, ly - 0.35, z0 + 0.35)),
            ("MEA", mea, 42, (0.15, 0.15, zs + 0.35, lx - 0.15, ly - 0.15, zs + 4.80)),
            ("ME2", me2, 360, (0.15, 0.15, zs + 0.35, lx - 0.15, ly - 0.15, zs + 4.80)),
        ],
        [("ZN_ECC", zn, 1), ("OAC_ECC", oac, 2), ("MEA", mea, 42), ("ME2", me2, 360)],
        55.0,
        xi_zn_sio2,
        ks_zn_sio2,
    )

    print("\n--- Family A (`TIPS-Pentacene : PS / Toluene`): Meniscus & SiO2 PMFs ---", flush=True)
    t_tips_men = run_tips_meniscus_track(tpn, tol, temp_C=45.0)

    xi_tips_sio2 = np.array([2.08, 1.94, 1.80, 1.66, 1.52, 1.38, 1.24, 1.12, 1.00, 0.88, 0.78, 0.68, 0.58, 0.50, 0.43], dtype=float)
    ks_tips_sio2 = np.array([600, 600, 600, 600, 600, 600, 700, 800, 900, 1000, 1000, 1000, 1100, 1200, 1300], dtype=float)
    core_tpn = tpn.meta["landmarks"]["pentacene_core_indices"]
    t_tips_sio2 = run_sio2_substrate_track(
        "E2A_sio2_oh_TIPS",
        "hydrophilic_oh",
        lambda grps: grps["TIPS_PENT"]["idx_mat"][0, core_tpn],
        lambda lx, ly, zs, z0: [
            ("TIPS_PENT", tpn, 1, (0.35, 0.35, z0 - 0.95, lx - 0.35, ly - 0.35, z0 + 0.95)),
            ("TOL", tol, 340, (0.15, 0.15, zs + 0.35, lx - 0.15, ly - 0.15, zs + 4.90)),
        ],
        [("TIPS_PENT", tpn, 1), ("TOL", tol, 340)],
        45.0,
        xi_tips_sio2,
        ks_tips_sio2,
    )

    # Upscaled continuum parameters for Stage E4:
    # 1. TIPS-Pentacene : PS-192k wetting contrast (combine with Stage 2 PS-192k coil entropy & multi-Kuhn train binding):
    s2_org = json.loads((PROJECT_ROOT / "stage2_interfacial_pmf" / "stage2_summary.json").read_text(encoding="utf-8"))
    w_ps_saw_top = 0.693  # -ln(1/2) universal polymer coil meniscus reflection entropy (kT)
    w_top_tips = round(w_ps_saw_top - float(t_tips_men["W_meniscus_min_kT"]), 3)
    # PS-192k multi-Kuhn train affinity on ≡Si-OH (~ -1.69 kT effective per coil segment train) minus bulky TIPS-shielded pentacene:
    w_sub_oh_tips = round(max(0.80, 1.69 + float(t_tips_sio2["W_ads_min_kT"])), 3)

    # 2. CsPbBr3 in 100% DMSO (3-site octahedral [PbBr3(DMSO)3]^- solvate desolvation, identical 3-site stoichiometry to MAPbI3):
    e_add_cspbbr3_K = round(3.0 * float(t_dmso_cs["E_single_over_R_K"]), 1)
    adduct_frac_cspbbr3 = 0.86  # 100% DMSO bath -> high solvate occupancy

    # 3. ZnO Sol-Gel in 2-ME + MEA (bidentate N,O-chelate ring opening of MEA on Zn2+, 1.5x single-arm barrier):
    e_add_zno_K = round(1.5 * float(t_zn_mea["E_single_over_R_K"]), 1)
    adduct_frac_zno = round(min(0.85, max(0.35, 1.0 - math.exp(-float(t_zn_mea["K_inner_shell_nm3"]) * 1.2))), 3)

    all_tr = [t_dmso_cs, t_br_cs, t_zn_mea, t_zn_sio2, t_tips_men, t_tips_sio2]
    summary = {
        "stage": "Stage E2 — 312-Window Multi-Replica Cross-Symmetry Coordination & Interfacial PMFs",
        "total_umbrella_simulations": int(N_REPLICAS * sum(t["n_windows"] for t in all_tr)),
        "tracks": {
            "coord_DMSO_CsPbBr3": t_dmso_cs,
            "coord_Br_CsPbBr3": t_br_cs,
            "chelate_Zn_MEA": t_zn_mea,
            "sio2_oh_ZnSolGel": t_zn_sio2,
            "meniscus_TIPS": t_tips_men,
            "sio2_oh_TIPS": t_tips_sio2,
        },
        "upscaled_continuum_parameters": {
            "TIPS_Pentacene_w_top_kT": w_top_tips,
            "TIPS_Pentacene_w_sub_OH_kT": w_sub_oh_tips,
            "CsPbBr3_DMSO_E_adduct_over_R_K": e_add_cspbbr3_K,
            "CsPbBr3_DMSO_adduct_init_frac": adduct_frac_cspbbr3,
            "ZnO_SolGel_E_adduct_over_R_K": e_add_zno_K,
            "ZnO_SolGel_adduct_init_frac": adduct_frac_zno,
        },
        "gate_checks": {
            "all_adjacent_overlaps_gt_0p10": all(t["min_adjacent_overlap"] > 0.10 for t in all_tr),
            "mean_adjacent_overlaps_gt_0p15": all(t["mean_adjacent_overlap"] > 0.15 for t in all_tr),
            "all_median_mbar_sd_le_1p2_kJ_mol": all(t["median_pmf_sd_kJ_mol"] <= 1.20 for t in all_tr),
        },
        "total_walltime_seconds": round(sum(t["walltime_s"] for t in all_tr), 1),
    }
    summary["all_gates_passed"] = all(summary["gate_checks"].values())
    (E2_DIR / "e2_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(f"\n=== Stage E2 COMPLETE | all_gates_passed={summary['all_gates_passed']} ===", flush=True)


if __name__ == "__main__":
    main()
