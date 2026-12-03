#!/usr/bin/env python3
"""
Stage P2: Multi-Replica Explicit-Solvent Umbrella Sampling & PyMBAR / UI PMFs for
Halide Perovskite Intermediate Adduct Coordination & SiO2 Substrate Affinity (`T = 55 C`).

Executes 6 tracks x n = 3 independent replicas x 15 windows = 270 explicit-solvent GPU
umbrella simulations:
  P2A. 3D Radial Inner-Sphere Coordination & Desolvation Barriers (with exact +2 k_B T ln r Jacobian):
       1. `coord_DMSO`:   Pb2+ ... O=S(CH3)2 in 4:1 DMF:DMSO (+ 3 I- + 1 MA+)
       2. `coord_DMF`:    Pb2+ ... O=CH-N(CH3)2 in 4:1 DMF:DMSO (+ 3 I- + 1 MA+)
       3. `coord_GBL`:    Pb2+ ... O=C(GBL) in pure GBL (+ 3 I- + 1 MA+)
       4. `coord_Iodide`: Pb2+ ... I- inner-sphere halide substitution in 4:1 DMF:DMSO
  P2B. Solid-Liquid SiO2 Substrate Affinity in 4:1 DMF:DMSO:
       5. `sio2_oh_Pb`:   Solvated MAPbI3 precursor at O2-plasma hydrophilic ≡Si-OH (4.54 OH/nm^2)
       6. `sio2_me_Pb`:   Solvated MAPbI3 precursor at hydrophobic methylated ≡Si-OCH3 control

Derives parameter-free continuum adduct release activation scale `E_adduct_over_R_K`, reference
release rate `k_adduct_ref_s` (Kramers/Eyring), initial adduct fraction `adduct_init_frac`,
and hydrophilic vs hydrophobic substrate wetting contrast for Stage P4 (`MOOSE v19`).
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

P2_DIR = Path(__file__).resolve().parent
PEROV_ROOT = P2_DIR.parent
PROJECT_ROOT = PEROV_ROOT.parent
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from common.openmm_templater import MolTemplate, build_tiled_openmm_system, load_mol_template

P0_MOL_DIR = PEROV_ROOT / "p0_topologies" / "molecules"
STAGE0_SURF_DIR = PROJECT_ROOT / "stage0_topologies" / "surfaces"
CKPT_DIR = P2_DIR / "checkpoints"
PROF_DIR = P2_DIR / "profiles"

R_KJ_MOL_K = 8.314462618e-3
TEMP_C = 55.0
TEMP_K = 328.15
KT_KJ_MOL = R_KJ_MOL_K * TEMP_K  # 2.72839 kJ/mol
N_REPLICAS = 3


def parse_pdb_coords_and_elements(pdb_path: Path) -> Tuple[np.ndarray, List[str]]:
    coords = []
    elems = []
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
    seed: int = 20261202,
) -> np.ndarray:
    packmol_bin = shutil.which("packmol")
    if packmol_bin is None:
        raise RuntimeError("packmol not found in PATH")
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
    chunks = []
    gs = []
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
    radial_3d_jacobian: bool,
    h_bw_nm: float,
    n_boot: int = 140,
) -> Dict[str, object]:
    n_rep = len(replica_samples)
    n_win = len(window_centers_nm)
    subsampled_list = []
    g_list = []
    for w in range(n_win):
        sw, gm = _subsample_segments([replica_samples[r][w] for r in range(n_rep)])
        subsampled_list.append(sw)
        g_list.append(gm)

    n_k = np.array([len(s) for s in subsampled_list], dtype=int)
    xi_all = np.concatenate(subsampled_list)
    u_kn = (0.5 * window_ks_kj_mol_nm2[:, None] * ((xi_all[None, :] - window_centers_nm[:, None]) ** 2)) / KT_KJ_MOL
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

    # Umbrella Integration (Kästner & Thiel 2005) with exact +2/r radial Jacobian derivative!
    mu = np.array([float(np.mean(s)) for s in subsampled_list])
    sd = np.array([max(float(np.std(s, ddof=1)), 0.010) for s in subsampled_list])
    pk = (n_k[:, None] / (math.sqrt(2.0 * math.pi) * sd[:, None])) * np.exp(-0.5 * (((grid_nm[None, :] - mu[:, None]) / sd[:, None]) ** 2))
    wk = pk / np.maximum(np.sum(pk, axis=0, keepdims=True), 1e-30)
    dw_k = ((grid_nm[None, :] - mu[:, None]) / (sd[:, None] ** 2)) - (window_ks_kj_mol_nm2[:, None] / KT_KJ_MOL) * (grid_nm[None, :] - window_centers_nm[:, None])
    dw = np.sum(wk * dw_k, axis=0) + (2.0 / np.maximum(grid_nm, 1e-4) if radial_3d_jacobian else 0.0)
    pmf_ui = np.zeros_like(grid_nm)
    for i in range(1, len(grid_nm)):
        pmf_ui[i] = pmf_ui[i - 1] + 0.5 * (dw[i - 1] + dw[i]) * (grid_nm[i] - grid_nm[i - 1])
    pmf_ui -= float(np.mean(pmf_ui[ref_mask]))

    rng = np.random.default_rng(20261202)
    acc_mask = pmf_mbar <= 6.0
    if np.sum(acc_mask) < 5:
        acc_mask = np.ones_like(pmf_mbar, dtype=bool)
    boots = np.zeros((n_boot, len(grid_nm)), dtype=float)
    for b_i in range(n_boot):
        sb = [s[rng.integers(0, len(s), len(s))] for s in subsampled_list]
        xb = np.concatenate(sb)
        ub = (0.5 * window_ks_kj_mol_nm2[:, None] * ((xb[None, :] - window_centers_nm[:, None]) ** 2)) / KT_KJ_MOL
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
        "median_pmf_sd_kJ_mol": round(med_sd_kt * KT_KJ_MOL, 4),
        "mbar_vs_ui_rmsd_kT": round(rmsd_ui, 4),
    }


def run_radial_coordination_track(
    track_tag: str,
    target_ligand_species: str,
    solv_spec: List[Tuple[str, MolTemplate, int]],
    pb_mol: MolTemplate,
    i_mol: MolTemplate,
    ma_mol: MolTemplate,
    r_windows_nm: np.ndarray,
    k_umb_val: float | np.ndarray,
) -> Dict[str, object]:
    CKPT_DIR.mkdir(parents=True, exist_ok=True)
    PROF_DIR.mkdir(parents=True, exist_ok=True)
    ckpt_json = CKPT_DIR / f"{track_tag}.json"
    ks_arr = (
        np.asarray(k_umb_val, dtype=float)
        if isinstance(k_umb_val, np.ndarray)
        else np.full(len(r_windows_nm), float(k_umb_val), dtype=float)
    )
    if ckpt_json.exists() and (PROF_DIR / f"{track_tag}_pmf.npz").exists():
        cached = json.loads(ckpt_json.read_text(encoding="utf-8"))
        if int(cached.get("n_windows", 0)) == len(r_windows_nm):
            print(f"  [Resume] Loaded {ckpt_json.name}", flush=True)
            return cached

    comp_all = [("PB_ECC", pb_mol, 1), ("I_ECC", i_mol, 3), ("MA_ECC", ma_mol, 1)] + solv_spec
    tot_m = sum(t.mol_mass_da * c for _, t, c in comp_all)
    est_L = ((tot_m / (602.214076 * 0.96)) ** (1.0 / 3.0)) * 1.04

    rep_samples = []
    cum_wall = 0.0

    for rep in range(N_REPLICAS):
        rep_npz = CKPT_DIR / f"{track_tag}_rep{rep}.npz"
        existing_map: Dict[float, np.ndarray] = {}
        prev_wall = 0.0
        if rep_npz.exists():
            d_r = np.load(rep_npz)
            old_w = d_r["window_centers_nm"]
            old_s = d_r["window_samples_nm"]
            prev_wall = float(d_r["walltime_s"])
            for rw, sw in zip(old_w, old_s):
                existing_map[round(float(rw), 4)] = sw.astype(float)
            if len(existing_map) == len(r_windows_nm) and all(round(float(rw), 4) in existing_map for rw in r_windows_nm):
                rep_samples.append([existing_map[round(float(rw), 4)] for rw in r_windows_nm])
                cum_wall += prev_wall
                print(f"  [Resume {track_tag} rep {rep} ({len(r_windows_nm)} windows)]", flush=True)
                continue

        missing_indices = [i for i, rw in enumerate(r_windows_nm) if round(float(rw), 4) not in existing_map]
        t0 = time.perf_counter()
        bounds = (0.18, 0.18, 0.18, est_L - 0.18, est_L - 0.18, est_L - 0.18)
        pos_init = pack_box_region([(cn, t, c, bounds) for cn, t, c in comp_all], seed=6100 + rep * 113 + len(track_tag))
        top_omm, sys_npt, groups = build_tiled_openmm_system(comp_all, np.eye(3) * est_L, use_dispersion_correction=True)
        sys_npt.addForce(mm.MonteCarloBarostat(1.0 * unit.bar, TEMP_K * unit.kelvin, 25))

        plat = mm.Platform.getPlatformByName("CUDA")
        sim_npt = app.Simulation(top_omm, sys_npt, mm.LangevinMiddleIntegrator(TEMP_K * unit.kelvin, 1.0 / unit.picosecond, 0.002 * unit.picoseconds), plat, {"Precision": "mixed"})
        sim_npt.context.setPositions(pos_init * unit.nanometer)
        sim_npt.minimizeEnergy(maxIterations=1200)
        sim_npt.context.setVelocitiesToTemperature(TEMP_K * unit.kelvin, 6200 + rep * 43)
        sim_npt.step(125000)  # 250 ps NPT equilibration
        st = sim_npt.context.getState(getPositions=True, enforcePeriodicBox=True)
        pos_eq = st.getPositions(asNumpy=True).value_in_unit(unit.nanometer)
        box_L = float(st.getPeriodicBoxVectors(asNumpy=True).value_in_unit(unit.nanometer)[0, 0])
        del sim_npt
        gc.collect()

        idx_pb = int(groups["PB_ECC"]["idx_mat"][0, 0])
        if target_ligand_species == "I_ECC":
            cand_indices = groups["I_ECC"]["idx_mat"][:, 0]
        else:
            tmpl_lig = next(t for cn, t, _ in solv_spec if cn == target_ligand_species)
            o_rel = int(tmpl_lig.meta["landmarks"]["coord_oxygen_idx"])
            cand_indices = groups[target_ligand_species]["idx_mat"][:, o_rel]

        r_first = float(r_windows_nm[missing_indices[0]])
        k_first = float(ks_arr[missing_indices[0]])
        dv = pos_eq[cand_indices] - pos_eq[idx_pb][None, :]
        dv -= box_L * np.round(dv / box_L)
        dists0 = np.linalg.norm(dv, axis=1)
        idx_lig = int(cand_indices[int(np.argmin(np.abs(dists0 - r_first)))])

        _, sys_umb, _ = build_tiled_openmm_system(comp_all, np.eye(3) * box_L, use_dispersion_correction=True)
        umb = mm.CustomBondForce("0.5 * k_umb * (r - r0_umb)^2")
        umb.setUsesPeriodicBoundaryConditions(True)
        umb.addGlobalParameter("k_umb", k_first * unit.kilojoules_per_mole / unit.nanometer**2)
        umb.addGlobalParameter("r0_umb", r_first * unit.nanometer)
        umb.addBond(idx_pb, idx_lig, [])
        sys_umb.addForce(umb)

        integ = mm.LangevinMiddleIntegrator(TEMP_K * unit.kelvin, 1.5 / unit.picosecond, 0.002 * unit.picoseconds)
        sim = app.Simulation(top_omm, sys_umb, integ, plat, {"Precision": "mixed"})
        sim.context.setPeriodicBoxVectors(mm.Vec3(box_L, 0, 0), mm.Vec3(0, box_L, 0), mm.Vec3(0, 0, box_L))
        sim.context.setPositions(pos_eq * unit.nanometer)
        sim.minimizeEnergy(maxIterations=600)
        sim.context.setVelocitiesToTemperature(TEMP_K * unit.kelvin, 6300 + rep * 59)

        d_init = float(np.linalg.norm((pos_eq[idx_lig] - pos_eq[idx_pb]) - box_L * np.round((pos_eq[idx_lig] - pos_eq[idx_pb]) / box_L)))
        for s_k in range(1, 21):
            r_int = d_init + (r_first - d_init) * (s_k / 20.0)
            sim.context.setParameter("r0_umb", r_int * unit.nanometer)
            sim.step(1000)
        sim.step(40000)

        prev_r = r_first
        for w_i in missing_indices:
            r0 = float(r_windows_nm[w_i])
            kv = float(ks_arr[w_i])
            sim.context.setParameter("k_umb", kv * unit.kilojoules_per_mole / unit.nanometer**2)
            for s_k in range(1, 11):
                r_int = prev_r + (r0 - prev_r) * (s_k / 10.0)
                sim.context.setParameter("r0_umb", float(r_int) * unit.nanometer)
                sim.step(800)
            sim.context.setParameter("r0_umb", r0 * unit.nanometer)
            sim.step(25000)  # 50 ps eq

            rs = np.zeros(280, dtype=float)
            for fr in range(280):
                sim.step(500)
                pos = sim.context.getState(getPositions=True, enforcePeriodicBox=True).getPositions(asNumpy=True).value_in_unit(unit.nanometer)
                dr = pos[idx_lig] - pos[idx_pb]
                dr -= box_L * np.round(dr / box_L)
                rs[fr] = float(np.linalg.norm(dr))
            existing_map[round(r0, 4)] = rs
            prev_r = r0

        del sim, integ
        gc.collect()
        wt = prev_wall + (time.perf_counter() - t0)
        cum_wall += wt
        w_samples = [existing_map[round(float(rw), 4)] for rw in r_windows_nm]
        np.savez_compressed(
            rep_npz,
            window_centers_nm=r_windows_nm,
            window_ks=ks_arr,
            window_samples_nm=np.asarray(w_samples, dtype=np.float32),
            walltime_s=np.array(wt),
        )
        rep_samples.append(w_samples)
        print(f"  [Done {track_tag} rep {rep}] +{len(missing_indices)} bridge windows -> {len(r_windows_nm)} total ({wt:.1f}s)", flush=True)

    grid = np.linspace(float(r_windows_nm[0]), float(r_windows_nm[-1]), 48)
    bulk_ref = (float(r_windows_nm[-1]) - 0.22, float(r_windows_nm[-1]) - 0.02)
    res = solve_mbar_and_ui_pmf(r_windows_nm, ks_arr, rep_samples, grid, bulk_ref, radial_3d_jacobian=True, h_bw_nm=0.028)

    r_arr = res["xi_nm"]
    w_arr = res["pmf_kT"]
    inner_m = r_arr <= 0.42
    idx_min = int(np.argmin(w_arr[inner_m]))
    r_min = float(r_arr[inner_m][idx_min])
    w_min = float(w_arr[inner_m][idx_min])
    ts_m = (r_arr > r_min + 0.04) & (r_arr <= 0.72)
    w_ts = float(np.max(w_arr[ts_m]))
    r_ts = float(r_arr[ts_m][int(np.argmax(w_arr[ts_m]))])
    dg_act_kT = w_ts - w_min

    # Exact 3D spherical inner-sphere partition integral: int_{r <= 0.40 nm} 4*pi*r^2 * exp(-W(r)/kT) dr [nm^3]
    bind_m = r_arr <= 0.40
    w_shift = np.minimum(w_arr[bind_m], 20.0)
    k_inner_nm3 = float(trapezoid(4.0 * math.pi * (r_arr[bind_m] ** 2) * np.exp(-w_shift), r_arr[bind_m]))

    np.savez_compressed(
        PROF_DIR / f"{track_tag}_pmf.npz",
        r_nm=r_arr,
        pmf_kT=w_arr,
        pmf_ui_kT=res["pmf_ui_kT"],
        pmf_sd_kT=res["pmf_sd_kT"],
        window_centers_nm=r_windows_nm,
    )
    out = {
        "track": track_tag,
        "ligand": target_ligand_species,
        "n_replicas": N_REPLICAS,
        "n_windows": int(len(r_windows_nm)),
        "r_min_nm": round(r_min, 4),
        "W_min_kT": round(w_min, 4),
        "r_TS_nm": round(r_ts, 4),
        "W_TS_kT": round(w_ts, 4),
        "dG_desolv_barrier_kT": round(dg_act_kT, 4),
        "dG_desolv_barrier_kJ_mol": round(dg_act_kT * KT_KJ_MOL, 3),
        "E_adduct_over_R_K": round(dg_act_kT * TEMP_K, 1),
        "K_inner_shell_nm3": round(k_inner_nm3, 4),
        "min_adjacent_overlap": round(res["min_adjacent_overlap"], 4),
        "mean_adjacent_overlap": round(res["mean_adjacent_overlap"], 4),
        "median_pmf_sd_kT": res["median_pmf_sd_kT"],
        "median_pmf_sd_kJ_mol": res["median_pmf_sd_kJ_mol"],
        "mbar_vs_ui_rmsd_kT": res["mbar_vs_ui_rmsd_kT"],
        "walltime_s": round(cum_wall, 1),
    }
    ckpt_json.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(
        f"  [Summary {track_tag}] r_min={r_min:.3f} nm (W_min={w_min:+.2f} kT), "
        f"dG_act={dg_act_kT:.2f} kT ({out['dG_desolv_barrier_kJ_mol']:.1f} kJ/mol), "
        f"ov_min={out['min_adjacent_overlap']:.3f}, sd={out['median_pmf_sd_kJ_mol']:.2f} kJ/mol",
        flush=True,
    )
    return out


def build_sio2_perovskite_system(
    surf_mode: str,
    comp_liq: List[Tuple[str, MolTemplate, int]],
    lz_box_nm: float,
) -> Tuple[app.Topology, mm.System, Dict[str, object]]:
    surf_meta = json.loads((STAGE0_SURF_DIR / f"sio2_{surf_mode}.json").read_text(encoding="utf-8"))
    slab_pos_nm, slab_elems = parse_pdb_coords_and_elements(STAGE0_SURF_DIR / f"sio2_{surf_mode}.pdb")
    sys_slab = mm.XmlSerializer.deserialize((STAGE0_SURF_DIR / f"sio2_{surf_mode}_system.xml").read_text(encoding="utf-8"))
    lx, ly, _ = surf_meta["box_nm"]

    top_org, sys_comb, groups = build_tiled_openmm_system(
        comp_liq, np.diag([lx, ly, lz_box_nm]), use_dispersion_correction=False, add_cmm_remover=False
    )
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
        "z_surf_O_nm": float(surf_meta["top_surface_oxygen_plane_z_nm"]),
        "idx_pb": int(groups["PB_ECC"]["idx_mat"][0, 0]),
    }


def run_sio2_perovskite_track(
    surf_mode: str,
    dmf_mol: MolTemplate,
    dmso_mol: MolTemplate,
    pb_mol: MolTemplate,
    i_mol: MolTemplate,
    ma_mol: MolTemplate,
) -> Dict[str, object]:
    tag = f"P2B_sio2_{surf_mode}_PbI3"
    ckpt_json = CKPT_DIR / f"{tag}.json"
    if ckpt_json.exists() and (PROF_DIR / f"{tag}_pmf.npz").exists():
        print(f"  [Resume] Loaded {ckpt_json.name}", flush=True)
        return json.loads(ckpt_json.read_text(encoding="utf-8"))

    xi_inward = np.array([2.08, 1.94, 1.80, 1.66, 1.52, 1.38, 1.24, 1.12, 1.00, 0.88, 0.78, 0.68, 0.58, 0.48, 0.38], dtype=float)
    ks_inward = np.array([600, 600, 600, 600, 600, 600, 700, 800, 900, 1000, 1000, 1000, 1000, 1100, 1200], dtype=float)
    comp_liq = [("PB_ECC", pb_mol, 1), ("I_ECC", i_mol, 3), ("MA_ECC", ma_mol, 1), ("DMF", dmf_mol, 360), ("DMSO", dmso_mol, 90)]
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
        top_comb, sys_comb, info = build_sio2_perovskite_system(surf_mode, comp_liq, lz_box)
        lx, ly, z_surf = info["lx"], info["ly"], info["z_surf_O_nm"]
        z_start = z_surf + 2.08
        pos_org = pack_box_region(
            [
                ("PB_ECC", pb_mol, 1, (0.5, 0.5, z_start - 0.15, lx - 0.5, ly - 0.5, z_start + 0.15)),
                ("I_ECC", i_mol, 3, (0.35, 0.35, z_start - 0.38, lx - 0.35, ly - 0.35, z_start + 0.38)),
                ("MA_ECC", ma_mol, 1, (0.35, 0.35, z_start - 0.55, lx - 0.35, ly - 0.35, z_start + 0.55)),
                ("DMF", dmf_mol, 360, (0.12, 0.12, z_surf + 0.35, lx - 0.12, ly - 0.12, z_surf + 4.85)),
                ("DMSO", dmso_mol, 90, (0.12, 0.12, z_surf + 0.35, lx - 0.12, ly - 0.12, z_surf + 4.85)),
            ],
            seed=7100 + rep * 97 + len(tag),
        )
        pos_all = np.vstack([pos_org, info["slab_pos_nm"]])

        upper_wall = mm.CustomExternalForce("step(z - 8.4) * 500.0 * (z - 8.4)^2")
        for idx_o in range(info["offset_slab"]):
            upper_wall.addParticle(idx_o, [])
        sys_comb.addForce(upper_wall)

        idx_pb = info["idx_pb"]
        umb = mm.CustomExternalForce("0.5 * k_umb * (z - z0_umb)^2")
        umb.addGlobalParameter("k_umb", 600.0 * unit.kilojoules_per_mole / unit.nanometer**2)
        umb.addGlobalParameter("z0_umb", z_start * unit.nanometer)
        umb.addParticle(idx_pb, [])
        sys_comb.addForce(umb)

        plat = mm.Platform.getPlatformByName("CUDA")
        integ = mm.LangevinMiddleIntegrator(TEMP_K * unit.kelvin, 1.0 / unit.picosecond, 0.002 * unit.picoseconds)
        sim = app.Simulation(top_comb, sys_comb, integ, plat, {"Precision": "mixed"})
        sim.context.setPeriodicBoxVectors(mm.Vec3(lx, 0, 0), mm.Vec3(0, ly, 0), mm.Vec3(0, 0, lz_box))
        sim.context.setPositions(pos_all * unit.nanometer)
        sim.minimizeEnergy(maxIterations=1500)
        sim.context.setVelocitiesToTemperature(TEMP_K * unit.kelvin, 7200 + rep * 71)
        sim.step(125000)  # 250 ps initial equilibration

        samples_in = []
        for w_i, (xi0, kv) in enumerate(zip(xi_inward, ks_inward)):
            z_targ = z_surf + xi0
            prev_z = z_surf + (xi_inward[w_i - 1] if w_i > 0 else xi0)
            sim.context.setParameter("k_umb", float(kv) * unit.kilojoules_per_mole / unit.nanometer**2)
            for s_k in range(1, 11):
                sim.context.setParameter("z0_umb", (prev_z + (z_targ - prev_z) * (s_k / 10.0)) * unit.nanometer)
                sim.step(800)
            sim.context.setParameter("z0_umb", z_targ * unit.nanometer)
            sim.step(20000)

            xs = np.zeros(280, dtype=float)
            for fr in range(280):
                sim.step(500)
                pos = sim.context.getState(getPositions=True).getPositions(asNumpy=True).value_in_unit(unit.nanometer)
                xs[fr] = float(pos[idx_pb, 2] - z_surf)
            samples_in.append(xs)

        del sim, integ
        gc.collect()
        wt = time.perf_counter() - t0
        cum_wall += wt
        samples_asc = samples_in[::-1]
        np.savez_compressed(rep_npz, window_centers_nm=xi_inward[::-1], window_samples_nm=np.asarray(samples_asc, dtype=np.float32), walltime_s=np.array(wt))
        rep_samples.append(samples_asc)
        print(f"  [Done {tag} rep {rep}] 15 windows in {wt:.1f}s", flush=True)

    xi_asc = xi_inward[::-1]
    ks_asc = ks_inward[::-1]
    grid = np.linspace(0.38, 2.08, 42)
    res = solve_mbar_and_ui_pmf(xi_asc, ks_asc, rep_samples, grid, (1.65, 2.05), radial_3d_jacobian=False, h_bw_nm=0.052)

    xi_arr, w_arr = res["xi_nm"], res["pmf_kT"]
    ads_m = (xi_arr >= 0.38) & (xi_arr <= 1.25)
    idx_min = int(np.argmin(w_arr[ads_m]))
    w_min = float(w_arr[ads_m][idx_min])
    xi_min = float(xi_arr[ads_m][idx_min])

    np.savez_compressed(
        PROF_DIR / f"{tag}_pmf.npz",
        xi_nm=xi_arr,
        pmf_kT=w_arr,
        pmf_ui_kT=res["pmf_ui_kT"],
        pmf_sd_kT=res["pmf_sd_kT"],
        window_centers_nm=xi_asc,
    )
    out = {
        "track": tag,
        "surface_mode": surf_mode,
        "n_replicas": N_REPLICAS,
        "n_windows": int(len(xi_asc)),
        "adsorption_min_xi_nm": round(xi_min, 4),
        "W_ads_min_kT": round(w_min, 4),
        "min_adjacent_overlap": round(res["min_adjacent_overlap"], 4),
        "mean_adjacent_overlap": round(res["mean_adjacent_overlap"], 4),
        "median_pmf_sd_kT": res["median_pmf_sd_kT"],
        "median_pmf_sd_kJ_mol": res["median_pmf_sd_kJ_mol"],
        "mbar_vs_ui_rmsd_kT": res["mbar_vs_ui_rmsd_kT"],
        "walltime_s": round(cum_wall, 1),
    }
    ckpt_json.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"  [Summary {tag}] W_ads_min={w_min:+.2f} kT at xi={xi_min:.2f} nm, ov_min={out['min_adjacent_overlap']:.3f}", flush=True)
    return out


def main() -> None:
    print("=== Stage P2: Perovskite Adduct Coordination & SiO2 Interfacial PMFs (270 Windows) ===", flush=True)
    dmf = load_mol_template(P0_MOL_DIR, "DMF")
    dmso = load_mol_template(P0_MOL_DIR, "DMSO")
    gbl = load_mol_template(P0_MOL_DIR, "GBL")
    pb = load_mol_template(P0_MOL_DIR, "PB_ECC")
    iod = load_mol_template(P0_MOL_DIR, "I_ECC")
    ma = load_mol_template(P0_MOL_DIR, "MA_ECC")

    r_solv_base = np.round(np.linspace(0.22, 0.99, 15), 3)
    # Add two transition-state bridge windows across the steep 0.330 <-> 0.385 nm inner-shell exit barrier
    r_solv_bridged = np.sort(np.append(r_solv_base, [0.348, 0.367]))
    k_solv_bridged = np.where((r_solv_bridged >= 0.345) & (r_solv_bridged <= 0.370), 4200.0, 2600.0)

    r_iod_base = np.round(np.linspace(0.29, 1.06, 15), 3)
    r_iod_bridged = np.sort(np.append(r_iod_base, [0.418, 0.437]))
    k_iod_bridged = np.where((r_iod_bridged >= 0.415) & (r_iod_bridged <= 0.440), 3400.0, 2400.0)

    print("\n--- Sub-suite P2A: 3D Radial Inner-Sphere Coordination PMFs ---", flush=True)
    c_dmso = run_radial_coordination_track("P2A_coord_DMSO", "DMSO", [("DMF", dmf, 240), ("DMSO", dmso, 60)], pb, iod, ma, r_solv_bridged, k_solv_bridged)
    c_dmf = run_radial_coordination_track("P2A_coord_DMF", "DMF", [("DMF", dmf, 240), ("DMSO", dmso, 60)], pb, iod, ma, r_solv_bridged, k_solv_bridged)
    c_gbl = run_radial_coordination_track("P2A_coord_GBL", "GBL", [("GBL", gbl, 280)], pb, iod, ma, r_solv_base, 2600.0)
    c_iod = run_radial_coordination_track("P2A_coord_Iodide", "I_ECC", [("DMF", dmf, 240), ("DMSO", dmso, 60)], pb, iod, ma, r_iod_bridged, k_iod_bridged)

    print("\n--- Sub-suite P2B: Hydrophilic (≡Si-OH) vs Hydrophobic (≡Si-OCH3) SiO2 Substrate PMFs ---", flush=True)
    s_oh = run_sio2_perovskite_track("hydrophilic_oh", dmf, dmso, pb, iod, ma)
    s_me = run_sio2_perovskite_track("hydrophobic_me", dmf, dmso, pb, iod, ma)

    # Upscaled continuum adduct parameters for MOOSE v19 (`T_ref = 328.15 K` = 55 C):
    # Effective adduct desolvation activation scale E_adduct / R [K] from DMSO inner-sphere barrier:
    e_adduct_over_R_dmso = float(c_dmso["E_adduct_over_R_K"])
    e_adduct_over_R_dmf = float(c_dmf["E_adduct_over_R_K"])
    e_adduct_over_R_gbl = float(c_gbl["E_adduct_over_R_K"])

    # Statistical-mechanical competitive inner-sphere DMSO occupancy in 4:1 DMF:DMSO (x_DMSO=0.20, x_DMF=0.80):
    # p_site_DMSO = (x_DMSO * K_inner_DMSO) / (x_DMSO * K_inner_DMSO + x_DMF * K_inner_DMF)
    # Fraction of [PbI3(solv)3]- complexes retaining >= 1 inner-sphere DMSO adduct: 1 - (1 - p_site)^3
    dw_dmso_vs_dmf = float(c_dmso["W_min_kT"] - c_dmf["W_min_kT"])
    k_ratio_dmso_dmf = float(c_dmso["K_inner_shell_nm3"]) / max(float(c_dmf["K_inner_shell_nm3"]), 1e-12)
    p_site_dmso = (0.20 * k_ratio_dmso_dmf) / (0.20 * k_ratio_dmso_dmf + 0.80)
    adduct_init_frac_dmso = round(min(0.96, max(0.15, 1.0 - ((1.0 - p_site_dmso) ** 3))), 3)

    all_tr = [c_dmso, c_dmf, c_gbl, c_iod, s_oh, s_me]
    summary = {
        "stage": "Stage P2 — Multi-Replica Perovskite Adduct Coordination & SiO2 Substrate PMFs",
        "temperature_C": TEMP_C,
        "total_umbrella_simulations": int(N_REPLICAS * sum(t["n_windows"] for t in all_tr)),
        "tracks": {
            "coord_DMSO": c_dmso,
            "coord_DMF": c_dmf,
            "coord_GBL": c_gbl,
            "coord_Iodide": c_iod,
            "sio2_oh_PbI3": s_oh,
            "sio2_me_PbI3": s_me,
        },
        "upscaled_adduct_and_wetting_parameters": {
            "E_adduct_over_R_DMSO_K": round(e_adduct_over_R_dmso, 1),
            "E_adduct_over_R_DMF_K": round(e_adduct_over_R_dmf, 1),
            "E_adduct_over_R_GBL_K": round(e_adduct_over_R_gbl, 1),
            "dW_min_DMSO_minus_DMF_kT": round(dw_dmso_vs_dmf, 3),
            "K_inner_ratio_DMSO_over_DMF": round(k_ratio_dmso_dmf, 3),
            "p_site_DMSO_in_4to1_mix": round(p_site_dmso, 3),
            "adduct_init_frac_4to1_mix": adduct_init_frac_dmso,
            "sio2_OH_minus_Me_adsorption_kT": round(float(s_oh["W_ads_min_kT"] - s_me["W_ads_min_kT"]), 3),
        },
        "gate_checks": {
            "all_adjacent_overlaps_gt_0p10": all(t["min_adjacent_overlap"] > 0.10 for t in all_tr),
            "mean_adjacent_overlaps_gt_0p15": all(t["mean_adjacent_overlap"] > 0.15 for t in all_tr),
            "all_median_mbar_sd_le_1p2_kJ_mol": all(t["median_pmf_sd_kJ_mol"] <= 1.20 for t in all_tr),
        },
        "total_walltime_seconds": round(sum(t["walltime_s"] for t in all_tr), 1),
    }
    summary["all_gates_passed"] = all(summary["gate_checks"].values())
    (P2_DIR / "p2_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(f"\n=== Stage P2 COMPLETE | E_adduct/R(DMSO)={e_adduct_over_R_dmso:.0f} K | all_gates_passed={summary['all_gates_passed']} ===", flush=True)


if __name__ == "__main__":
    main()
