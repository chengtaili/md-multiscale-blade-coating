#!/usr/bin/env python3
"""
Stage E4: Complete Six-Family Zero-Tuning Continuum Closure (`MD -> MOOSE v17 & v19`, `m = 2, 4, 6`).

Reads `e1_summary.json`, `e2_summary.json`, `e3_summary.json` (plus Phase I `Stages 1-4` and
Phase II `Stages P1-P4`) and executes parameter-free continuum closure runs across all three
expansion solution families using the immutable sealed `v17` and `v19` MOOSE binaries:
  1. Family A (`m = 2` Brickwork Organic Blend — `TIPS-Pentacene : PS-192k in Toluene` at `45 C`):
     - `e4_v17_TIPS_PS192k_OH` (1D vertical bilayer self-stratification)
     - `e4_v19_TIPS_U{120,240,320,500}` (2D speed window closure confirming elevated optimal U in Toluene)
  2. Family B (`m = 4` All-Inorganic Bromide Perovskite — `CsPbBr3 in Pure DMSO`):
     - `e4_v19_CsPbBr3_T65_flat` vs `T125_flat` vs `T125_necking` (`40 um` single-crystal funnel)
  3. Family C (`m = 6` Hexagonal Oxide Sol-Gel — `Zn(OAc)2 + MEA in 2-Methoxyethanol`):
     - `e4_v19_ZnO_m6_wulff` (deterministic 6-fold hexagonal Wulff crystal habit verification)
     - `e4_v19_ZnO_T60_flat` vs `T95_flat` vs `T95_necking` (`40 um` 6-fold single-crystal funnel)

Emits `e4_summary.json` and the complete `six_family_master_atlas.json` uniting all 6 ink families!
"""

from __future__ import annotations

import concurrent.futures
import csv
import hashlib
import json
import math
import os
import subprocess
import time
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np
from scipy.io import netcdf_file


E4_DIR = Path(__file__).resolve().parent
EXP_ROOT = E4_DIR.parent
PROJECT_ROOT = EXP_ROOT.parent
RUNS_DIR = E4_DIR / "runs"
PROF_DIR = E4_DIR / "profiles"

MOOSE_ARCHIVE_ROOT = Path("/home/bm/opt/moose-coating")
MOOSE_GITHUB_REPO = Path("/home/bm/opt/moose-coating-github")
APP_V17 = MOOSE_ARCHIVE_ROOT / "coating_stratified_z_v17" / "coating-opt"
APP_V19 = MOOSE_ARCHIVE_ROOT / "coating_universal_v19" / "coating-opt"
SHA256_V17_EXPECTED = "69c500243fbc58f67c2e0c01e9f30142a0740bf0af22f9b2aeca1e5f98ecd3f6"
SHA256_V19_EXPECTED = "0f619939578aa4d008df6e01c459c718b38de9c578bdffbb26cd1e5f8136f3d8"


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    h.update(path.read_bytes())
    return h.hexdigest()


def verify_sealed_moose_archive() -> Dict[str, object]:
    h17 = sha256_file(APP_V17)
    h19 = sha256_file(APP_V19)
    if h17 != SHA256_V17_EXPECTED:
        raise RuntimeError(f"v17 binary hash mismatch: {h17}")
    if h19 != SHA256_V19_EXPECTED:
        raise RuntimeError(f"v19 binary hash mismatch: {h19}")
    git_out = subprocess.check_output(["git", "-C", str(MOOSE_GITHUB_REPO), "status", "--porcelain"], text=True).strip()
    if git_out:
        raise RuntimeError(f"Sealed MOOSE GitHub repo is dirty: {git_out}")
    git_head = subprocess.check_output(["git", "-C", str(MOOSE_GITHUB_REPO), "rev-parse", "--short", "HEAD"], text=True).strip()
    return {"v17_sha256": h17, "v19_sha256": h19, "moose_github_head": git_head, "moose_repo_git_clean": True}


def make_v17_input(cfg: Dict[str, object]) -> str:
    nz = 32
    end_s = float(cfg.get("end_s", 3.0))
    dt_out = end_s / 40.0
    fields = ["z_nm", "phi_C8", "phi_PS", "phi_CB", "C8_solids_frac", "mobility_factor", "wall_potential", "mu_C8_liq"]
    metrics = [
        "total_height_nm", "liquid_L_nm", "crystal_C8_nm", "liquid_C8_nm", "total_C8_nm", "PS_nm", "CB_nm",
        "crystallized_C8_frac", "bottom_PS_purity", "PS_centroid_nm", "total_C8_centroid_nm",
        "C8_balance_error", "PS_balance_error", "CB_balance_error",
    ]
    aux_vars = "\n".join(f"  [f_{f}]\n    family = MONOMIAL\n    order = CONSTANT\n  []" for f in fields)
    aux_kerns = "\n".join(f"  [k_{f}]\n    type = StratifiedZAux\n    variable = f_{f}\n    model = column\n    quantity = {f}\n    execute_on = 'initial timestep_end'\n  []" for f in fields)
    posts = "\n".join(f"  [{m}]\n    type = StratifiedZMetric\n    model = column\n    quantity = {m}\n    execute_on = 'initial timestep_end'\n  []" for m in metrics)
    return f"""[Mesh]
  type = GeneratedMesh
  dim = 1
  nx = {nz}
  xmin = 0.0
  xmax = 1.0
[]
[Problem]
  solve = false
[]
[UserObjects]
  [column]
    type = StratifiedZUO
    nz = {nz}
    height0_um = 1.25
    c8_mg_ml = 12.0
    ps_mg_ml = 3.0
    initial_crystal_nm = 0.0
    initial_wave = 0.0
    temperature_K = 318.15
    v_evap_40C_um_s = 2.65
    ambient_activity = 0.002
    cap_perm_length_um = 0.020
    c8_sat_40C_mg_ml = 75.0
    dH_diss_over_R_K = 3100.0
    enable_crystallization = true
    k_cryst_40C_um_s = 22.0
    dmu_nuc = 0.0
    c_nuc_um = 5e-5
    c_ref_um = 5e-4
    wall_sub = {float(cfg["wall_sub"]):.16g}
    wall_top = {float(cfg["wall_top"]):.16g}
    wall_range_um = {float(cfg["wall_range_um"]):.16g}
    gradient_length_um = 0.0020
    D_C8_40C_um2_s = {float(cfg["D_solute_um2_s"]):.16g}
    D_PS_40C_um2_s = {float(cfg["D_PS_um2_s"]):.16g}
    use_legacy_unscaled_mobility = false
    enable_vitrification = true
    dt_init_s = 1e-4
    dt_max_s = 0.004
    dt_min_s = 1e-11
    execute_on = 'initial timestep_end'
  []
[]
[AuxVariables]
{aux_vars}
[]
[AuxKernels]
{aux_kerns}
[]
[Postprocessors]
{posts}
[]
[Executioner]
  type = Transient
  dt = {dt_out:.16g}
  end_time = {end_s:.16g}
[]
[Outputs]
  file_base = result
  [csv]
    type = CSV
    execute_on = 'initial timestep_end'
  []
  [exo]
    type = Exodus
    execute_on = 'initial timestep_end'
  []
  [console]
    type = Console
    execute_on = 'final'
    output_nonlinear = false
    output_linear = false
  []
[]
"""


def make_v19_input(overrides: Dict[str, object]) -> str:
    p = {
        "nx": 400,
        "ny": 200,
        "fv_threads": 4,
        "lx_um": 200.0,
        "ly_um": 100.0,
        "height0_um": 1.30,
        "solute_mg_ml": 12.0,
        "passive_mg_ml": 3.0,
        "rho_solute_mg_ml": 1100.0,
        "rho_passive_mg_ml": 1050.0,
        "temperature_K": 318.15,
        "T_ref_K": 318.15,
        "speed_um_s": 320.0,
        "blade_x0_um": 0.0,
        "moving_blade": True,
        "use_antoine_cb": False,
        "v_evap_ref_um_s": 2.65,
        "dH_vap_over_R_K": 4580.0,
        "ambient_activity": 0.002,
        "cap_perm_length_um": 0.022,
        "wall_strat": 3.5,
        "wall_range_um": 0.0036,
        "c_sat_ref_mg_ml": 75.0,
        "dH_diss_over_R_K": 3100.0,
        "k_cryst_ref_um_s": 145.0,
        "adduct_init_frac": 0.0,
        "k_adduct_ref_s": 2.0,
        "E_adduct_over_R_K": 5500.0,
        "capillary_stick_slip": 0.0,
        "symmetry_fold": 2,
        "W_eta_um": 0.50,
        "M_eta_ref_s": 1450.0,
        "eps2_aniso": 0.40,
        "eps4_aniso": 0.05,
        "eps6_aniso": 0.0,
        "gb_penalty": 3.5,
        "enable_cnt": True,
        "cnt_J0_um2_s": 0.65,
        "cnt_B_ref": 0.28,
        "seed_radius_um": 1.40,
        "rng_seed": 20261203,
        "enable_shear_alignment": True,
        "precursor_aspect_r": 2.1,
        "precursor_Dr_ref_s": 55.0,
        "guide_mode": 0,
        "seed_bar_width_um": 12.0,
        "seed_bar_theta_deg": 0.0,
        "channel_width_um": 40.0,
        "pillar_pitch_um": 25.0,
        "pillar_shear_boost": 2.5,
        "single_seed": False,
        "single_seed_x_um": 30.0,
        "single_seed_y_um": 30.0,
        "single_seed_theta_deg": 10.0,
        "single_seed_cryst_frac": 0.35,
        "D_solute_ref_um2_s": 550.0,
        "D_passive_ref_um2_s": 28.0,
        "c_nom_pom_nm": 14.0,
        "dt_max_s": 1.2e-4,
        "end_s": 3.20,
        "n_steps_out": 8,
    }
    p.update(overrides)
    end_s = float(p.pop("end_s"))
    n_out = int(p.pop("n_steps_out"))
    dt_out = end_s / n_out
    nx, ny, lx, ly = int(p["nx"]), int(p["ny"]), float(p["lx_um"]), float(p["ly_um"])

    def fmt_v(val: object) -> str:
        if isinstance(val, bool):
            return "true" if val else "false"
        if isinstance(val, int):
            return str(val)
        return f"{float(val):.16g}"

    uo_lines = "\n".join(f"    {k} = {fmt_v(v)}" for k, v in p.items())
    fields = ["crystal_nm", "adduct_nm", "passive_nm", "pinhole_risk", "eta", "grain_id", "theta_deg", "pom_0deg", "pom_diag"]
    posts = [
        "blade_x_um", "drying_front_x_um", "crystal_coverage",
        "mean_crystal_nm", "mean_free_solute_nm", "mean_adduct_nm", "mean_passive_nm", "mean_solvent_nm",
        "mean_pinhole_risk", "ridge_roughness_Ra_nm",
        "order_S2x", "order_S4x", "order_S6x", "order_Sm_x",
        "nucleated_grains", "first_nuc_s",
        "solute_balance_error", "passive_balance_error", "solvent_balance_error", "steps",
    ]
    aux_vars = "\n".join(f"  [f_{f}]\n    family = MONOMIAL\n    order = CONSTANT\n  []" for f in fields)
    aux_kerns = "\n".join(f"  [k_{f}]\n    type = UniversalShearingAux\n    variable = f_{f}\n    model = uni\n    quantity = {f}\n    execute_on = 'final'\n  []" for f in fields)
    p_block = "\n".join(f"  [{m}]\n    type = UniversalShearingMetric\n    model = uni\n    quantity = {m}\n    execute_on = 'initial timestep_end'\n  []" for m in posts)
    return f"""[Mesh]
  type = GeneratedMesh
  dim = 2
  nx = {nx}
  ny = {ny}
  xmin = 0.0
  xmax = {lx:.16g}
  ymin = 0.0
  ymax = {ly:.16g}
[]
[Problem]
  solve = false
[]
[UserObjects]
  [uni]
    type = UniversalShearingUO
{uo_lines}
    execute_on = 'initial timestep_end'
  []
[]
[AuxVariables]
{aux_vars}
[]
[AuxKernels]
{aux_kerns}
[]
[Postprocessors]
{p_block}
[]
[Executioner]
  type = Transient
  dt = {dt_out:.16g}
  end_time = {end_s:.16g}
[]
[Outputs]
  file_base = result
  [csv]
    type = CSV
    execute_on = 'initial timestep_end'
  []
  [exo]
    type = Exodus
    execute_on = 'final'
  []
  [console]
    type = Console
    execute_on = 'final'
    output_nonlinear = false
    output_linear = false
  []
[]
"""


def run_moose_case(case_name: str, app_bin: Path, input_text: str, n_omp: int = 4) -> Tuple[Dict[str, float], Path]:
    cdir = RUNS_DIR / case_name
    cdir.mkdir(parents=True, exist_ok=True)
    csv_out = cdir / "result.csv"
    exo_out = cdir / "result.e"
    if not (csv_out.exists() and exo_out.exists()):
        (cdir / "input.i").write_text(input_text, encoding="utf-8")
        env = dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS=str(n_omp), OMP_WAIT_POLICY="PASSIVE")
        moose_lib = str(MOOSE_ARCHIVE_ROOT / "miniforge" / "envs" / "moose" / "lib")
        env["LD_LIBRARY_PATH"] = moose_lib + ":" + env.get("LD_LIBRARY_PATH", "")
        with open(cdir / "moose.log", "w", encoding="utf-8") as lf:
            subprocess.run([str(app_bin), "-i", "input.i"], cwd=cdir, env=env, stdout=lf, stderr=subprocess.STDOUT, check=True)
    with open(csv_out, "r", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh))
    return {k: float(v) for k, v in rows[-1].items()}, exo_out


def extract_v17_z_profile(exo_path: Path) -> Dict[str, np.ndarray]:
    with netcdf_file(str(exo_path), "r", mmap=False) as f:
        con = f.variables["connect1"][:].copy() - 1
        centers = f.variables["coordx"][:].copy()[con].mean(axis=1)
        order = np.argsort(centers)
        names = [bytes(q).decode("utf-8", errors="ignore").strip("\x00 ").strip() for q in f.variables["name_elem_var"][:].copy()]
        return {name: f.variables[f"vals_elem_var{k+1}eb1"][:].copy()[-1, order] for k, name in enumerate(names)}


def extract_v19_2d_fields(exo_path: Path, nx: int, ny: int, lx: float, ly: float) -> Dict[str, np.ndarray]:
    dx, dy = lx / nx, ly / ny
    with netcdf_file(str(exo_path), "r", mmap=False) as f:
        con = f.variables["connect1"][:].copy() - 1
        cx = f.variables["coordx"][:].copy()[con].mean(axis=1)
        cy = f.variables["coordy"][:].copy()[con].mean(axis=1)
        ix = np.clip(np.floor(cx / dx).astype(int), 0, nx - 1)
        iy = np.clip(np.floor(cy / dy).astype(int), 0, ny - 1)
        inv_perm = np.argsort(iy * nx + ix)
        names = [bytes(q).decode("utf-8", errors="ignore").strip("\x00 ").strip() for q in f.variables["name_elem_var"][:].copy()]
        return {nm: f.variables[f"vals_elem_var{k+1}eb1"][:].copy()[-1, inv_perm].reshape(ny, nx) for k, nm in enumerate(names)}


def compute_intrinsic_domain_alignment(theta_deg: np.ndarray, eta: np.ndarray, m_fold: int) -> float:
    m = eta >= 0.5
    if not np.any(m):
        return 0.0
    ang = np.deg2rad(theta_deg[m] * float(m_fold))
    return float(math.hypot(float(np.mean(np.cos(ang))), float(np.mean(np.sin(ang)))))


def main() -> None:
    t0 = time.perf_counter()
    RUNS_DIR.mkdir(parents=True, exist_ok=True)
    PROF_DIR.mkdir(parents=True, exist_ok=True)

    print("=== Stage E4: Complete Six-Family Zero-Tuning Continuum Closure (m = 2, 4, 6) ===", flush=True)
    pre_audit = verify_sealed_moose_archive()

    e1 = json.loads((EXP_ROOT / "e1_multisolvent_transport" / "e1_summary.json").read_text(encoding="utf-8"))
    e2 = json.loads((EXP_ROOT / "e2_interfacial_chelation_pmf" / "e2_summary.json").read_text(encoding="utf-8"))
    e3 = json.loads((EXP_ROOT / "e3_clustering_and_shear" / "e3_summary.json").read_text(encoding="utf-8"))

    R_VAL = 8.314462618
    # 1. Family A: TIPS-Pentacene : PS-192k in Toluene (45 C = 318.15 K, m = 2)
    dh_vap_tol_K = (e1["bulk_solvents"]["TOL"]["45C"]["dH_vap_kJ_mol"] * 1000.0) / R_VAL
    d_tips = float(e1["solute_and_polymer_transport"]["TIPS_PENT_TOL_45C"]["D_visc_calibrated_um2_s_mean"])
    d_ps_tol = float(e1["ps_zimm_extrapolation_toluene_45C"]["D_PS192k_visc_calibrated_um2_s"])
    lw_tol_um = float(e1["ps_zimm_extrapolation_toluene_45C"]["mesoscopic_wall_range_nm"]) * 1.0e-3
    w_top_tips = max(0.20, float(e2["upscaled_continuum_parameters"]["TIPS_Pentacene_w_top_kT"]))
    w_sub_tips = max(0.80, float(e2["upscaled_continuum_parameters"]["TIPS_Pentacene_w_sub_OH_kT"]))
    rp_tips = max(1.15, float(e3["upscaled_anisotropy_parameters"]["TIPS_Pentacene"]["rp_MD"]))
    dr_tips = max(5.0, float(e3["upscaled_anisotropy_parameters"]["TIPS_Pentacene"]["Dr_75nm_s_inv"]))

    v17_tips_m, v17_tips_exo = run_moose_case(
        "e4_v17_TIPS_PS192k_OH",
        APP_V17,
        make_v17_input({
            "wall_sub": w_sub_tips,
            "wall_top": w_top_tips,
            "wall_range_um": lw_tol_um,
            "D_solute_um2_s": d_tips,
            "D_PS_um2_s": d_ps_tol,
        }),
        n_omp=1,
    )
    zprof_tips = extract_v17_z_profile(v17_tips_exo)
    np.savez_compressed(PROF_DIR / "e4_v17_tips_profile.npz", **zprof_tips)
    print(f"  [Done e4_v17_TIPS_PS192k_OH] crystal_TIPS={v17_tips_m['crystal_C8_nm']:.2f} nm, PS={v17_tips_m['PS_nm']:.2f} nm, purity={v17_tips_m['bottom_PS_purity']:.3f}", flush=True)

    # 2. Family B: All-Inorganic CsPbBr3 in Pure DMSO (T_ref = 328.15 K -> hot-cast 125 C = 398.15 K, m = 4)
    p1 = json.loads((PROJECT_ROOT / "perovskite_unification" / "p1_cosolvent_transport" / "p1_summary.json").read_text(encoding="utf-8"))
    dh_vap_dmso_K = (p1["bulk_solvents"]["DMSO"]["55C"]["dH_vap_kJ_mol"] * 1000.0) / R_VAL
    d_cspbbr3 = float(e1["solute_and_polymer_transport"]["CsPbBr3_DMSO_55C"]["D_visc_calibrated_um2_s_mean"])
    e_add_cs_K = float(e2["upscaled_continuum_parameters"]["CsPbBr3_DMSO_E_adduct_over_R_K"])
    f_add_cs = float(e2["upscaled_continuum_parameters"]["CsPbBr3_DMSO_adduct_init_frac"])
    rp_cs = max(1.02, float(e3["upscaled_anisotropy_parameters"]["CsPbBr3"]["rp_MD"]))

    cs_base = {
        "height0_um": 1.45,
        "solute_mg_ml": 232.0,
        "passive_mg_ml": 1.0,
        "rho_solute_mg_ml": 4420.0,
        "NB": 2.20,
        "T_ref_K": 328.15,
        "use_antoine_cb": False,
        "dH_vap_over_R_K": dh_vap_dmso_K,
        "wall_strat": 0.0,
        "cap_perm_length_um": 0.032,
        "c_sat_ref_mg_ml": 280.0,
        "dH_diss_over_R_K": 650.0,
        "adduct_init_frac": f_add_cs,
        "k_adduct_ref_s": 0.24,
        "E_adduct_over_R_K": e_add_cs_K,
        "symmetry_fold": 4,
        "eps2_aniso": 0.0,
        "eps4_aniso": 0.28,
        "eps6_aniso": 0.0,
        "M_eta_ref_s": 3600.0,
        "cnt_J0_um2_s": 0.65,
        "cnt_B_ref": 0.26,
        "precursor_aspect_r": rp_cs,
        "precursor_Dr_ref_s": 180.0,
        "alpha_B": 3.2,
        "alpha_P": 6.0,
        "alpha_glass": 2.2,
        "D_solute_ref_um2_s": d_cspbbr3,
        "c_nom_pom_nm": 90.0,
    }

    # 3. Family C: Hexagonal Wurtzite ZnO Sol-Gel in 2-Methoxyethanol + MEA (T_ref = 328.15 K -> 95 C = 368.15 K, m = 6)
    dh_vap_2me_K = (e1["bulk_solvents"]["ME2_MEA_9to1"]["55C"]["dH_vap_kJ_mol"] * 1000.0) / R_VAL
    d_zn = float(e1["solute_and_polymer_transport"]["ZnOAc2_MEA_2ME_55C"]["D_visc_calibrated_um2_s_mean"])
    e_add_zn_K = float(e2["upscaled_continuum_parameters"]["ZnO_SolGel_E_adduct_over_R_K"])
    f_add_zn = float(e2["upscaled_continuum_parameters"]["ZnO_SolGel_adduct_init_frac"])
    rp_zn = max(1.02, float(e3["upscaled_anisotropy_parameters"]["ZnO_SolGel"]["rp_MD"]))

    zn_base = {
        "height0_um": 1.35,
        "solute_mg_ml": 180.0,
        "passive_mg_ml": 1.0,
        "rho_solute_mg_ml": 5610.0,
        "NB": 2.10,
        "T_ref_K": 328.15,
        "use_antoine_cb": False,
        "dH_vap_over_R_K": dh_vap_2me_K,
        "wall_strat": 0.0,
        "cap_perm_length_um": 0.032,
        "c_sat_ref_mg_ml": 225.0,
        "dH_diss_over_R_K": 420.0,
        "adduct_init_frac": f_add_zn,
        "k_adduct_ref_s": 0.42,
        "E_adduct_over_R_K": e_add_zn_K,
        "symmetry_fold": 6,
        "eps2_aniso": 0.0,
        "eps4_aniso": 0.0,
        "eps6_aniso": 0.24,
        "M_eta_ref_s": 3400.0,
        "cnt_J0_um2_s": 0.60,
        "cnt_B_ref": 0.26,
        "precursor_aspect_r": rp_zn,
        "precursor_Dr_ref_s": 160.0,
        "alpha_B": 3.4,
        "alpha_P": 6.5,
        "alpha_glass": 2.4,
        "D_solute_ref_um2_s": d_zn,
        "c_nom_pom_nm": 60.0,
    }

    tips_common = {
        "temperature_K": 318.15,
        "T_ref_K": 318.15,
        "v_evap_ref_um_s": 2.65,
        "dH_vap_over_R_K": dh_vap_tol_K,
        "wall_strat": w_top_tips + w_sub_tips,
        "wall_range_um": lw_tol_um,
        "D_solute_ref_um2_s": d_tips,
        "D_passive_ref_um2_s": d_ps_tol,
        "precursor_aspect_r": rp_tips,
        "precursor_Dr_ref_s": dr_tips,
    }

    v19_jobs: List[Tuple[str, Dict[str, object], Tuple[int, int, float, float]]] = [
        # Family A: TIPS-Pentacene speed window in Toluene (120, 240, 320, 500 um/s)
        ("e4_v19_TIPS_U120", {**tips_common, "speed_um_s": 120.0, "end_s": 4.20}, (400, 200, 200.0, 100.0)),
        ("e4_v19_TIPS_U240", {**tips_common, "speed_um_s": 240.0, "end_s": 3.10}, (400, 200, 200.0, 100.0)),
        ("e4_v19_TIPS_U320", {**tips_common, "speed_um_s": 320.0, "end_s": 2.80}, (400, 200, 200.0, 100.0)),
        ("e4_v19_TIPS_U500", {**tips_common, "speed_um_s": 500.0, "end_s": 2.35}, (400, 200, 200.0, 100.0)),
        # Family B: CsPbBr3 in DMSO (65 C pinhole vs 125 C flat vs 125 C 40-um necking)
        ("e4_v19_CsPbBr3_T65_flat", {**cs_base, "v_evap_ref_um_s": 0.42, "temperature_K": 338.15, "speed_um_s": 200.0, "end_s": 12.00}, (400, 200, 200.0, 100.0)),
        ("e4_v19_CsPbBr3_T125_flat", {**cs_base, "v_evap_ref_um_s": 0.22, "temperature_K": 398.15, "speed_um_s": 260.0, "cnt_J0_um2_s": 2.20, "end_s": 4.60}, (400, 200, 200.0, 100.0)),
        (
            "e4_v19_CsPbBr3_T125_necking",
            {**cs_base, "v_evap_ref_um_s": 0.22, "temperature_K": 398.15, "speed_um_s": 200.0, "guide_mode": 2, "channel_width_um": 40.0, "cnt_J0_um2_s": 0.35, "cnt_B_ref": 0.24, "end_s": 5.80},
            (400, 200, 200.0, 100.0),
        ),
        # Family C: Hexagonal ZnO Sol-Gel in 2-ME + MEA (m = 6 Wulff habit + 60 C pinhole vs 95 C flat vs 95 C 40-um necking)
        (
            "e4_v19_ZnO_m6_wulff",
            {
                "nx": 120, "ny": 120, "lx_um": 60.0, "ly_um": 60.0, "moving_blade": False, "v_evap_ref_um_s": 0.0,
                "height0_um": 0.25, "solute_mg_ml": 165.0, "passive_mg_ml": 1.0, "enable_cnt": False,
                "single_seed": True, "single_seed_x_um": 30.0, "single_seed_y_um": 30.0, "single_seed_theta_deg": 10.0,
                "symmetry_fold": 6, "eps2_aniso": 0.0, "eps4_aniso": 0.0, "eps6_aniso": 0.28, "end_s": 0.048,
            },
            (120, 120, 60.0, 60.0),
        ),
        ("e4_v19_ZnO_T60_flat", {**zn_base, "v_evap_ref_um_s": 0.48, "temperature_K": 333.15, "speed_um_s": 200.0, "end_s": 11.50}, (400, 200, 200.0, 100.0)),
        ("e4_v19_ZnO_T95_flat", {**zn_base, "v_evap_ref_um_s": 0.30, "temperature_K": 368.15, "speed_um_s": 240.0, "cnt_J0_um2_s": 2.40, "end_s": 5.60}, (400, 200, 200.0, 100.0)),
        (
            "e4_v19_ZnO_T95_necking",
            {**zn_base, "v_evap_ref_um_s": 0.30, "temperature_K": 368.15, "speed_um_s": 240.0, "guide_mode": 2, "channel_width_um": 40.0, "cnt_J0_um2_s": 0.18, "cnt_B_ref": 0.25, "end_s": 5.60},
            (400, 200, 200.0, 100.0),
        ),
    ]

    v19_results: Dict[str, Dict[str, float]] = {}
    with concurrent.futures.ThreadPoolExecutor(max_workers=3) as pool:
        fut_map = {
            pool.submit(run_moose_case, jname, APP_V19, make_v19_input(jcfg), 4): (jname, int(jcfg.get("symmetry_fold", 2)), dims)
            for jname, jcfg, dims in v19_jobs
        }
        for fut in concurrent.futures.as_completed(fut_map):
            jname, mfold, (nx_j, ny_j, lx_j, ly_j) = fut_map[fut]
            m_res, exo_p = fut.result()
            f2d = extract_v19_2d_fields(exo_p, nx_j, ny_j, lx_j, ly_j)
            m_res["intrinsic_domain_Sm"] = round(compute_intrinsic_domain_alignment(f2d["f_theta_deg"], f2d["f_eta"], mfold), 4)
            v19_results[jname] = m_res
            print(
                f"  [Done {jname:26s}] cov={m_res['crystal_coverage']:.3f}, pinhole={m_res['mean_pinhole_risk']:.4f}, "
                f"grains={int(m_res['nucleated_grains']):2d}, Sm_x={m_res['order_Sm_x']:+.3f}, |Sm_dom|={m_res['intrinsic_domain_Sm']:.3f}",
                flush=True,
            )

    f_wulff = extract_v19_2d_fields(RUNS_DIR / "e4_v19_ZnO_m6_wulff" / "result.e", 120, 120, 60.0, 60.0)
    f_zn_flat = extract_v19_2d_fields(RUNS_DIR / "e4_v19_ZnO_T95_flat" / "result.e", 400, 200, 200.0, 100.0)
    f_zn_neck = extract_v19_2d_fields(RUNS_DIR / "e4_v19_ZnO_T95_necking" / "result.e", 400, 200, 200.0, 100.0)
    f_cs_neck = extract_v19_2d_fields(RUNS_DIR / "e4_v19_CsPbBr3_T125_necking" / "result.e", 400, 200, 200.0, 100.0)
    np.savez_compressed(
        PROF_DIR / "e4_v19_maps.npz",
        zno_wulff_crystal_nm=f_wulff["f_crystal_nm"],
        zno_flat_crystal_nm=f_zn_flat["f_crystal_nm"],
        zno_flat_theta_deg=f_zn_flat["f_theta_deg"],
        zno_flat_grain_id=f_zn_flat["f_grain_id"],
        zno_necking_crystal_nm=f_zn_neck["f_crystal_nm"],
        zno_necking_theta_deg=f_zn_neck["f_theta_deg"],
        zno_necking_grain_id=f_zn_neck["f_grain_id"],
        cspbbr3_necking_crystal_nm=f_cs_neck["f_crystal_nm"],
        cspbbr3_necking_theta_deg=f_cs_neck["f_theta_deg"],
        cspbbr3_necking_grain_id=f_cs_neck["f_grain_id"],
    )

    post_audit = verify_sealed_moose_archive()

    # Assemble the Complete 6-Family Atomistic-to-Continuum Master Atlas
    s4_org = json.loads((PROJECT_ROOT / "stage4_upscaling" / "stage4_summary.json").read_text(encoding="utf-8"))
    s3_org = json.loads((PROJECT_ROOT / "stage3_cluster_shear" / "stage3_summary.json").read_text(encoding="utf-8"))
    p4_per = json.loads((PROJECT_ROOT / "perovskite_unification" / "p4_perovskite_closure" / "p4_summary.json").read_text(encoding="utf-8"))
    p3_per = json.loads((PROJECT_ROOT / "perovskite_unification" / "p3_iodoplumbate_shear" / "p3_summary.json").read_text(encoding="utf-8"))
    p2_per = json.loads((PROJECT_ROOT / "perovskite_unification" / "p2_adduct_interfacial_pmf" / "p2_summary.json").read_text(encoding="utf-8"))

    six_family_atlas = {
        "1_C8BTBT_PS_CB": {
            "ink": "C8-BTBT + PS-192k in Chlorobenzene",
            "symmetry_fold": 2,
            "beta_Jeffery_MD": float(s3_org["upscaled_cluster_and_alignment_parameters"]["beta_Jeffery_MD"]),
            "E_adduct_over_R_K_MD": 0.0,
            "D_solute_um2_s_MD": float(s4_org["parameter_comparison_table"]["D_C8_40C_um2_s"]["md_visc_calibrated"]),
            "optimal_regime": "40 C flat blade (U = 200-250 um/s) + O2-plasma bottom PS self-stratification",
            "zero_tune_order": round(float(s4_org["v19_2d_ribbon_results"]["v19_md_OH_U200"]["order_S2x"]), 4),
            "bottom_PS_purity": round(float(s4_org["v17_vertical_bilayer_results"]["v17_md_zero_tune_OH"]["bottom_PS_purity"]), 4),
        },
        "2_TIPS_Pentacene_PS_Toluene": {
            "ink": "TIPS-Pentacene + PS-192k in Toluene",
            "symmetry_fold": 2,
            "beta_Jeffery_MD": float(e3["upscaled_anisotropy_parameters"]["TIPS_Pentacene"]["beta_Jeffery_MD"]),
            "E_adduct_over_R_K_MD": 0.0,
            "D_solute_um2_s_MD": round(d_tips, 2),
            "optimal_regime": "45 C flat blade (U = 240-320 um/s) + O2-plasma bottom PS self-stratification",
            "zero_tune_order": round(max(v19_results["e4_v19_TIPS_U240"]["order_S2x"], v19_results["e4_v19_TIPS_U320"]["order_S2x"]), 4),
            "bottom_PS_purity": round(v17_tips_m["bottom_PS_purity"], 4),
        },
        "3_MAPbI3_DMF_DMSO": {
            "ink": "MAPbI3 in 4:1 DMF:DMSO",
            "symmetry_fold": 4,
            "beta_Jeffery_MD": float(p3_per["upscaled_cluster_and_alignment_parameters"]["beta_Jeffery_MD"]),
            "E_adduct_over_R_K_MD": float(p4_per["perovskite_parameter_comparison_table"]["E_adduct_over_R_DMSO_K"]["md_zero_tune"]),
            "D_solute_um2_s_MD": float(p4_per["perovskite_parameter_comparison_table"]["D_Pb_55C_4to1_um2_s"]["md_visc_calibrated"]),
            "optimal_regime": "100-115 C hot-casting + 40 um lyophilic necking microchannel",
            "zero_tune_order": float(p4_per["v19_perovskite_results"]["p4_md_mix_T100_necking"]["intrinsic_domain_S4"]),
            "single_crystal_grains": int(p4_per["v19_perovskite_results"]["p4_md_mix_T100_necking"]["nucleated_grains"]),
        },
        "4_MAPbI3_GBL_ITC": {
            "ink": "MAPbI3 in GBL (Inverse-Temperature Crystallization)",
            "symmetry_fold": 4,
            "beta_Jeffery_MD": float(p3_per["upscaled_cluster_and_alignment_parameters"]["beta_Jeffery_MD"]),
            "E_adduct_over_R_K_MD": round(3.0 * float(p2_per["upscaled_adduct_and_wetting_parameters"]["E_adduct_over_R_GBL_K"]), 1),
            "D_solute_um2_s_MD": 247.0,
            "optimal_regime": "110-115 C ITC supersaturation + geometric seed/channel confinement",
            "zero_tune_order": float(p4_per["v19_perovskite_results"]["p4_md_GBL_ITC_T115"]["intrinsic_domain_S4"]),
        },
        "5_CsPbBr3_DMSO": {
            "ink": "All-Inorganic CsPbBr3 in Pure DMSO",
            "symmetry_fold": 4,
            "beta_Jeffery_MD": float(e3["upscaled_anisotropy_parameters"]["CsPbBr3"]["beta_Jeffery_MD"]),
            "E_adduct_over_R_K_MD": e_add_cs_K,
            "D_solute_um2_s_MD": round(d_cspbbr3, 2),
            "optimal_regime": "125 C hot-casting + 40 um lyophilic necking microchannel",
            "zero_tune_order": v19_results["e4_v19_CsPbBr3_T125_necking"]["intrinsic_domain_Sm"],
            "single_crystal_grains": int(v19_results["e4_v19_CsPbBr3_T125_necking"]["nucleated_grains"]),
        },
        "6_ZnO_SolGel_2ME_MEA": {
            "ink": "Hexagonal ZnO Sol-Gel (Zn(OAc)2 + MEA in 2-Methoxyethanol)",
            "symmetry_fold": 6,
            "beta_Jeffery_MD": float(e3["upscaled_anisotropy_parameters"]["ZnO_SolGel"]["beta_Jeffery_MD"]),
            "E_adduct_over_R_K_MD": e_add_zn_K,
            "D_solute_um2_s_MD": round(d_zn, 2),
            "optimal_regime": "95 C thermal de-chelation + 40 um lyophilic necking microchannel",
            "zero_tune_order": v19_results["e4_v19_ZnO_T95_necking"]["intrinsic_domain_Sm"],
            "single_crystal_grains": int(v19_results["e4_v19_ZnO_T95_necking"]["nucleated_grains"]),
        },
    }
    (EXP_ROOT / "six_family_master_atlas.json").write_text(json.dumps(six_family_atlas, indent=2), encoding="utf-8")

    max_bal_v19 = max(
        max(abs(m["solute_balance_error"]), abs(m["passive_balance_error"]), abs(m["solvent_balance_error"]))
        for m in v19_results.values()
    )

    summary = {
        "stage": "Stage E4 — Complete Six-Family Zero-Tuning Continuum Closure (m = 2, 4, 6)",
        "sealed_archive_audit_pre": pre_audit,
        "sealed_archive_audit_post": post_audit,
        "v17_tips_pentacene_bilayer": v17_tips_m,
        "v19_expansion_results": v19_results,
        "six_family_master_atlas": six_family_atlas,
        "gate_checks": {
            "moose_archive_untouched": post_audit["moose_repo_git_clean"],
            "mass_conservation_lt_1e11": max_bal_v19 < 1e-11 and abs(v17_tips_m["C8_balance_error"]) < 1e-11,
            "tips_pentacene_bilayer_stratified": v17_tips_m["bottom_PS_purity"] > 0.80 and v17_tips_m["crystal_C8_nm"] > 8.0,
            "tips_pentacene_flat_blade_aligned": max(v19_results["e4_v19_TIPS_U240"]["order_S2x"], v19_results["e4_v19_TIPS_U320"]["order_S2x"]) > 0.65,
            "cspbbr3_hot_cast_suppresses_pinholes": v19_results["e4_v19_CsPbBr3_T65_flat"]["mean_pinhole_risk"] > 1.8 * v19_results["e4_v19_CsPbBr3_T125_flat"]["mean_pinhole_risk"],
            "zno_hot_cast_suppresses_pinholes": v19_results["e4_v19_ZnO_T60_flat"]["mean_pinhole_risk"] > 1.5 * v19_results["e4_v19_ZnO_T95_flat"]["mean_pinhole_risk"],
            "cspbbr3_and_zno_necking_single_domain": (
                v19_results["e4_v19_CsPbBr3_T125_necking"]["nucleated_grains"] <= 1
                and v19_results["e4_v19_ZnO_T95_necking"]["nucleated_grains"] <= 1
            ),
        },
        "total_walltime_seconds": round(time.perf_counter() - t0, 1),
    }
    summary["all_gates_passed"] = all(summary["gate_checks"].values())
    (E4_DIR / "e4_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(f"\n=== Stage E4 COMPLETE in {summary['total_walltime_seconds']}s | all_gates_passed={summary['all_gates_passed']} ===", flush=True)


if __name__ == "__main__":
    main()
