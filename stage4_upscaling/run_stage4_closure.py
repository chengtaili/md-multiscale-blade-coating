#!/usr/bin/env python3
"""
Stage 4: Parameter-Free Atomistic-to-Continuum Multiscale Closure (`MD -> MOOSE v17 & v19`).

Reads `stage1_summary.json`, `stage2_summary.json`, and `stage3_summary.json` and executes
zero-tuning continuum validation runs strictly inside `stage4_upscaling/runs/` using the
immutable sealed MOOSE binaries (`v17` and `v19`) without modifying a single byte in
`/home/bm/opt/moose-coating`:
  1. Vertical 1D Cahn-Hilliard + crystallization (`v17`, 4 cases):
     - `v17_phenom_prior`
     - `v17_md_zero_tune_OH` (O2-plasma hydrophilic ≡Si-OH SiO2)
     - `v17_md_zero_tune_Me` (Hydrophobic methylated ≡Si-OCH3 control)
     - `v17_md_raw_uncalibrated` (Raw uncalibrated OpenFF viscosity diffusivities)
  2. Wide-domain 200 x 100 um 2D polycrystalline ribbon + POM (`v19`, 11 cases):
     - Zero-tuning MD speed sweep U in {100, 200, 250, 300, 500} um/s on hydrophilic ≡Si-OH
     - Phenomenological prior speed sweep U in {100, 200, 250, 300, 500} um/s
     - Zero-tuning MD hydrophobic ≡Si-OCH3 substrate ablation at U = 300 um/s
"""

from __future__ import annotations

import concurrent.futures
import csv
import hashlib
import json
import os
import subprocess
import time
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np
from scipy.io import netcdf_file


STAGE4_DIR = Path(__file__).resolve().parent
PROJECT_ROOT = STAGE4_DIR.parent
RUNS_DIR = STAGE4_DIR / "runs"
PROF_DIR = STAGE4_DIR / "profiles"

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
    git_out = subprocess.check_output(
        ["git", "-C", str(MOOSE_GITHUB_REPO), "status", "--porcelain"], text=True
    ).strip()
    if git_out:
        raise RuntimeError(f"Sealed MOOSE GitHub repo is dirty: {git_out}")
    git_head = subprocess.check_output(
        ["git", "-C", str(MOOSE_GITHUB_REPO), "rev-parse", "--short", "HEAD"], text=True
    ).strip()
    return {
        "v17_sha256": h17,
        "v19_sha256": h19,
        "moose_github_head": git_head,
        "moose_repo_git_clean": True,
    }


def make_v17_input(cfg: Dict[str, object]) -> str:
    nz = int(cfg.get("nz", 32))
    end_s = float(cfg.get("end_s", 4.0))
    outputs = int(cfg.get("outputs", 41))
    dt_out = end_s / (outputs - 1)

    fields = [
        "z_nm", "phi_C8", "phi_PS", "phi_CB",
        "C8_solids_frac", "mobility_factor", "wall_potential", "mu_C8_liq",
    ]
    metrics = [
        "total_height_nm", "liquid_L_nm", "crystal_C8_nm",
        "liquid_C8_nm", "total_C8_nm", "PS_nm", "CB_nm",
        "crystallized_C8_frac", "bottom_PS_purity", "PS_centroid_nm", "total_C8_centroid_nm",
        "sub_PS", "sub_C8", "top_liq_C8", "top_liq_PS",
        "evap_rate_um_s", "cryst_rate_um_s", "top_supersat_dmu",
        "free_energy", "max_rise_F_closed", "sat_onset_s", "cryst_onset_s",
        "C8_balance_error", "PS_balance_error", "CB_balance_error", "volume_balance_error",
        "steps", "rejects", "max_newton", "min_dt_s",
    ]
    aux_vars = "\n".join(f"  [f_{f}]\n    family = MONOMIAL\n    order = CONSTANT\n  []" for f in fields)
    aux_kerns = "\n".join(
        f"  [k_{f}]\n    type = StratifiedZAux\n    variable = f_{f}\n    model = column\n    quantity = {f}\n    execute_on = 'initial timestep_end'\n  []"
        for f in fields
    )
    posts = "\n".join(
        f"  [{m}]\n    type = StratifiedZMetric\n    model = column\n    quantity = {m}\n    execute_on = 'initial timestep_end'\n  []"
        for m in metrics
    )
    bstr = lambda v: "true" if v else "false"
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
    height0_um = {float(cfg.get("height0_um", 1.198683443934667)):.16g}
    c8_mg_ml = {float(cfg.get("c8_mg_ml", 10.0)):.16g}
    ps_mg_ml = {float(cfg.get("ps_mg_ml", 3.0)):.16g}
    initial_crystal_nm = 0.0
    initial_wave = 0.0
    temperature_K = 313.15
    v_evap_40C_um_s = 1.356
    ambient_activity = 0.002
    cap_perm_length_um = 0.020
    c8_sat_40C_mg_ml = 80.0
    dH_diss_over_R_K = 3200.0
    enable_crystallization = true
    k_cryst_40C_um_s = 18.0
    dmu_nuc = 0.0
    c_nuc_um = 5e-5
    c_ref_um = 5e-4
    wall_sub = {float(cfg["wall_sub"]):.16g}
    wall_top = {float(cfg["wall_top"]):.16g}
    wall_range_um = {float(cfg.get("wall_range_um", 0.0035)):.16g}
    gradient_length_um = 0.0020
    D_C8_40C_um2_s = {float(cfg["D_C8_40C_um2_s"]):.16g}
    D_PS_40C_um2_s = {float(cfg["D_PS_40C_um2_s"]):.16g}
    use_legacy_unscaled_mobility = {bstr(cfg.get("use_legacy_unscaled_mobility", False))}
    enable_vitrification = true
    dt_init_s = 1e-4
    dt_max_s = 0.005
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
        "fv_threads": 6,
        "lx_um": 200.0,
        "ly_um": 100.0,
        "height0_um": 1.1986834672302666,
        "solute_mg_ml": 10.0,
        "passive_mg_ml": 3.0,
        "rho_solute_mg_ml": 1133.615169652979,
        "rho_passive_mg_ml": 1050.0,
        "temperature_K": 313.15,
        "T_ref_K": 313.15,
        "speed_um_s": 300.0,
        "blade_x0_um": 0.0,
        "moving_blade": True,
        "use_antoine_cb": True,
        "v_evap_ref_um_s": 1.356,
        "dH_vap_over_R_K": 4950.0,
        "ambient_activity": 0.002,
        "cap_perm_length_um": 0.020,
        "wall_strat": 5.0,
        "wall_range_um": 0.0035,
        "c_sat_ref_mg_ml": 80.0,
        "dH_diss_over_R_K": 3200.0,
        "k_cryst_ref_um_s": 120.0,
        "adduct_init_frac": 0.0,
        "k_adduct_ref_s": 2.0,
        "E_adduct_over_R_K": 5500.0,
        "capillary_stick_slip": 0.0,
        "symmetry_fold": 2,
        "W_eta_um": 0.50,
        "M_eta_ref_s": 1350.0,
        "eps2_aniso": 0.42,
        "eps4_aniso": 0.06,
        "eps6_aniso": 0.0,
        "gb_penalty": 3.5,
        "enable_cnt": True,
        "cnt_J0_um2_s": 0.65,
        "cnt_B_ref": 0.28,
        "seed_radius_um": 1.40,
        "rng_seed": 20261127,
        "enable_shear_alignment": True,
        "precursor_aspect_r": 3.2,
        "precursor_Dr_ref_s": 35.0,
        "guide_mode": 0,
        "seed_bar_width_um": 8.0,
        "seed_bar_theta_deg": 0.0,
        "channel_width_um": 36.0,
        "pillar_pitch_um": 25.0,
        "pillar_shear_boost": 2.5,
        "single_seed": False,
        "single_seed_x_um": 25.0,
        "single_seed_y_um": 25.0,
        "single_seed_theta_deg": 18.0,
        "single_seed_cryst_frac": 0.35,
        "D_solute_ref_um2_s": 400.0,
        "D_passive_ref_um2_s": 25.0,
        "c_nom_pom_nm": 10.5,
        "dt_max_s": 1.2e-4,
        "end_s": 3.80,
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
    aux_kerns = "\n".join(
        f"  [k_{f}]\n    type = UniversalShearingAux\n    variable = f_{f}\n    model = uni\n    quantity = {f}\n    execute_on = 'final'\n  []"
        for f in fields
    )
    p_block = "\n".join(
        f"  [{m}]\n    type = UniversalShearingMetric\n    model = uni\n    quantity = {m}\n    execute_on = 'initial timestep_end'\n  []"
        for m in posts
    )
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


def run_moose_case(case_name: str, app_bin: Path, input_text: str, n_omp: int = 1) -> Tuple[Dict[str, float], Path]:
    cdir = RUNS_DIR / case_name
    cdir.mkdir(parents=True, exist_ok=True)
    csv_out = cdir / "result.csv"
    exo_out = cdir / "result.e"
    if not (csv_out.exists() and exo_out.exists()):
        inp_file = cdir / "input.i"
        inp_file.write_text(input_text, encoding="utf-8")
        env = dict(
            os.environ,
            OPENBLAS_NUM_THREADS="1",
            OMP_NUM_THREADS=str(n_omp),
            OMP_WAIT_POLICY="PASSIVE",
        )
        # Ensure MOOSE miniforge runtime libraries are on LD_LIBRARY_PATH if needed
        moose_lib = str(MOOSE_ARCHIVE_ROOT / "miniforge" / "envs" / "moose" / "lib")
        env["LD_LIBRARY_PATH"] = moose_lib + ":" + env.get("LD_LIBRARY_PATH", "")
        log_file = cdir / "moose.log"
        with open(log_file, "w", encoding="utf-8") as lf:
            subprocess.run([str(app_bin), "-i", "input.i"], cwd=cdir, env=env, stdout=lf, stderr=subprocess.STDOUT, check=True)

    with open(csv_out, "r", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh))
    last = {k: float(v) for k, v in rows[-1].items()}
    return last, exo_out


def extract_v17_z_profile(exo_path: Path) -> Dict[str, np.ndarray]:
    with netcdf_file(str(exo_path), "r", mmap=False) as f:
        con = f.variables["connect1"][:].copy() - 1
        x = f.variables["coordx"][:].copy()
        centers = x[con].mean(axis=1)
        order = np.argsort(centers)
        names = [bytes(q).decode("utf-8", errors="ignore").strip("\x00 ").strip() for q in f.variables["name_elem_var"][:].copy()]
        data = {name: f.variables[f"vals_elem_var{k+1}eb1"][:].copy()[-1, order] for k, name in enumerate(names)}
    return data


def extract_v19_2d_fields(exo_path: Path, nx: int = 400, ny: int = 200, lx: float = 200.0, ly: float = 100.0) -> Dict[str, np.ndarray]:
    dx, dy = lx / nx, ly / ny
    with netcdf_file(str(exo_path), "r", mmap=False) as f:
        con = f.variables["connect1"][:].copy() - 1
        cx = f.variables["coordx"][:].copy()[con].mean(axis=1)
        cy = f.variables["coordy"][:].copy()[con].mean(axis=1)
        ix = np.clip(np.floor(cx / dx).astype(int), 0, nx - 1)
        iy = np.clip(np.floor(cy / dy).astype(int), 0, ny - 1)
        inv_perm = np.argsort(iy * nx + ix)
        names = [bytes(q).decode("utf-8", errors="ignore").strip("\x00 ").strip() for q in f.variables["name_elem_var"][:].copy()]
        out = {}
        for k, nm in enumerate(names):
            arr = f.variables[f"vals_elem_var{k+1}eb1"][:].copy()[-1, inv_perm].reshape(ny, nx)
            out[nm] = arr
    return out


def main() -> None:
    t0 = time.perf_counter()
    RUNS_DIR.mkdir(parents=True, exist_ok=True)
    PROF_DIR.mkdir(parents=True, exist_ok=True)

    print("=== Stage 4: Parameter-Free Atomistic-to-Continuum Multiscale Closure ===", flush=True)
    pre_audit = verify_sealed_moose_archive()
    print("  Verified sealed MOOSE archive SHA-256 & git cleanliness before execution.", flush=True)

    s1 = json.loads((PROJECT_ROOT / "stage1_bulk_transport" / "stage1_summary.json").read_text(encoding="utf-8"))
    s2 = json.loads((PROJECT_ROOT / "stage2_interfacial_pmf" / "stage2_summary.json").read_text(encoding="utf-8"))
    s3 = json.loads((PROJECT_ROOT / "stage3_cluster_shear" / "stage3_summary.json").read_text(encoding="utf-8"))

    # Extract zero-tuning MD parameters
    dh_vap_over_R_md = (s1["pure_chlorobenzene"]["40C"]["dH_vap_kJ_mol"] * 1000.0) / 8.314462618
    d_c8_cal = s1["multiscale_upscaled_parameters_40C"]["D_C8_visc_calibrated_um2_s"]
    d_ps_cal = s1["multiscale_upscaled_parameters_40C"]["D_PS_192k_visc_calibrated_um2_s"]
    d_c8_raw = s1["multiscale_upscaled_parameters_40C"]["D_C8_MD_raw_um2_s"]
    d_ps_raw = s1["multiscale_upscaled_parameters_40C"]["D_PS_192k_MD_raw_um2_s"]

    w_top_md = max(0.05, float(s2["upscaled_continuum_wetting_parameters"]["w_top_MD_kT"]))
    w_sub_oh_md = float(s2["upscaled_continuum_wetting_parameters"]["w_sub_hydrophilic_OH_MD_kT"])
    w_sub_me_md = float(s2["upscaled_continuum_wetting_parameters"]["w_sub_hydrophobic_Me_MD_kT"])
    lw_meso_um = float(s2["upscaled_continuum_wetting_parameters"].get("mesoscopic_polymer_wall_range_nm", 3.50)) * 1.0e-3
    oli_wet = s2.get("dilute_oligomer_wetting_parameters_N5", {})
    w_top_oli = float(oli_wet.get("w_top_oligomer_MD_kT", 0.0))
    w_sub_oh_oli = float(oli_wet.get("w_sub_hydrophilic_OH_oligomer_MD_kT", -1.4))

    rp_md = max(1.05, float(s3["upscaled_cluster_and_alignment_parameters"]["rp_oligomer_MD_mean"]))
    dr_md = max(1.0, float(s3["upscaled_cluster_and_alignment_parameters"]["mesoscopic_platelet_R75nm_Dr_s_inv"]))

    # --- 1. Run 5 v17 Vertical Stratification & Crystallization Cases ---
    v17_specs = {
        "v17_phenom_prior": {
            "wall_sub": 2.50,
            "wall_top": 2.50,
            "wall_range_um": 0.0035,
            "D_C8_40C_um2_s": 400.0,
            "D_PS_40C_um2_s": 25.0,
        },
        "v17_md_zero_tune_OH": {
            "wall_sub": w_sub_oh_md,
            "wall_top": w_top_md,
            "wall_range_um": lw_meso_um,
            "D_C8_40C_um2_s": d_c8_cal,
            "D_PS_40C_um2_s": d_ps_cal,
        },
        "v17_md_zero_tune_Me": {
            "wall_sub": w_sub_me_md,
            "wall_top": w_top_md,
            "wall_range_um": lw_meso_um,
            "D_C8_40C_um2_s": d_c8_cal,
            "D_PS_40C_um2_s": d_ps_cal,
        },
        "v17_md_raw_uncalibrated": {
            "wall_sub": w_sub_oh_md,
            "wall_top": w_top_md,
            "wall_range_um": lw_meso_um,
            "D_C8_40C_um2_s": d_c8_raw,
            "D_PS_40C_um2_s": d_ps_raw,
        },
        "v17_md_oligomer_PS5_OH": {
            "wall_sub": w_sub_oh_oli,
            "wall_top": w_top_oli,
            "wall_range_um": 0.0010,
            "D_C8_40C_um2_s": d_c8_cal,
            "D_PS_40C_um2_s": float(s1["dilute_transport_40C"]["PS_5"]["D_inf_visc_calibrated_um2_s_mean"]),
        },
    }
    v17_results = {}
    v17_profiles_save = {}
    for cname, cfg in v17_specs.items():
        metrics, exo_p = run_moose_case(cname, APP_V17, make_v17_input(cfg), n_omp=1)
        v17_results[cname] = metrics
        zprof = extract_v17_z_profile(exo_p)
        for k_f, arr in zprof.items():
            v17_profiles_save[f"{cname}__{k_f}"] = arr
        print(
            f"  [Done {cname}] crystal_C8={metrics['crystal_C8_nm']:.2f} nm, PS={metrics['PS_nm']:.2f} nm, "
            f"bottom_PS_purity={metrics['bottom_PS_purity']:.3f}, sub_PS={metrics['sub_PS']:.3f}",
            flush=True,
        )
    np.savez_compressed(PROF_DIR / "stage4_v17_profiles.npz", **v17_profiles_save)

    # --- 2. Run 11 v19 Wide-Domain 2D Polycrystalline Ribbon + POM Cases in Parallel ---
    speeds = [100.0, 200.0, 250.0, 300.0, 500.0]
    # End times scaled inversely with blade speed so blade traverses the 200 um domain cleanly
    end_time_for_u = lambda u: round(max(2.60, min(9.50, 285.0 / u + 2.55)), 3)

    v19_jobs: List[Tuple[str, Dict[str, object]]] = []
    for u in speeds:
        v19_jobs.append(
            (
                f"v19_md_OH_U{int(u)}",
                {
                    "speed_um_s": u,
                    "end_s": end_time_for_u(u),
                    "dH_vap_over_R_K": dh_vap_over_R_md,
                    "wall_strat": max(0.0, w_top_md + w_sub_oh_md),
                    "wall_range_um": lw_meso_um,
                    "D_solute_ref_um2_s": d_c8_cal,
                    "D_passive_ref_um2_s": d_ps_cal,
                    "precursor_aspect_r": rp_md,
                    "precursor_Dr_ref_s": dr_md,
                },
            )
        )
        v19_jobs.append(
            (
                f"v19_prior_U{int(u)}",
                {
                    "speed_um_s": u,
                    "end_s": end_time_for_u(u),
                },
            )
        )
    # Add hydrophobic methylated SiO2 ablation at U = 300 um/s (reduced wall_strat + Young-Dupre S_spread < 0 stick-slip)
    s_spread_me = float(s2["upscaled_continuum_wetting_parameters"].get("spreading_coeff_Me_mN_m", -9.0))
    stick_slip_me = round(min(0.60, max(0.0, -s_spread_me / 29.53)), 3)
    v19_jobs.append(
        (
            "v19_md_Me_U300",
            {
                "speed_um_s": 300.0,
                "end_s": end_time_for_u(300.0),
                "dH_vap_over_R_K": dh_vap_over_R_md,
                "wall_strat": max(0.0, w_top_md + w_sub_me_md),
                "wall_range_um": lw_meso_um,
                "capillary_stick_slip": stick_slip_me,
                "D_solute_ref_um2_s": d_c8_cal,
                "D_passive_ref_um2_s": d_ps_cal,
                "precursor_aspect_r": rp_md,
                "precursor_Dr_ref_s": dr_md,
            },
        )
    )

    v19_results: Dict[str, Dict[str, float]] = {}
    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
        fut_map = {
            pool.submit(run_moose_case, jname, APP_V19, make_v19_input(jcfg), 6): jname
            for jname, jcfg in v19_jobs
        }
        for fut in concurrent.futures.as_completed(fut_map):
            jname = fut_map[fut]
            m_res, exo_p = fut.result()
            v19_results[jname] = m_res
            print(
                f"  [Done {jname}] S2x={m_res['order_S2x']:+.3f}, cov={m_res['crystal_coverage']:.3f}, "
                f"cryst_nm={m_res['mean_crystal_nm']:.2f}, pinhole={m_res['mean_pinhole_risk']:.3f}",
                flush=True,
            )

    # Save 2D POM & orientation maps for U = 300 um/s MD zero-tune OH vs Me!
    f_oh_300 = extract_v19_2d_fields(RUNS_DIR / "v19_md_OH_U300" / "result.e")
    f_prior_300 = extract_v19_2d_fields(RUNS_DIR / "v19_prior_U300" / "result.e")
    np.savez_compressed(
        PROF_DIR / "stage4_v19_maps_U300.npz",
        md_oh_pom_diag=f_oh_300["f_pom_diag"],
        md_oh_theta_deg=f_oh_300["f_theta_deg"],
        md_oh_crystal_nm=f_oh_300["f_crystal_nm"],
        prior_pom_diag=f_prior_300["f_pom_diag"],
        prior_crystal_nm=f_prior_300["f_crystal_nm"],
    )

    post_audit = verify_sealed_moose_archive()

    max_bal_err = max(
        max(
            abs(m["C8_balance_error"]),
            abs(m["PS_balance_error"]),
            abs(m["CB_balance_error"]),
        )
        for m in v17_results.values()
    )
    max_bal_v19 = max(
        max(
            abs(m["solute_balance_error"]),
            abs(m["passive_balance_error"]),
            abs(m["solvent_balance_error"]),
        )
        for m in v19_results.values()
    )

    summary = {
        "stage": "Stage 4 — Parameter-Free Atomistic-to-Continuum Closure (MD -> MOOSE v17 & v19)",
        "sealed_archive_audit_pre": pre_audit,
        "sealed_archive_audit_post": post_audit,
        "parameter_comparison_table": {
            "dH_vap_over_R_K": {"prior": 4950.0, "md_zero_tune": round(dh_vap_over_R_md, 2)},
            "D_C8_40C_um2_s": {"prior": 400.0, "md_visc_calibrated": round(d_c8_cal, 2), "md_raw": round(d_c8_raw, 2)},
            "D_PS_192k_40C_um2_s": {"prior": 25.0, "md_visc_calibrated": round(d_ps_cal, 2), "md_raw": round(d_ps_raw, 2)},
            "w_top_kT": {"prior": 2.50, "md_zero_tune": round(w_top_md, 3)},
            "w_sub_OH_kT": {"prior": 2.50, "md_zero_tune": round(w_sub_oh_md, 3)},
            "w_sub_Me_kT": {"prior": None, "md_zero_tune": round(w_sub_me_md, 3)},
            "precursor_aspect_r": {"prior": 3.20, "md_zero_tune": round(rp_md, 3)},
            "precursor_Dr_s_inv": {"prior": 35.0, "md_zero_tune": round(dr_md, 2)},
        },
        "v17_vertical_bilayer_results": v17_results,
        "v19_2d_ribbon_results": v19_results,
        "experimental_benchmarks": {
            "c8_crystal_thickness_nm": 10.0,
            "ps_dielectric_thickness_nm": 4.0,
            "optimal_speed_window_um_s": [200.0, 300.0],
        },
        "gate_checks": {
            "moose_archive_untouched": post_audit["moose_repo_git_clean"],
            "v17_mass_conservation_lt_1e11": max_bal_err < 1e-11,
            "v19_mass_conservation_lt_1e11": max_bal_v19 < 1e-11,
            "md_zero_tune_OH_bilayer_formed": (
                v17_results["v17_md_zero_tune_OH"]["crystal_C8_nm"] > 8.5
                and v17_results["v17_md_zero_tune_OH"]["bottom_PS_purity"] > 0.70
            ),
            "md_OH_beats_Me_substrate_selectivity": (
                v17_results["v17_md_zero_tune_OH"]["bottom_PS_purity"]
                > v17_results["v17_md_zero_tune_Me"]["bottom_PS_purity"]
            ),
        },
        "total_walltime_seconds": round(time.perf_counter() - t0, 1),
    }
    summary["all_gates_passed"] = all(summary["gate_checks"].values())
    (STAGE4_DIR / "stage4_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(
        f"\n=== Stage 4 COMPLETE in {summary['total_walltime_seconds']}s | all_gates_passed={summary['all_gates_passed']} ===",
        flush=True,
    )


if __name__ == "__main__":
    main()
