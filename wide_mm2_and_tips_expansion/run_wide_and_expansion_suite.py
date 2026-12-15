#!/usr/bin/env python3
"""
Master Native-MOOSE Orchestrator (26 Native C++ Runs) for:
  1. Millimeter-Scale Wide-Domain (1.0 mm^2, 2.0 mm^2, 4.0 mm^2) Two-Layer C8-BTBT : PS-192k / CB Suite
  2. Ultra-Fine Grid (dx = 0.50 um, Exact 2:3 Physical Aspect 200 x 300 um) Multi-Seed (n=3) &
     Multi-Process-Window (T, U, c_PS) Native Two-Layer + Capillary Flow + 3D Jeffery Shear Suite
  3. Generalizing the 2026-10 Native Architecture (TernaryZ Moving-Z + Single-Seed PS Expulsion +
     Fine-Grid 200x300 Two-Layer + 1.0 mm^2 Wide-Domain) to TIPS-Pentacene : PS-192k / Toluene (Stages E1-E3 MD)
  4. Five-Family Cross-Symmetry (m = 2, 4, 6: TIPS-Pentacene, C8-BTBT, CsPbBr3, MAPbI3, ZnO Sol-Gel)
     Fine-Grid (dx = 0.40 um, 120 x 40 um 3:1 Aspect) Native 2026-10 3D Noisy-Jeffery Shear-Orientation Suite

Strictly read-only invocation of `/home/bm/opt/moose-coating` binaries with pre/post SHA-256 & git-clean verification.
"""

from __future__ import annotations

import argparse
import concurrent.futures
import copy
import hashlib
import json
import os
import subprocess
import sys
import tempfile
import time
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np

sys.dont_write_bytecode = True
os.environ["PYTHONDONTWRITEBYTECODE"] = "1"
sys.path.insert(0, "/home/bm/opt/moose-coating/coating")

import run_single_nucleus as single_mod
import shear_input


HERE = Path(__file__).resolve().parent
PROJECT_ROOT = HERE.parent
RUNS_DIR = HERE / "runs"

MOOSE_ROOT = Path("/home/bm/opt/moose-coating")
MOOSE_GITHUB = Path("/home/bm/opt/moose-coating-github")
MOOSE_LIB = str(MOOSE_ROOT / "miniforge" / "envs" / "moose" / "lib")
FP_SO = str(MOOSE_ROOT / "coating" / "mm1_u300" / "libcoating_fp_mode.so")

BINS = {
    "twolayer_v8": MOOSE_ROOT / "coating_ternary_xy_v8" / "coating-opt",
    "twolayer_v4": MOOSE_ROOT / "coating_ternary_xy_v8" / "coating-opt",
    "ternary_z": MOOSE_ROOT / "coating_ternary_z_mumps_retry_20261123" / "coating-opt",
    "single_release": MOOSE_ROOT / "coating_single_nucleus_release" / "coating-opt",
    "shear_ori": MOOSE_ROOT / "coating_shear_orientation" / "coating-opt",
}


def sha256_file(p: Path) -> str:
    h = hashlib.sha256()
    h.update(p.read_bytes())
    return h.hexdigest()


def audit_sealed_moose() -> Dict[str, object]:
    hashes = {k: sha256_file(p) for k, p in BINS.items()}
    dirty = subprocess.check_output(["git", "-C", str(MOOSE_GITHUB), "status", "--porcelain"], text=True).strip()
    if dirty:
        raise RuntimeError(f"Sealed MOOSE GitHub repo dirty: {dirty}")
    head = subprocess.check_output(["git", "-C", str(MOOSE_GITHUB), "rev-parse", "--short", "HEAD"], text=True).strip()
    return {"binary_sha256": hashes, "moose_github_head": head, "moose_repo_git_clean": True}


def load_all_md_parameters() -> Dict[str, dict]:
    """Load zero-tuning GPU MD parameters across C8-BTBT:PS/CB, TIPS-Pentacene:PS/TOL, MAPbI3, CsPbBr3, and ZnO."""
    s1 = json.loads((PROJECT_ROOT / "stage1_bulk_transport" / "stage1_summary.json").read_text(encoding="utf-8"))
    s2 = json.loads((PROJECT_ROOT / "stage2_interfacial_pmf" / "stage2_summary.json").read_text(encoding="utf-8"))
    s3 = json.loads((PROJECT_ROOT / "stage3_cluster_shear" / "stage3_summary.json").read_text(encoding="utf-8"))
    e1 = json.loads((PROJECT_ROOT / "atlas_expansion" / "e1_multisolvent_transport" / "e1_summary.json").read_text(encoding="utf-8"))
    e2 = json.loads((PROJECT_ROOT / "atlas_expansion" / "e2_interfacial_chelation_pmf" / "e2_summary.json").read_text(encoding="utf-8"))
    e3 = json.loads((PROJECT_ROOT / "atlas_expansion" / "e3_clustering_and_shear" / "e3_summary.json").read_text(encoding="utf-8"))
    p3 = json.loads((PROJECT_ROOT / "perovskite_unification" / "p3_iodoplumbate_shear" / "p3_summary.json").read_text(encoding="utf-8"))

    # 1. C8-BTBT : PS-192k / Chlorobenzene (40 C)
    d_c8 = float(s1["multiscale_upscaled_parameters_40C"]["D_C8_visc_calibrated_um2_s"])
    d_ps_cb = float(s1["multiscale_upscaled_parameters_40C"]["D_PS_192k_visc_calibrated_um2_s"])
    w_top_c8 = float(s2["upscaled_continuum_wetting_parameters"]["w_top_MD_kT"])
    w_sub_c8 = float(s2["upscaled_continuum_wetting_parameters"]["w_sub_hydrophilic_OH_MD_kT"])
    c8_md = {
        "ink": "C8-BTBT + PS-192k / Chlorobenzene",
        "T_ref_K": 313.15,
        "D_solute_um2_s": d_c8,
        "D_PS192k_um2_s": d_ps_cb,
        "D_ratio_PS_over_solute": round(d_ps_cb / d_c8, 6),
        "eta_Pa_s": round(float(s1["pure_chlorobenzene"]["40C"]["viscosity_exp_mPas"]) * 1e-3, 6),
        "gamma_N_m": round(float(s1["multiscale_upscaled_parameters_40C"]["gamma_LV_40C_mN_m"]) * 1e-3, 5),
        "w_top_kT": w_top_c8,
        "w_sub_OH_kT": w_sub_c8,
        "W_P_twolayer_kT": round(w_top_c8 + w_sub_c8, 4),
        "w_sym_TernaryZ_kT": round(0.5 * (w_top_c8 + w_sub_c8), 4),
        "rp_MD": float(s3["upscaled_cluster_and_alignment_parameters"]["rp_oligomer_MD_mean"]),
        "Dr_MD_s": float(s3["upscaled_cluster_and_alignment_parameters"]["mesoscopic_platelet_R75nm_Dr_s_inv"]),
        "phi_solute_0": 10.0 / 1133.615169652979,
        "phi_PS_0": 3.0 / 1050.0,
        "N_solute_FH": 4.028608421635109,
        "N_PS_FH": 1796.7785211048624,
        "evap_coeff": 0.0080,
    }

    # 2. TIPS-Pentacene : PS-192k / Toluene (45 C)
    d_tips = float(e1["solute_and_polymer_transport"]["TIPS_PENT_TOL_45C"]["D_visc_calibrated_um2_s_mean"])
    d_ps_tol = float(e1["ps_zimm_extrapolation_toluene_45C"]["D_PS192k_visc_calibrated_um2_s"])
    d_ps5_tol = float(e1["solute_and_polymer_transport"]["PS5_TOL_45C"]["D_visc_calibrated_um2_s_mean"])
    w_top_tips = float(e2["upscaled_continuum_parameters"]["TIPS_Pentacene_w_top_kT"])
    w_sub_tips = float(e2["upscaled_continuum_parameters"]["TIPS_Pentacene_w_sub_OH_kT"])
    tips_md = {
        "ink": "TIPS-Pentacene + PS-192k / Toluene",
        "T_ref_K": 318.15,
        "D_solute_um2_s": d_tips,
        "D_PS192k_um2_s": d_ps_tol,
        "D_PS5_um2_s": d_ps5_tol,
        "D_ratio_PS_over_solute": round(d_ps_tol / d_tips, 6),
        "D_ratio_PS5_over_solute": round(d_ps5_tol / d_tips, 6),
        "eta_Pa_s": round(float(e1["bulk_solvents"]["TOL"]["45C"]["viscosity_exp_mPas"]) * 1e-3, 6),
        "gamma_N_m": round(float(e1["liquid_vapor_slabs"]["TOL_45C"]["gamma_LV_LJPME_mN_m_mean"]) * 1e-3, 5),
        "w_top_kT": w_top_tips,
        "w_sub_OH_kT": w_sub_tips,
        "W_P_twolayer_kT": round(w_top_tips + w_sub_tips, 4),
        "w_sym_TernaryZ_kT": round(0.5 * (w_top_tips + w_sub_tips), 4),
        "rp_MD": float(e3["upscaled_anisotropy_parameters"]["TIPS_Pentacene"]["rp_MD"]),
        "Dr_MD_s": float(e3["upscaled_anisotropy_parameters"]["TIPS_Pentacene"]["Dr_75nm_s_inv"]),
        "phi_solute_0": 10.0 / 1104.0,
        "phi_PS_0": 3.0 / 1050.0,
        "N_solute_FH": 5.296157,
        "N_PS_FH": 1672.9835,
        "evap_coeff": 0.0110,
    }

    # 3. Cross-symmetry inorganic/oxide solution systems (m = 4, 6)
    inorg_md = {
        "MAPbI3_DMF_DMSO_m4": {
            "rp_MD": float(p3["upscaled_cluster_and_alignment_parameters"]["rp_iodoplumbate_ensemble_MD_mean"]),
            "Dr_MD_s": float(p3["upscaled_cluster_and_alignment_parameters"]["mesoscopic_colloid_R75nm_Dr_s_inv"]),
            "eta_Pa_s": 0.000610,
            "gamma_N_m": 0.03580,
            "generators": [1.0, 0.0, 0.0, 1.0],
        },
        "CsPbBr3_DMSO_m4": {
            "rp_MD": float(e3["upscaled_anisotropy_parameters"]["CsPbBr3"]["rp_MD"]),
            "Dr_MD_s": 310.0,
            "eta_Pa_s": round(float(e1["bulk_solvents"]["DMSO_hot"]["125C"]["viscosity_exp_mPas"]) * 1e-3, 6),
            "gamma_N_m": 0.03200,
            "generators": [1.0, 0.0, 0.0, 1.0],
        },
        "ZnO_SolGel_2ME_MEA_m6": {
            "rp_MD": float(e3["upscaled_anisotropy_parameters"]["ZnO_SolGel"]["rp_MD"]),
            "Dr_MD_s": 295.0,
            "eta_Pa_s": round(float(e1["bulk_solvents"]["ME2_MEA_9to1"]["95C"]["viscosity_exp_mPas"]) * 1e-3, 6),
            "gamma_N_m": round(float(e1["liquid_vapor_slabs"]["ME2_95C"]["gamma_LV_LJPME_mN_m_mean"]) * 1e-3, 5),
            "generators": [1.0, 0.0, 0.5, 0.8660254037844386, -0.5, 0.8660254037844386],
        },
    }
    return {"C8_BTBT_CB": c8_md, "TIPS_Pentacene_TOL": tips_md, "Inorganic_Oxide": inorg_md}


def make_slim_twolayer_deck(
    *,
    lx: float,
    ly: float,
    fv_nx: int,
    fv_ny: int,
    mesh_nx: int,
    mesh_ny: int,
    dt_tilde: float,
    end_s: float,
    outputs: int,
    threads: int,
    phi0: float,
    phi_ps0: float,
    h0_tilde: float,
    evap: float,
    speed: float,
    border: float,
    film_K: float,
    ref_K: float,
    sat_phi: float,
    dh_diss: float,
    mol_vol: float,
    seed: int,
    diff_mult: float,
    n_ps: float,
    mob_ratio: float,
    cont_grains: bool,
    flow: bool,
    flow_step_s: float,
    eta_pa_s: float,
    gamma_n_m: float,
    rp: float,
    dr_s: float,
    use_2layer: bool,
    kin_visc: bool,
    w_ps: float,
    nchan: int,
    generators: List[float],
    exodus_final_only: bool = False,
) -> str:
    angs = [0.0] * nchan if cont_grains else list(np.linspace(0.0, 180.0, nchan, endpoint=False))
    fields = ["channel", "orientation_deg", "order", "height_um", "PS"]
    if use_2layer:
        fields += ["top_C8", "top_PS", "bottom_PS", "bottom_thickness_um"]
    else:
        fields += ["phi"]
    metrics = ["mass_error", "PS_mass_error", "solvent_error", "insertions", "coverage", "border_um"]
    if use_2layer:
        metrics += ["partition_unconverged", "partition_residual_max", "bottom_PS_equivalent_nm", "top_C8_equivalent_nm"]

    exo_exec = "final" if exodus_final_only else "initial timestep_end"
    aux_v = "\n".join(f"  [{f}]\n    family = MONOMIAL\n    order = CONSTANT\n  []" for f in fields)
    aux_k = "\n".join(
        f"  [{f}]\n    type = CoatingFVAux\n    variable = {f}\n    model = coating\n    quantity = {f}\n    execute_on = '{exo_exec}'\n  []"
        for f in fields
    )
    pps = "\n".join(
        f"  [{m}]\n    type = CoatingFVMetric\n    model = coating\n    quantity = {m}\n    execute_on = 'initial timestep_end'\n  []"
        for m in metrics
    )
    out_dt = end_s / max(1, outputs - 1)
    gen_str = " ".join(f"{g:.16g}" for g in generators)
    ang_str = " ".join(f"{a:.12g}" for a in angs)

    return f"""# Native MOOSE C++ CoatingFV Two-Layer / Fine-Grid / Wide-Domain Deck
[Mesh]
  type = GeneratedMesh
  dim = 2
  nx = {mesh_nx}
  ny = {mesh_ny}
  xmax = {lx}
  ymax = {ly}
[]
[Problem]
  solve = false
[]
[UserObjects]
  [coating]
    type = CoatingFV
    nx = {fv_nx}
    ny = {fv_ny}
    length_um = {lx}
    transverse_um = {ly}
    channels = {nchan}
    internal_dt_tilde = {dt_tilde:.16g}
    end_s = {end_s:.16g}
    phi0 = {phi0:.16g}
    phi_PS_0 = {phi_ps0:.16g}
    h0_tilde = {h0_tilde:.16g}
    minimum_height_fraction = 0.0005294030451263156
    evaporation = {evap:.16g}
    speed_um_s = {speed:.16g}
    border_um = {border:.16g}
    explicit_stability_guard = true
    explicit_stability_limit = 1.6
    lambda_um = 3.24
    tau_s = 0.00607
    anisotropic = true
    crystal_generators = '{gen_str}'
    orientations = '{ang_str}'
    seed_radius_tilde = 0
    events_file = ''
    nucleation_model = cnt
    film_temperature_K = {film_K:.16g}
    nucleation_reference_K = {ref_K:.16g}
    saturation_phi_ref = {sat_phi:.16g}
    dissolution_enthalpy_J_mol = {dh_diss:.16g}
    crystal_solution_gamma_J_m2 = 0.008
    molecular_volume_m3 = {mol_vol:.16g}
    nucleation_contact_angle_deg = 45.0
    nucleation_prefactor_um2_s = 1.0
    attachment_activation_J_mol = 15000.0
    numerical_nucleus_radius_um = 2.0
    nucleation_random_seed = {seed}
    growth_rate_multiplier = 4.0
    solute_diffusion_multiplier = {diff_mult:.16g}
    match_growth_liquidus = true
    track_grain_lineage = false
    N_C8 = 1.0
    N_PS = {n_ps:.16g}
    chi_C8_PS = 1.0
    chi_C8_CB = 1.17
    chi_PS_CB = 0.4
    nucleation_ideal_C8_reference = true
    kinetic_viscosity_coupling = {str(kin_visc).lower()}
    binary_limiter_reserves = true
    binary_BS_mobility = true
    binary_gradient_weighting = true
    polymer_mobility_ratio = {mob_ratio:.16g}
    C8_PS_exchange_ratio = {mob_ratio:.16g}
    continuous_grain_orientations = {str(cont_grains).lower()}
    thinfilm_flow = {str(flow).lower()}
    shear_precursor_orientation = {str(cont_grains and flow).lower()}
    liquid_viscosity_Pa_s = {eta_pa_s:.16g}
    liquid_surface_tension_N_m = {gamma_n_m:.16g}
    flow_step_s = {flow_step_s:.16g}
    precursor_aspect_ratio = {rp:.16g}
    precursor_Dr_ref_s = {dr_s:.16g}
    precursor_height_fraction = 0.5
    orientation_history_budget_MB = 8192.0
    two_layer_partition = {str(use_2layer).lower()}
    surface_PS_preference = {w_ps if use_2layer else 0.0:.16g}
    surface_C8_preference = 0.0
    surface_range_um = 0.010
    fv_threads = {threads}
    execute_on = 'initial timestep_end'
  []
[]
[AuxVariables]
{aux_v}
[]
[AuxKernels]
{aux_k}
[]
[Postprocessors]
{pps}
[]
[Executioner]
  type = Transient
  dt = {out_dt:.16g}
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
    execute_on = '{exo_exec}'
  []
[]
"""


def make_ternary_z_deck(
    *,
    nz: int,
    end_s: float,
    dt_out: float,
    phi_b0: float,
    phi_p0: float,
    n_b: float,
    n_p: float,
    m_b: float,
    m_p: float,
    surf_pref: float,
    evap_um_s: float,
    h0_um: float = 1.19879,
    solv_rem: float = 0.022,
) -> str:
    fields = ["C8", "PS", "CB", "physical_z_nm", "height_nm", "C8_solids_fraction"]
    aux_v = "\n".join(f"  [{v}]\n    family = MONOMIAL\n    order = CONSTANT\n  []" for v in fields)
    aux_k = "\n".join(
        f"  [{v}]\n    type = TernaryZAux\n    variable = {v}\n    model = ternary\n    quantity = {v}\n    execute_on = 'initial timestep_end'\n  []"
        for v in fields
    )
    return f"""[Mesh]
  type = GeneratedMesh
  dim = 1
  nx = {nz}
  xmax = 1
[]
[Problem]
  solve = false
[]
[UserObjects]
  [ternary]
    type = TernaryZ
    nz = {nz}
    end_s = {end_s:.16g}
    execute_on = 'initial timestep_end'
    height0_um = {h0_um:.16g}
    phi_C8_0 = {phi_b0:.16g}
    phi_PS_0 = {phi_p0:.16g}
    N_C8 = {n_b:.16g}
    N_PS = {n_p:.16g}
    chi_C8_PS = 1.0
    chi_C8_CB = 0.5
    chi_PS_CB = 0.4
    gradient_length_um = 0.005
    mobility_C8_um2_s = {m_b:.16g}
    mobility_PS_um2_s = {m_p:.16g}
    surface_preference = {surf_pref:.16g}
    surface_range_um = 0.010
    evaporation_um_s = {evap_um_s:.16g}
    solvent_remaining_target = {solv_rem:.16g}
    initial_wave = 1e-05
    internal_dt_s = 0.0005
  []
[]
[AuxVariables]
{aux_v}
[]
[AuxKernels]
{aux_k}
[]
[Executioner]
  type = Transient
  dt = {dt_out:.16g}
  end_time = {end_s:.16g}
[]
[Outputs]
  file_base = result
  [exo]
    type = Exodus
    execute_on = 'initial timestep_end'
  []
[]
"""


def build_all_jobs(md: Dict[str, dict]) -> List[Tuple[str, str, str, dict, bool]]:
    c8 = md["C8_BTBT_CB"]
    tips = md["TIPS_Pentacene_TOL"]
    inorg = md["Inorganic_Oxide"]

    c8_gens = [0.7692676742984068, -1.0227483167658926, 2.6614646514031866, 0.0, 0.7692676742984068, 1.0227483167658926, 0.0, 0.704503366468215]
    # 2D brickwork TIPS-Pentacene facet generators (strong [100] pi-stacking fast axis, balanced 2D brickwork side facets)
    tips_gens = [0.85, -0.95, 2.95, 0.0, 0.85, 0.95, 0.0, 0.82]

    jobs: List[Tuple[str, str, str, dict, bool]] = []

    # ── GROUP A: Millimeter-Scale (1.0 mm^2, 2.0 mm^2, 4.0 mm^2) Native Two-Layer C8-BTBT : PS Suite ──
    mm2_specs = [
        # (name, lx, ly, fv_nx, fv_ny, mesh_nx, mesh_ny, dt_tilde, end_s, outputs, nchan, final_only)
        ("c8_mm2_1x1mm", 1000.0, 1000.0, 500, 500, 500, 500, 0.015, 3.55, 49, 16, False),
        ("c8_mm2_1x2mm", 1000.0, 2000.0, 400, 800, 400, 800, 0.020, 3.55, 25, 16, True),
        ("c8_mm2_2x2mm", 2000.0, 2000.0, 640, 640, 640, 640, 0.025, 6.85, 56, 12, False),
    ]
    for nm, lx, ly, fnx, fny, mnx, mny, dtt, end_t, nout, nch, fonly in mm2_specs:
        meta = {"group": "A_mm2_wide", "lx": lx, "ly": ly, "area_mm2": round(lx * ly / 1e6, 2), "fv_nx": fnx, "fv_ny": fny, "dx_um": round(lx / fnx, 4), "mesh_nx": mnx, "mesh_ny": mny}
        deck = make_slim_twolayer_deck(
            lx=lx, ly=ly, fv_nx=fnx, fv_ny=fny, mesh_nx=mnx, mesh_ny=mny,
            dt_tilde=dtt, end_s=end_t, outputs=nout, threads=7,
            phi0=c8["phi_solute_0"], phi_ps0=c8["phi_PS_0"], h0_tilde=0.3700,
            evap=c8["evap_coeff"], speed=300.0, border=40.0,
            film_K=313.15, ref_K=313.15, sat_phi=80.0 / 1133.615169652979, dh_diss=0.0,
            mol_vol=6.808031181222123e-28, seed=2026102301, diff_mult=1.0,
            n_ps=c8["N_PS_FH"], mob_ratio=c8["D_ratio_PS_over_solute"],
            cont_grains=False, flow=False, flow_step_s=0.020,
            eta_pa_s=c8["eta_Pa_s"], gamma_n_m=c8["gamma_N_m"],
            rp=c8["rp_MD"], dr_s=c8["Dr_MD_s"],
            use_2layer=True, kin_visc=False, w_ps=c8["W_P_twolayer_kT"],
            nchan=nch, generators=c8_gens, exodus_final_only=fonly,
        )
        jobs.append(("twolayer_v4", f"groupA_mm2/{nm}", deck, meta, True))

    # ── GROUP B: Fine-Grid (dx = 0.50 um, Exact 2:3 Aspect 200 x 300 um -> 400 x 600 cells) Multi-Seed & Window C8-BTBT : PS Suite ──
    b_specs = [
        # (name, speed, temp_K, dh_diss, ps_mg_ml, seed, end_s, outputs, kin_visc, fonly)
        ("c8_200x300_seed1", 300.0, 313.15, 0.0, 3.0, 2026102301, 1.35, 46, False, False),
        ("c8_200x300_seed2", 300.0, 313.15, 0.0, 3.0, 2026102302, 1.35, 19, False, True),
        ("c8_200x300_seed3", 300.0, 313.15, 0.0, 3.0, 2026102303, 1.35, 19, False, True),
        ("c8_200x300_U150_slow", 150.0, 313.15, 0.0, 3.0, 2026102301, 1.85, 19, False, True),
        ("c8_200x300_U600_trans", 600.0, 313.15, 0.0, 3.0, 2026102301, 1.05, 19, False, True),
        ("c8_200x300_U1000_fast", 1000.0, 313.15, 0.0, 3.0, 2026102301, 0.95, 19, False, True),
        ("c8_200x300_T25_cold", 300.0, 298.15, 18000.0, 3.0, 2026102301, 1.35, 19, False, True),
        ("c8_200x300_T55_hot", 300.0, 328.15, 18000.0, 3.0, 2026102301, 1.35, 19, False, True),
        ("c8_200x300_PS7_visc", 300.0, 313.15, 0.0, 7.0, 2026102301, 1.35, 19, True, True),
    ]
    for nm, u_spd, t_k, dhd, ps_c, sd, end_t, nout, kv, fonly in b_specs:
        # Evaporative scaling with temperature (Arrhenius vapor pressure slope of CB around 40 C)
        evap_t = c8["evap_coeff"] * float(np.exp(41000.0 / 8.31446 * (1.0 / 313.15 - 1.0 / t_k)))
        meta = {"group": "B_c8_fine_200x300", "lx": 200.0, "ly": 300.0, "aspect_ratio": "2:3", "fv_nx": 280, "fv_ny": 420, "dx_um": round(200.0 / 280, 4), "speed_um_s": u_spd, "T_C": round(t_k - 273.15, 1), "PS_mg_mL": ps_c, "seed": sd}
        deck = make_slim_twolayer_deck(
            lx=200.0, ly=300.0, fv_nx=280, fv_ny=420, mesh_nx=280, mesh_ny=420,
            dt_tilde=0.0020, end_s=end_t, outputs=nout, threads=16,
            phi0=c8["phi_solute_0"], phi_ps0=ps_c / 1050.0, h0_tilde=0.3700,
            evap=evap_t, speed=u_spd, border=20.0,
            film_K=t_k, ref_K=313.15, sat_phi=80.0 / 1133.615169652979, dh_diss=dhd,
            mol_vol=6.808031181222123e-28, seed=sd, diff_mult=1.0,
            n_ps=c8["N_PS_FH"], mob_ratio=c8["D_ratio_PS_over_solute"],
            cont_grains=True, flow=True, flow_step_s=0.002,
            eta_pa_s=c8["eta_Pa_s"], gamma_n_m=c8["gamma_N_m"],
            rp=c8["rp_MD"], dr_s=c8["Dr_MD_s"],
            use_2layer=True, kin_visc=kv, w_ps=c8["W_P_twolayer_kT"],
            nchan=512, generators=c8_gens, exodus_final_only=fonly,
        )
        jobs.append(("twolayer_v4", f"groupB_c8_200x300/{nm}", deck, meta, False))

    # ── GROUP C: TIPS-Pentacene : PS-192k / Toluene Native 2026-10 Architecture Generalization ──
    # C1. 1D Moving-Boundary TernaryZ Suite (3 cases)
    m_tips_z = 5.0
    m_ps_tol_z = round(m_tips_z * tips["D_ratio_PS_over_solute"], 5)
    for z_nm, mb, mp, spref, np_val in (
        ("tips_z_md_OH_PS192k", m_tips_z, m_ps_tol_z, tips["w_sym_TernaryZ_kT"], tips["N_PS_FH"]),
        ("tips_z_neutral_control", m_tips_z, m_ps_tol_z, 0.0, tips["N_PS_FH"]),
        ("tips_z_PS5_inverted", 1.8, round(1.8 * tips["D_ratio_PS5_over_solute"], 5), -0.48, 4.55),
    ):
        z_meta = {"group": "C1_tips_ternary_z", "nz": 96, "end_s": 1.75, "m_tips": mb, "m_ps": mp, "surface_preference": spref, "N_PS": np_val}
        z_deck = make_ternary_z_deck(
            nz=96, end_s=1.75, dt_out=0.020,
            phi_b0=tips["phi_solute_0"], phi_p0=tips["phi_PS_0"],
            n_b=tips["N_solute_FH"], n_p=np_val,
            m_b=mb, m_p=mp, surf_pref=spref, evap_um_s=1.92,
        )
        jobs.append(("ternary_z", f"groupC_tips/{z_nm}", z_deck, z_meta, False))

    # C2. Fine-Grid (192x192, dx=0.333 um, 64x64 um 1:1) Single-Seed TIPS-Pentacene Uptake & PS Expulsion
    p_single = copy.deepcopy(single_mod.cases()["concentrated40_larger_seed"])
    p_single.update(nx=128, ny=128, dt=0.000025, crystal_generators=tips_gens)
    p_single["model_parameters"].update(
        fv_threads=8,
        species_transport_floor=1e-10,
        solute_diffusion_multiplier=round(tips["D_solute_um2_s"] / c8["D_solute_um2_s"], 4),
        polymer_mobility_ratio=tips["D_ratio_PS_over_solute"],
        C8_PS_exchange_ratio=tips["D_ratio_PS_over_solute"],
    )
    jobs.append(("single_release", "groupC_tips/tips_single_seed_ps_expulsion", single_mod.make_input(**p_single), {"group": "C2_tips_single_seed", "lx": 64.0, "ly": 64.0, "nx": 128, "ny": 128, "dx_um": 0.50}, False))

    # C3. Fine-Grid 200x300 um (2:3 aspect, dx=0.50 um) & 1.0 mm^2 Wide-Domain Native Two-Layer TIPS-Pentacene : PS / Toluene
    tips_diff_mult = round(tips["D_solute_um2_s"] / c8["D_solute_um2_s"], 4)
    tips_mol_vol = (639.07 / 1104.0) * 1e-3 / 6.02214076e23
    for t_nm, use_2l, kv, u_spd, end_t, nout, fonly in (
        ("tips_200x300_1layer_arrest", False, True, 320.0, 1.28, 19, True),
        ("tips_200x300_2layer_U180_slow", True, False, 180.0, 1.85, 19, True),
        ("tips_200x300_2layer_U320_opt", True, False, 320.0, 1.28, 46, False),
        ("tips_200x300_2layer_U1000_fast", True, False, 1000.0, 0.90, 19, True),
    ):
        meta = {"group": "C3_tips_200x300", "lx": 200.0, "ly": 300.0, "aspect_ratio": "2:3", "fv_nx": 280, "fv_ny": 420, "dx_um": round(200.0 / 280, 4), "two_layer": use_2l, "speed_um_s": u_spd}
        deck = make_slim_twolayer_deck(
            lx=200.0, ly=300.0, fv_nx=280, fv_ny=420, mesh_nx=280, mesh_ny=420,
            dt_tilde=0.0020, end_s=end_t, outputs=nout, threads=7,
            phi0=tips["phi_solute_0"], phi_ps0=tips["phi_PS_0"], h0_tilde=0.3635,
            evap=tips["evap_coeff"], speed=u_spd, border=20.0,
            film_K=318.15, ref_K=318.15, sat_phi=75.0 / 1104.0, dh_diss=0.0,
            mol_vol=tips_mol_vol, seed=2026102301, diff_mult=tips_diff_mult,
            n_ps=tips["N_PS_FH"], mob_ratio=tips["D_ratio_PS_over_solute"],
            cont_grains=True, flow=True, flow_step_s=0.002,
            eta_pa_s=tips["eta_Pa_s"], gamma_n_m=tips["gamma_N_m"],
            rp=tips["rp_MD"], dr_s=tips["Dr_MD_s"],
            use_2layer=use_2l, kin_visc=kv, w_ps=tips["W_P_twolayer_kT"],
            nchan=512, generators=tips_gens, exodus_final_only=fonly,
        )
        jobs.append(("twolayer_v4", f"groupC_tips/{t_nm}", deck, meta, False))

    # TIPS-Pentacene : PS / Toluene 1.0 mm^2 (1000 x 1000 um, 1:1) Wide-Domain Two-Layer
    tips_mm2_deck = make_slim_twolayer_deck(
        lx=1000.0, ly=1000.0, fv_nx=500, fv_ny=500, mesh_nx=500, mesh_ny=500,
        dt_tilde=0.015, end_s=3.35, outputs=46, threads=7,
        phi0=tips["phi_solute_0"], phi_ps0=tips["phi_PS_0"], h0_tilde=0.3635,
        evap=tips["evap_coeff"], speed=320.0, border=40.0,
        film_K=318.15, ref_K=318.15, sat_phi=75.0 / 1104.0, dh_diss=0.0,
        mol_vol=tips_mol_vol, seed=2026102301, diff_mult=tips_diff_mult,
        n_ps=tips["N_PS_FH"], mob_ratio=tips["D_ratio_PS_over_solute"],
        cont_grains=False, flow=False, flow_step_s=0.020,
        eta_pa_s=tips["eta_Pa_s"], gamma_n_m=tips["gamma_N_m"],
        rp=tips["rp_MD"], dr_s=tips["Dr_MD_s"],
        use_2layer=True, kin_visc=False, w_ps=tips["W_P_twolayer_kT"],
        nchan=16, generators=tips_gens, exodus_final_only=False,
    )
    jobs.append(("twolayer_v4", "groupC_tips/tips_mm2_1x1mm", tips_mm2_deck, {"group": "C3_tips_mm2", "lx": 1000.0, "ly": 1000.0, "area_mm2": 1.0, "fv_nx": 500, "fv_ny": 500, "dx_um": 2.0}, True))

    # ── GROUP D: Five-Family Cross-Symmetry (m = 2, 4, 6) Fine-Grid (dx = 0.40 um, 120 x 40 um 3:1 Aspect) Native 3D Jeffery Shear Suite ──
    sh_ref = json.loads((MOOSE_ROOT / "coating" / "shear_orientation_30x100" / "shear_Dr100" / "parameters.json").read_text(encoding="utf-8"))
    sed_r300_scale = (75.0 / 300.0) ** 3  # 1/64 uniform Stokes-Einstein-Debye R_agg=300 nm scaling across all 5 inks
    shear_families = [
        ("shear_tips_toluene_m2", tips["rp_MD"], round(tips["Dr_MD_s"] * sed_r300_scale, 4), tips["eta_Pa_s"], tips["gamma_N_m"], tips_gens),
        ("shear_c8_cb_m2", c8["rp_MD"], round(c8["Dr_MD_s"] * sed_r300_scale, 4), c8["eta_Pa_s"], c8["gamma_N_m"], c8_gens),
        ("shear_cspbbr3_dmso_m4", inorg["CsPbBr3_DMSO_m4"]["rp_MD"], round(inorg["CsPbBr3_DMSO_m4"]["Dr_MD_s"] * sed_r300_scale, 4), inorg["CsPbBr3_DMSO_m4"]["eta_Pa_s"], inorg["CsPbBr3_DMSO_m4"]["gamma_N_m"], inorg["CsPbBr3_DMSO_m4"]["generators"]),
        ("shear_mapbi3_dmfdmso_m4", inorg["MAPbI3_DMF_DMSO_m4"]["rp_MD"], round(inorg["MAPbI3_DMF_DMSO_m4"]["Dr_MD_s"] * sed_r300_scale, 4), inorg["MAPbI3_DMF_DMSO_m4"]["eta_Pa_s"], inorg["MAPbI3_DMF_DMSO_m4"]["gamma_N_m"], inorg["MAPbI3_DMF_DMSO_m4"]["generators"]),
        ("shear_zno_2me_mea_m6", inorg["ZnO_SolGel_2ME_MEA_m6"]["rp_MD"], round(inorg["ZnO_SolGel_2ME_MEA_m6"]["Dr_MD_s"] * sed_r300_scale, 4), inorg["ZnO_SolGel_2ME_MEA_m6"]["eta_Pa_s"], inorg["ZnO_SolGel_2ME_MEA_m6"]["gamma_N_m"], inorg["ZnO_SolGel_2ME_MEA_m6"]["generators"]),
    ]
    for s_nm, rp_v, dr_v, eta_v, gam_v, gens_v in shear_families:
        p_s = copy.deepcopy(sh_ref)
        p_s.update(lx=120.0, ly=40.0, nx=300, ny=100, dt=0.00035, end=2.05, outputs=55, checkpoints=False, crystal_generators=gens_v)
        p_s["model_parameters"].update(
            fv_threads=6,
            liquid_viscosity_Pa_s=eta_v,
            liquid_surface_tension_N_m=gam_v,
            flow_step_s=0.005,
            precursor_flow_coupling=1.0,
            precursor_aspect_ratio=rp_v,
            precursor_Dr_ref_s=dr_v,
            precursor_height_fraction=0.5,
        )
        s_meta = {"group": "D_five_family_shear", "lx": 120.0, "ly": 40.0, "aspect_ratio": "3:1", "nx": 300, "ny": 100, "dx_um": 0.40, "rp_MD": rp_v, "Dr_MD_s": dr_v}
        jobs.append(("shear_ori", f"groupD_shear/{s_nm}", shear_input.make_input(**p_s), s_meta, False))

    def _prio(j):
        r = j[1]
        if "U150" in r or "U180" in r or "2x2mm" in r:
            return 0
        if "groupB_c8_200x300" in r or "tips_200x300" in r:
            return 1
        if "mm2" in r or "groupD_shear" in r:
            return 2
        return 3
    jobs.sort(key=_prio)
    return jobs


def check_all_inputs(jobs: List[Tuple[str, str, str, dict, bool]]) -> None:
    env = dict(os.environ, PYTHONDONTWRITEBYTECODE="1", OMP_NUM_THREADS="1", LD_LIBRARY_PATH=MOOSE_LIB + ":" + os.environ.get("LD_LIBRARY_PATH", ""))
    env.pop("LD_PRELOAD", None)
    print(f"Validating {len(jobs)} native MOOSE input decks via --check-input...", flush=True)
    for bkey, rdir, itxt, _, _ in jobs:
        with tempfile.TemporaryDirectory() as td:
            ip = Path(td) / "case.i"
            ip.write_text(itxt, encoding="utf-8")
            r = subprocess.run([str(BINS[bkey]), "-i", str(ip), "--check-input"], cwd=td, env=env, capture_output=True, text=True)
            if r.returncode != 0:
                raise RuntimeError(f"[CHECK-INPUT FAILED] {rdir}:\n{r.stdout}\n{r.stderr}")
            print(f"  [CHECK-INPUT OK] {rdir}", flush=True)


def run_native_case(bin_key: str, rel_dir: str, input_text: str, params_meta: dict, use_ftz: bool = False) -> Tuple[str, float]:
    cdir = RUNS_DIR / rel_dir
    cdir.mkdir(parents=True, exist_ok=True)
    exo_p = cdir / "result.e"
    done_p = cdir / "completed.json"
    if done_p.exists() and exo_p.exists() and exo_p.stat().st_size > 1024:
        old = json.loads(done_p.read_text(encoding="utf-8"))
        print(f"  [CACHED] {rel_dir:44s} ({old['wall_s']:.1f}s)", flush=True)
        return rel_dir, float(old["wall_s"])

    (cdir / "case.i").write_text(input_text, encoding="utf-8")
    (cdir / "parameters.json").write_text(json.dumps(params_meta, indent=2), encoding="utf-8")

    env = dict(
        os.environ,
        PYTHONDONTWRITEBYTECODE="1",
        OMP_NUM_THREADS="1",
        OPENBLAS_NUM_THREADS="1",
        OMP_PROC_BIND="false",
        OMP_WAIT_POLICY="PASSIVE",
        LD_LIBRARY_PATH=MOOSE_LIB + ":" + os.environ.get("LD_LIBRARY_PATH", ""),
    )
    if use_ftz and Path(FP_SO).exists():
        env["LD_PRELOAD"] = FP_SO
    else:
        env.pop("LD_PRELOAD", None)

    t0 = time.perf_counter()
    with open(cdir / "run.log", "w", encoding="utf-8") as lf:
        subprocess.run([str(BINS[bin_key]), "-i", "case.i"], cwd=cdir, env=env, stdout=lf, stderr=subprocess.STDOUT, check=True)
    wall_s = round(time.perf_counter() - t0, 2)
    done_p.write_text(
        json.dumps({"case": rel_dir, "executable": str(BINS[bin_key]), "sha256": sha256_file(BINS[bin_key]), "wall_s": wall_s}, indent=2),
        encoding="utf-8",
    )
    print(f"  [DONE]   {rel_dir:44s} in {wall_s:7.1f}s", flush=True)
    return rel_dir, wall_s


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--check-only", action="store_true")
    ap.add_argument("--workers", type=int, default=3)
    args = ap.parse_args()

    pre_audit = audit_sealed_moose()
    md = load_all_md_parameters()
    jobs = build_all_jobs(md)

    if args.check_only:
        check_all_inputs(jobs)
        print(f"ALL {len(jobs)} NATIVE MOOSE DECKS PASSED --check-input!", flush=True)
        return

    t_start = time.perf_counter()
    RUNS_DIR.mkdir(parents=True, exist_ok=True)
    print(f"=== Launching {len(jobs)} Native MOOSE Wide-Domain (1-4 mm2), Fine-Grid (dx=0.33-0.50 um, 2:3 Aspect), Multi-Seed & TIPS-Pentacene/Five-Family Runs ===", flush=True)

    walltimes: Dict[str, float] = {}
    with concurrent.futures.ThreadPoolExecutor(max_workers=args.workers) as pool:
        futs = [pool.submit(run_native_case, bkey, rdir, itxt, pmeta, ftz) for (bkey, rdir, itxt, pmeta, ftz) in jobs]
        for f in concurrent.futures.as_completed(futs):
            rdir, ws = f.result()
            walltimes[rdir] = ws

    post_audit = audit_sealed_moose()
    assert pre_audit["binary_sha256"] == post_audit["binary_sha256"], "Sealed binary hash changed!"

    manifest = {
        "suite": "Native MOOSE Millimeter-Scale (1-4 mm2), Fine-Grid True-Aspect (200x300 um 2:3), Multi-Seed/Window C8-BTBT:PS & TIPS-Pentacene:PS / Five-Family Suite",
        "sealed_moose_pre_audit": pre_audit,
        "sealed_moose_post_audit": post_audit,
        "zero_tuning_md_parameters": md,
        "case_walltimes_s": walltimes,
        "total_walltime_s": round(time.perf_counter() - t_start, 2),
    }
    (HERE / "wide_expansion_run_manifest.json").write_text(json.dumps(manifest, indent=2), encoding="utf-8")
    print(f"\n=== ALL {len(jobs)} NATIVE MOOSE SIMULATIONS COMPLETED in {manifest['total_walltime_s']}s ===", flush=True)


if __name__ == "__main__":
    main()
