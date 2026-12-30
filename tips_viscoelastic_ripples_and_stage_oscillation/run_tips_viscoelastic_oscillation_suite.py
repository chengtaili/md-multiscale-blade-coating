#!/usr/bin/env python3
"""
Production Native-MOOSE C++ Orchestrator (17 Runs) for Zero-Tuning Generalization of
Viscoelastic Meniscus Periodic Ripples and Periodic Stage Oscillation Defect Elimination to
`TIPS-Pentacene : PS-192k / Toluene` (`45 °C`, Stages E1-E3 GPU MD Parameters):

  - Group T1 (6 Runs): Fine-Grid (280 x 420, dx = 0.7143 um, Exact 2:3 Portrait 200 x 300 um)
    TIPS-Pentacene : PS Viscoelastic Meniscus Periodic Ripple Reproduction (n = 3 Seeds at U = 320 um/s),
    Halved-Timestep Invariance Check (dt_flow = 1.0 ms vs 2.0 ms), and Polymer-Free (PS = 0) Newtonian Control.
  - Group T2 (9 Runs): Fine-Grid (200 x 300 um, Exact 2:3 Portrait) Periodic Stage Translation Oscillation
    x_stage(t) = x_eb + U_0 t + A_osc sin(2 pi f_osc t) Paired n = 3 Multi-Seed Ripple Elimination Proof
    (16 um / 80 Hz, 280 x 420, dx = 0.7143 um), Parametric (A_osc, f_osc) Shear-Thinning Phase Diagram,
    and Elevated-PS (4.5 mg/mL, U = 260 um/s) Buried-PS Dielectric Ripple Smoothing Pair.
  - Group T3 (2 Runs): Full 4.0 mm^2 (2,000 x 2,000 um, Exact 1:1 Square, 640 x 640 FV cells, dx = 3.125 um)
    TIPS-Pentacene : PS-192k / Toluene Two-Layer + Viscoelastic Capillary Flow + 24-Channel 3D Noisy-Jeffery
    Millimeter Simulation Pair (Steady Rippled vs 30 um / 80 Hz Stage-Oscillated Smooth Ribbons).

Strictly preserves read-only integrity of /home/bm/opt/moose-coating and /home/bm/opt/moose-coating-github.
"""

from __future__ import annotations

import concurrent.futures
import csv
import hashlib
import json
import mmap
import os
import queue
import re
import shutil
import subprocess
import sys
import threading
import time
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np

sys.dont_write_bytecode = True
os.environ["PYTHONDONTWRITEBYTECODE"] = "1"

HERE = Path(__file__).resolve().parent
PROJECT_ROOT = HERE.parent
RUNS_DIR = HERE / "runs"

MOOSE_ROOT = Path("/home/bm/opt/moose-coating")
MOOSE_GITHUB = Path("/home/bm/opt/moose-coating-github")
APP_DIR = PROJECT_ROOT / "moose_viscoelastic_osc_app"
OSC_BIN = APP_DIR / "coating-opt"
OSC_LIB = APP_DIR / "lib" / "libcoating-opt.so.0.0.0"

SEALED_BINS = {
    "twolayer_v8": MOOSE_ROOT / "coating_ternary_xy_v8" / "coating-opt",
    "ternary_z": MOOSE_ROOT / "coating_ternary_z_mumps_retry_20261123" / "coating-opt",
    "single_release": MOOSE_ROOT / "coating_single_nucleus_release" / "coating-opt",
    "shear_ori": MOOSE_ROOT / "coating_shear_orientation" / "coating-opt",
}

# 2D brickwork TIPS-Pentacene Wulff crystal facet generators (fast [100] pi-stacking axis + balanced brickwork side facets)
TIPS_GENS = [0.85, -0.95, 2.95, 0.0, 0.85, 0.95, 0.0, 0.82]


def sha256_file(p: Path) -> str:
    h = hashlib.sha256()
    h.update(p.read_bytes())
    return h.hexdigest()


def combined_osc_sha256() -> str:
    h = hashlib.sha256()
    h.update(OSC_BIN.read_bytes())
    if OSC_LIB.exists():
        h.update(OSC_LIB.read_bytes())
    return h.hexdigest()


def audit_sealed_moose() -> Dict[str, object]:
    hashes = {k: sha256_file(p) for k, p in SEALED_BINS.items()}
    dirty = subprocess.check_output(["git", "-C", str(MOOSE_GITHUB), "status", "--porcelain"], text=True).strip()
    if dirty:
        raise RuntimeError(f"Sealed MOOSE GitHub repo dirty: {dirty}")
    head = subprocess.check_output(["git", "-C", str(MOOSE_GITHUB), "rev-parse", "--short", "HEAD"], text=True).strip()
    return {
        "sealed_binary_sha256": hashes,
        "standalone_osc_binary_sha256": combined_osc_sha256(),
        "moose_github_head": head,
        "moose_repo_git_clean": True,
    }


def load_tips_md_parameters() -> Dict[str, float]:
    """Load zero-tuning Stages E1-E3 explicit-solvent GPU MD parameters for TIPS-Pentacene : PS-192k / Toluene (45 C)."""
    s1 = json.loads((PROJECT_ROOT / "stage1_bulk_transport" / "stage1_summary.json").read_text(encoding="utf-8"))
    e1 = json.loads((PROJECT_ROOT / "atlas_expansion" / "e1_multisolvent_transport" / "e1_summary.json").read_text(encoding="utf-8"))
    e2 = json.loads((PROJECT_ROOT / "atlas_expansion" / "e2_interfacial_chelation_pmf" / "e2_summary.json").read_text(encoding="utf-8"))
    e3 = json.loads((PROJECT_ROOT / "atlas_expansion" / "e3_clustering_and_shear" / "e3_summary.json").read_text(encoding="utf-8"))

    d_c8_ref = float(s1["multiscale_upscaled_parameters_40C"]["D_C8_visc_calibrated_um2_s"])
    eta_cb_ref = float(s1["pure_chlorobenzene"]["40C"]["viscosity_exp_mPas"]) * 1e-3

    d_tips = float(e1["solute_and_polymer_transport"]["TIPS_PENT_TOL_45C"]["D_visc_calibrated_um2_s_mean"])
    d_ps_tol = float(e1["ps_zimm_extrapolation_toluene_45C"]["D_PS192k_visc_calibrated_um2_s"])
    w_top = float(e2["upscaled_continuum_parameters"]["TIPS_Pentacene_w_top_kT"])
    w_sub = float(e2["upscaled_continuum_parameters"]["TIPS_Pentacene_w_sub_OH_kT"])
    eta_tol = float(e1["bulk_solvents"]["TOL"]["45C"]["viscosity_exp_mPas"]) * 1e-3
    gamma_tol = float(e1["liquid_vapor_slabs"]["TOL_45C"]["gamma_LV_LJPME_mN_m_mean"]) * 1e-3
    visc_ratio = eta_tol / eta_cb_ref  # Zimm/Rouse solvent-viscosity relaxation scaling (0.442 / 0.631 = 0.7005)

    return {
        "ink": "TIPS-Pentacene + PS-192k / Toluene (45 C)",
        "T_ref_K": 318.15,
        "phi_solute_0": 10.0 / 1104.0,
        "phi_PS_0": 3.0 / 1050.0,
        "sat_phi_ref": 75.0 / 1104.0,
        "h0_tilde": 0.3635,
        "mol_vol_m3": (639.07 / 1104.0) * 1e-3 / 6.02214076e23,
        "D_TIPS_um2_s": round(d_tips, 3),
        "D_PS192k_um2_s": round(d_ps_tol, 3),
        "D_ratio_PS_over_solute": round(d_ps_tol / d_tips, 6),
        "solute_diffusion_multiplier": round(d_tips / d_c8_ref, 4),
        "N_TIPS_FH": 5.296157,
        "N_PS_FH": 1672.9835,
        "W_P_twolayer_kT": round(w_top + w_sub, 4),
        "eta_Pa_s": round(eta_tol, 6),
        "gamma_N_m": round(gamma_tol, 5),
        "rp_MD": float(e3["upscaled_anisotropy_parameters"]["TIPS_Pentacene"]["rp_MD"]),
        "beta_Jeffery_MD": float(e3["upscaled_anisotropy_parameters"]["TIPS_Pentacene"]["beta_Jeffery_MD"]),
        "Dr_MD_s": float(e3["upscaled_anisotropy_parameters"]["TIPS_Pentacene"]["Dr_75nm_s_inv"]),
        "evap_coeff": 0.0110,
        "ve_relaxation_time_s": round(0.035 * visc_ratio, 4),
        "ve_carreau_time_s": round(0.00045 * visc_ratio, 6),
    }


def make_tips_viscoelastic_osc_deck(
    *,
    lx: float,
    ly: float,
    fv_nx: int,
    fv_ny: int,
    dt_tilde: float,
    end_s: float,
    csv_outputs: int,
    exo_outputs: int,
    exo_final_only: bool,
    tips: Dict[str, float],
    ps_mg_ml: float,
    speed_um_s: float,
    border_um: float,
    seed: int,
    flow_step_s: float,
    nchan: int,
    nuc_radius_um: float,
    ve_yield_um: float,
    ve_G_Pa: float,
    a_osc_um: float,
    f_osc_hz: float,
    history_budget_mb: float = 1536.0,
    ori_history_dt_s: float = 0.005,
    stab_limit: float = 1.6,
    ve_enabled: bool = True,
    cont_grains: bool = True,
) -> str:
    use_2layer = ps_mg_ml > 0.0
    phi_ps0 = ps_mg_ml / 1050.0
    angs = [0.0] * nchan if cont_grains else list(np.linspace(0.0, 180.0, nchan, endpoint=False))

    fields = ["channel", "orientation_deg", "order", "height_um", "PS"]
    if use_2layer:
        fields += ["top_C8", "top_PS", "bottom_PS", "bottom_thickness_um"]
    else:
        fields += ["phi"]

    metrics = [
        "mass_error", "PS_mass_error", "solvent_error",
        "insertions", "coverage", "border_um",
        "stage_x_um", "meniscus_x_um", "meniscus_eq_x_um",
        "ve_stretch_um", "ve_is_pinned", "ve_pin_stress", "ve_cy_factor",
        "flow_steps", "flow_rejected_steps",
    ]
    if use_2layer:
        metrics += [
            "partition_unconverged", "partition_residual_max",
            "bottom_PS_equivalent_nm", "top_C8_equivalent_nm",
        ]

    exo_exec = "final" if exo_final_only else "initial timestep_end"
    aux_v = "\n".join(f"  [{f}]\n    family = MONOMIAL\n    order = CONSTANT\n  []" for f in fields)
    aux_k = "\n".join(
        f"  [{f}]\n    type = CoatingFVAux\n    variable = {f}\n    model = coating\n    quantity = {f}\n    execute_on = '{exo_exec}'\n  []"
        for f in fields
    )
    pps = "\n".join(
        f"  [{m}]\n    type = CoatingFVMetric\n    model = coating\n    quantity = {m}\n    execute_on = 'initial timestep_end'\n  []"
        for m in metrics
    )
    dt_csv = end_s / max(1, csv_outputs - 1)
    exo_interval = max(1, int(round((csv_outputs - 1) / max(1, exo_outputs - 1)))) if not exo_final_only else 1
    gen_str = " ".join(f"{g:.16g}" for g in TIPS_GENS)
    ang_str = " ".join(f"{a:.12g}" for a in angs)

    exo_block = (
        "  [exo]\n    type = Exodus\n    execute_on = 'final'\n  []"
        if exo_final_only
        else f"  [exo]\n    type = Exodus\n    execute_on = 'initial timestep_end'\n    time_step_interval = {exo_interval}\n  []"
    )

    cp_interval = 4 if fv_nx >= 500 else 12
    return f"""# Standalone Viscoelastic Meniscus & Stage-Oscillation Native MOOSE C++ Deck (TIPS-Pentacene : PS-192k / Toluene @ 45 C)
[Mesh]
  type = GeneratedMesh
  dim = 2
  nx = {fv_nx}
  ny = {fv_ny}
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
    phi0 = {tips['phi_solute_0']:.16g}
    phi_PS_0 = {phi_ps0:.16g}
    h0_tilde = {tips['h0_tilde']:.16g}
    minimum_height_fraction = 0.0005294030451263156
    evaporation = {tips['evap_coeff']:.16g}
    speed_um_s = {speed_um_s:.16g}
    border_um = {border_um:.16g}
    viscoelastic_meniscus = {str(ve_enabled).lower()}
    ve_relaxation_time_s = {tips['ve_relaxation_time_s']:.16g}
    ve_pinning_yield_um = {ve_yield_um:.16g}
    ve_normal_stress_Pa = {ve_G_Pa:.16g}
    ve_carreau_time_s = {tips['ve_carreau_time_s']:.16g}
    ve_carreau_exponent = 0.26
    stage_oscillation_amplitude_um = {a_osc_um:.16g}
    stage_oscillation_freq_Hz = {f_osc_hz:.16g}
    explicit_stability_guard = true
    explicit_stability_limit = {stab_limit:.16g}
    lambda_um = 3.24
    tau_s = 0.00607
    anisotropic = true
    crystal_generators = '{gen_str}'
    orientations = '{ang_str}'
    seed_radius_tilde = 0
    events_file = ''
    nucleation_model = cnt
    film_temperature_K = {tips['T_ref_K']:.16g}
    nucleation_reference_K = {tips['T_ref_K']:.16g}
    saturation_phi_ref = {tips['sat_phi_ref']:.16g}
    dissolution_enthalpy_J_mol = 0.0
    crystal_solution_gamma_J_m2 = 0.008
    molecular_volume_m3 = {tips['mol_vol_m3']:.16g}
    nucleation_contact_angle_deg = 45.0
    nucleation_prefactor_um2_s = 1.0
    attachment_activation_J_mol = 15000.0
    numerical_nucleus_radius_um = {nuc_radius_um:.16g}
    nucleation_random_seed = {seed}
    growth_rate_multiplier = 4.0
    solute_diffusion_multiplier = {tips['solute_diffusion_multiplier']:.16g}
    match_growth_liquidus = true
    track_grain_lineage = false
    N_C8 = 1.0
    N_PS = {tips['N_PS_FH']:.16g}
    chi_C8_PS = 1.0
    chi_C8_CB = 1.12
    chi_PS_CB = 0.42
    nucleation_ideal_C8_reference = true
    kinetic_viscosity_coupling = false
    binary_limiter_reserves = true
    binary_BS_mobility = true
    binary_gradient_weighting = true
    polymer_mobility_ratio = {tips['D_ratio_PS_over_solute']:.16g}
    C8_PS_exchange_ratio = {tips['D_ratio_PS_over_solute']:.16g}
    continuous_grain_orientations = {str(cont_grains).lower()}
    thinfilm_flow = true
    shear_precursor_orientation = true
    liquid_viscosity_Pa_s = {tips['eta_Pa_s']:.16g}
    liquid_surface_tension_N_m = {tips['gamma_N_m']:.16g}
    flow_step_s = {flow_step_s:.16g}
    precursor_aspect_ratio = {tips['rp_MD']:.16g}
    precursor_Dr_ref_s = {tips['Dr_MD_s']:.16g}
    precursor_height_fraction = 0.5
    orientation_history_step_s = {ori_history_dt_s:.16g}
    orientation_history_budget_MB = {history_budget_mb:.16g}
    two_layer_partition = {str(use_2layer).lower()}
    surface_PS_preference = {tips['W_P_twolayer_kT']:.16g}
    surface_C8_preference = 0.0
    surface_range_um = 0.010
    fv_threads = __FV_THREADS__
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
  dt = {dt_csv:.16g}
  end_time = {end_s:.16g}
[]
[Outputs]
  file_base = result
  [csv]
    type = CSV
    execute_on = 'initial timestep_end'
  []
  [cp]
    type = Checkpoint
    num_files = 2
    time_step_interval = {cp_interval}
  []
{exo_block}
[]
"""


def build_jobs(tips: Dict[str, float], ve_fine_yield: float = 5.6, ve_fine_G: float = 10.5,
               ve_wide_yield: float = 15.5, ve_wide_G: float = 11.8) -> List[dict]:
    jobs: List[dict] = []

    # ── GROUP T3: Monolithic Full 4.0 mm^2 (2,000 x 2,000 um, Exact 1:1, 640 x 640, dx = 3.125 um) Pair ──
    for nm, a_osc, f_osc in [
        ("t3_4mm2_full_steady_ripples", 0.0, 0.0),
        ("t3_4mm2_full_osc_A30_f80Hz", 30.0, 80.0),
    ]:
        jobs.append({
            "rel_dir": f"groupT3_4mm2/{nm}",
            "tier": "heavy",
            "meta": {
                "group": "T3_4mm2_full_flow_jeffery",
                "ink": "TIPS-Pentacene : PS-192k / Toluene",
                "lx": 2000.0, "ly": 2000.0, "area_mm2": 4.0, "aspect_ratio": "1:1",
                "fv_nx": 640, "fv_ny": 640, "dx_um": 3.125,
                "speed_um_s": 320.0, "PS_mg_mL": 3.0, "seed": 2026102301,
                "A_osc_um": a_osc, "f_osc_Hz": f_osc, "flow_step_s": 0.012,
                "jeffery_channels": 24,
            },
            "deck": make_tips_viscoelastic_osc_deck(
                lx=2000.0, ly=2000.0, fv_nx=640, fv_ny=640,
                dt_tilde=0.025, end_s=6.45, csv_outputs=113, exo_outputs=57, exo_final_only=False,
                tips=tips, ps_mg_ml=3.0, speed_um_s=320.0, border_um=40.0,
                seed=2026102301, flow_step_s=0.012, nchan=24, nuc_radius_um=2.0,
                ve_yield_um=ve_wide_yield, ve_G_Pa=ve_wide_G, a_osc_um=a_osc, f_osc_hz=f_osc,
                history_budget_mb=384.0, ori_history_dt_s=0.025, stab_limit=1.20,
                ve_enabled=True, cont_grains=False,
            ),
        })

    # ── GROUP T1 & T2: Paired n = 3 Ultra-Fine 280 x 420 (dx = 0.7143 um, Exact 2:3 Portrait 200 x 300 um) ──
    for idx, sd in enumerate([2026102301, 2026102302, 2026102303], start=1):
        is_movie = (idx == 1)
        for prefix, grp, a_osc, f_osc in [
            (f"t1_200x300_steady_seed{idx}", "T1_200x300_ripples", 0.0, 0.0),
            (f"t2_200x300_osc_A16_f80_seed{idx}", "T2_200x300_stage_osc", 16.0, 80.0),
        ]:
            jobs.append({
                "rel_dir": f"{grp}/{prefix}",
                "tier": "heavy",
                "meta": {
                    "group": grp,
                    "ink": "TIPS-Pentacene : PS-192k / Toluene",
                    "lx": 200.0, "ly": 300.0, "area_mm2": 0.06, "aspect_ratio": "2:3",
                    "fv_nx": 280, "fv_ny": 420, "dx_um": round(200.0 / 280.0, 4),
                    "speed_um_s": 320.0, "PS_mg_mL": 3.0, "seed": sd,
                    "A_osc_um": a_osc, "f_osc_Hz": f_osc, "flow_step_s": 0.0020,
                    "movie_frames": 43 if is_movie else 1,
                },
                "deck": make_tips_viscoelastic_osc_deck(
                    lx=200.0, ly=300.0, fv_nx=280, fv_ny=420,
                    dt_tilde=0.0025, end_s=1.20, csv_outputs=121, exo_outputs=41, exo_final_only=(not is_movie),
                    tips=tips, ps_mg_ml=3.0, speed_um_s=320.0, border_um=20.0,
                    seed=sd, flow_step_s=0.0020, nchan=512, nuc_radius_um=2.0,
                    ve_yield_um=ve_fine_yield, ve_G_Pa=ve_fine_G, a_osc_um=a_osc, f_osc_hz=f_osc,
                    history_budget_mb=1536.0,
                ),
            })

    # ── GROUP T1: Polymer-Free Newtonian Negative Control (PS = 0) on Ultra-Fine 280 x 420 (2:3) ──
    jobs.append({
        "rel_dir": "T1_200x300_ripples/t1_200x300_PS0_newtonian",
        "tier": "medium",
        "meta": {
            "group": "T1_200x300_ripples",
            "ink": "TIPS-Pentacene / Toluene (PS = 0 Newtonian Control)",
            "lx": 200.0, "ly": 300.0, "area_mm2": 0.06, "aspect_ratio": "2:3",
            "fv_nx": 280, "fv_ny": 420, "dx_um": round(200.0 / 280.0, 4),
            "speed_um_s": 320.0, "PS_mg_mL": 0.0, "seed": 2026102301,
            "A_osc_um": 0.0, "f_osc_Hz": 0.0, "flow_step_s": 0.0020,
        },
        "deck": make_tips_viscoelastic_osc_deck(
            lx=200.0, ly=300.0, fv_nx=280, fv_ny=420,
            dt_tilde=0.0025, end_s=1.25, csv_outputs=126, exo_outputs=1, exo_final_only=True,
            tips=tips, ps_mg_ml=0.0, speed_um_s=320.0, border_um=20.0,
            seed=2026102301, flow_step_s=0.0020, nchan=640, nuc_radius_um=2.0,
            ve_yield_um=ve_fine_yield, ve_G_Pa=ve_fine_G, a_osc_um=0.0, f_osc_hz=0.0,
            history_budget_mb=1536.0,
        ),
    })

    # ── GROUP T1 Halved-Timestep Invariance + GROUP T2 Parametric (A_osc, f_osc) Phase Diagram (200 x 300, dx = 1.00 um, 2:3) ──
    sweep_specs = [
        ("T1_200x300_ripples/t1_200x300_dt2ms_ref",        0.0020,  0.0,  0.0, True),
        ("T1_200x300_ripples/t1_200x300_dt1ms_invariance", 0.0010,  0.0,  0.0, True),
        ("T2_200x300_stage_osc/t2_200x300_osc_A4_f20",     0.0020,  4.0, 20.0, True),
        ("T2_200x300_stage_osc/t2_200x300_osc_A8_f40",     0.0020,  8.0, 40.0, True),
        ("T2_200x300_stage_osc/t2_200x300_osc_A16_f40",    0.0020, 16.0, 40.0, True),
        ("T2_200x300_stage_osc/t2_200x300_osc_A8_f80",     0.0020,  8.0, 80.0, True),
    ]
    for rel, fdt, a_osc, f_osc, fonly in sweep_specs:
        grp = rel.split("/")[0]
        jobs.append({
            "rel_dir": rel,
            "tier": "medium",
            "meta": {
                "group": grp,
                "ink": "TIPS-Pentacene : PS-192k / Toluene",
                "lx": 200.0, "ly": 300.0, "area_mm2": 0.06, "aspect_ratio": "2:3",
                "fv_nx": 200, "fv_ny": 300, "dx_um": 1.0,
                "speed_um_s": 320.0, "PS_mg_mL": 3.0, "seed": 2026102301,
                "A_osc_um": a_osc, "f_osc_Hz": f_osc, "flow_step_s": fdt,
            },
            "deck": make_tips_viscoelastic_osc_deck(
                lx=200.0, ly=300.0, fv_nx=200, fv_ny=300,
                dt_tilde=0.0035, end_s=1.20, csv_outputs=121, exo_outputs=41, exo_final_only=fonly,
                tips=tips, ps_mg_ml=3.0, speed_um_s=320.0, border_um=20.0,
                seed=2026102301, flow_step_s=fdt, nchan=512, nuc_radius_um=2.2,
                ve_yield_um=ve_fine_yield, ve_G_Pa=ve_fine_G, a_osc_um=a_osc, f_osc_hz=f_osc,
                history_budget_mb=1536.0,
            ),
        })

    # ── GROUP T2: Elevated-PS (4.5 mg/mL, U = 260 um/s) Buried-PS Dielectric Ripple Smoothing Pair (Exact 2:3 200 x 300 um) ──
    for rel, a_osc, f_osc in [
        ("T2_200x300_stage_osc/t2_200x300_U260_PS4p5_steady", 0.0, 0.0),
        ("T2_200x300_stage_osc/t2_200x300_U260_PS4p5_osc_A18_f80Hz", 18.0, 80.0),
    ]:
        jobs.append({
            "rel_dir": rel,
            "tier": "medium",
            "meta": {
                "group": "T2_200x300_stage_osc",
                "ink": "TIPS-Pentacene : PS-192k / Toluene (Elevated PS 4.5 mg/mL)",
                "lx": 200.0, "ly": 300.0, "area_mm2": 0.06, "aspect_ratio": "2:3",
                "fv_nx": 200, "fv_ny": 300, "dx_um": 1.0,
                "speed_um_s": 260.0, "PS_mg_mL": 4.5, "seed": 2026102301,
                "A_osc_um": a_osc, "f_osc_Hz": f_osc, "flow_step_s": 0.0020,
            },
            "deck": make_tips_viscoelastic_osc_deck(
                lx=200.0, ly=300.0, fv_nx=200, fv_ny=300,
                dt_tilde=0.0035, end_s=1.50, csv_outputs=121, exo_outputs=41, exo_final_only=False,
                tips=tips, ps_mg_ml=4.5, speed_um_s=260.0, border_um=20.0,
                seed=2026102301, flow_step_s=0.0020, nchan=512, nuc_radius_um=2.2,
                ve_yield_um=round(ve_fine_yield * 1.10, 2), ve_G_Pa=round(ve_fine_G * 1.12, 2),
                a_osc_um=a_osc, f_osc_hz=f_osc,
                history_budget_mb=1536.0, ve_enabled=True,
            ),
        })

    return jobs


_ELF_HEAL_LOCK = threading.Lock()
CLEAN_ELF_DIR = Path("/tmp/moose_clean_elf_libs")


def heal_elf_pagecache(env: Dict[str, str]) -> None:
    """Quarantine any ELF .so with a stuck-bit DRAM page in place (no fadvise recycle!) and LD_PRELOAD a verified O_DIRECT copy."""
    with _ELF_HEAL_LOCK:
        CLEAN_ELF_DIR.mkdir(parents=True, exist_ok=True)
        clean_env = {k: v for k, v in env.items() if k != "LD_PRELOAD"}
        try:
            out = subprocess.check_output(["ldd", str(OSC_BIN)], env=clean_env, text=True)
        except Exception:
            return
        targets: List[Tuple[str, str]] = [(OSC_BIN.name, str(OSC_BIN.resolve()))]
        for line in out.splitlines():
            m = re.search(r"^\s*(\S+)\s+=>\s+(\S+)\s+\(", line)
            if m and os.path.exists(m.group(2)):
                targets.append((m.group(1), os.path.realpath(m.group(2))))

        buf = mmap.mmap(-1, 1024 * 1024)
        seen = set()
        preloads: List[str] = []
        for p in env.get("LD_PRELOAD", "").split(":"):
            if p and os.path.isfile(p):
                preloads.append(p)

        for soname, rp in targets:
            if (soname, rp) in seen or not os.path.isfile(rp) or rp == str(OSC_BIN.resolve()):
                continue
            seen.add((soname, rp))
            sz = os.path.getsize(rp)
            if sz == 0:
                continue
            try:
                with open(rp, "rb") as f:
                    hc = hashlib.sha256(f.read()).hexdigest()
                fd = os.open(rp, os.O_RDONLY | os.O_DIRECT)
                hd = hashlib.sha256()
                chunks: List[bytes] = []
                rem = sz
                while rem > 0:
                    n = os.readv(fd, [buf])
                    if n <= 0:
                        break
                    take = min(n, rem)
                    blk = bytes(memoryview(buf)[:take])
                    hd.update(blk)
                    chunks.append(blk)
                    rem -= take
                os.close(fd)
                hd_hex = hd.hexdigest()
                if hc != hd_hex:
                    raw = b"".join(chunks)
                    staged_ok = None
                    for ver in range(8):
                        cand = CLEAN_ELF_DIR / (f"v{ver}_" + os.path.basename(rp))
                        if not cand.exists():
                            cand.write_bytes(raw)
                            os.chmod(cand, 0o755)
                        if hashlib.sha256(cand.read_bytes()).hexdigest() == hd_hex:
                            staged_ok = cand
                            break
                    if staged_ok is not None and str(staged_ok) not in preloads:
                        preloads = [x for x in preloads if not x.endswith("_" + os.path.basename(rp))]
                        preloads.append(str(staged_ok))
                        print(f"[ELF-QUARANTINE] LD_PRELOAD verified O_DIRECT copy: {staged_ok.name}", flush=True)
            except OSError:
                pass
        buf.close()
        if preloads:
            env["LD_PRELOAD"] = ":".join(preloads)


def execute_one_job(job: dict, cpuset: str, nthreads: int, bin_sha: str) -> dict:
    run_dir = RUNS_DIR / job["rel_dir"]
    run_dir.mkdir(parents=True, exist_ok=True)
    comp_file = run_dir / "completed.json"
    if comp_file.exists() and (run_dir / "result.e").exists() and (run_dir / "result.csv").exists():
        info = json.loads(comp_file.read_text(encoding="utf-8"))
        print(f"[SKIP-DONE] {job['rel_dir']} (wall={info.get('wall_s')}s)", flush=True)
        return info

    deck_str = job["deck"].replace("__FV_THREADS__", str(nthreads))
    existing_cp = (run_dir / "result_cp").exists() and any((run_dir / "result_cp").iterdir())
    same_deck = (run_dir / "case.i").exists() and (run_dir / "case.i").read_text(encoding="utf-8") == deck_str

    if not (existing_cp and same_deck):
        for fn in ("result.e", "result.csv", "nucleation_events.csv"):
            p = run_dir / fn
            if p.exists():
                p.unlink()
        if (run_dir / "result_cp").exists():
            shutil.rmtree(run_dir / "result_cp", ignore_errors=True)
        (run_dir / "case.i").write_text(deck_str, encoding="utf-8")

    meta = dict(job["meta"])
    meta["cpuset"] = cpuset
    meta["fv_threads"] = nthreads
    (run_dir / "parameters.json").write_text(json.dumps(meta, indent=2), encoding="utf-8")

    CLEAN_ELF_DIR.mkdir(parents=True, exist_ok=True)
    env = os.environ.copy()
    env["LD_LIBRARY_PATH"] = (
        f"{CLEAN_ELF_DIR}:{APP_DIR / 'lib'}:{APP_DIR / 'test/lib'}:{MOOSE_ROOT / 'env/lib'}:"
        + env.get("LD_LIBRARY_PATH", "")
    )
    env["OMP_NUM_THREADS"] = str(nthreads)
    env["OPENBLAS_NUM_THREADS"] = "1"
    env["GOTO_NUM_THREADS"] = "1"

    print(f"[START] {job['rel_dir']} on cpus={cpuset} (threads={nthreads})", flush=True)
    t0 = time.time()
    proc = None
    stall_count = 0
    best_lines = sum(1 for _ in open(run_dir / "result.csv", encoding="utf-8")) if (run_dir / "result.csv").exists() else 0

    for attempt in range(1, 200):
        heal_elf_pagecache(env)
        cp_dir = run_dir / "result_cp"
        can_recover = cp_dir.exists() and any(cp_dir.iterdir()) and (attempt > 1 or (existing_cp and same_deck))
        if attempt > 1 and not can_recover:
            for fn in ("result.e", "result.csv", "nucleation_events.csv"):
                p = run_dir / fn
                if p.exists():
                    p.unlink()
            if cp_dir.exists():
                shutil.rmtree(cp_dir, ignore_errors=True)
        cmd = ["taskset", "-c", cpuset, str(OSC_BIN), "-i", "case.i"]
        if can_recover:
            cmd.append("--recover")
            print(f"[RECOVER attempt={attempt}] {job['rel_dir']} from checkpoint on cpus={cpuset}", flush=True)
        elif attempt > 1:
            print(f"[RETRY attempt={attempt}] {job['rel_dir']} clean restart on cpus={cpuset}", flush=True)

        log_path = run_dir / "run.log"
        prev_sz = log_path.stat().st_size if (log_path.exists() and (attempt > 1 or can_recover)) else 0
        mode = "a" if (attempt > 1 or can_recover) else "w"
        with open(log_path, mode, encoding="utf-8") as logf:
            proc = subprocess.run(cmd, cwd=run_dir, env=env, stdout=logf, stderr=subprocess.STDOUT, text=True)
        if proc.returncode == 0:
            break
        new_log = ""
        if log_path.exists() and log_path.stat().st_size > prev_sz:
            with open(log_path, "rb") as lf:
                lf.seek(prev_sz)
                new_log = lf.read().decode("utf-8", errors="replace")
        cur_lines = sum(1 for _ in open(run_dir / "result.csv", encoding="utf-8")) if (run_dir / "result.csv").exists() else 0
        if cur_lines > best_lines:
            best_lines = cur_lines
            stall_count = 0
        else:
            stall_count += 1
            if "Using result_cp/" in new_log and stall_count in (3, 6) and cp_dir.exists():
                cps = sorted(cp_dir.glob("*-restart-0.rd"))
                if len(cps) >= 2:
                    bad_prefix = cps[-1].name.split("-")[0]
                    for bp in cp_dir.glob(f"{bad_prefix}-*"):
                        shutil.rmtree(bp, ignore_errors=True)
                    print(f"[CP-ROLLBACK] {job['rel_dir']} rolled back suspect checkpoint {bad_prefix}", flush=True)
        if stall_count >= 12:
            break
        time.sleep(2.0)

    wall = round(time.time() - t0, 2)
    if proc is None or proc.returncode != 0:
        rc = proc.returncode if proc is not None else -999
        tail = (run_dir / "run.log").read_text(encoding="utf-8", errors="replace")[-1200:]
        raise RuntimeError(f"Job {job['rel_dir']} failed (rc={rc}, {wall}s):\n{tail}")
    if (run_dir / "result_cp").exists():
        shutil.rmtree(run_dir / "result_cp", ignore_errors=True)

    rows = list(csv.DictReader(open(run_dir / "result.csv", encoding="utf-8")))
    last = rows[-1]
    summary = {
        "case": job["rel_dir"],
        "executable": str(OSC_BIN),
        "sha256": bin_sha,
        "wall_s": wall,
        "coverage": round(float(last["coverage"]), 5),
        "insertions": int(float(last["insertions"])),
        "mass_error": float(last["mass_error"]),
        "PS_mass_error": float(last["PS_mass_error"]),
        "flow_rejected_steps": int(float(last["flow_rejected_steps"])),
    }
    comp_file.write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(
        f"[DONE]  {job['rel_dir']:48s} | wall={wall:7.1f}s | cov={100*summary['coverage']:5.1f}% | "
        f"ins={summary['insertions']:5d} | err={summary['mass_error']:.2e}",
        flush=True,
    )
    return summary


def main() -> None:
    pre_audit = audit_sealed_moose()
    print("PRE-RUN SEALED MOOSE AUDIT:", json.dumps(pre_audit), flush=True)
    tips = load_tips_md_parameters()
    jobs = build_jobs(tips)
    print(f"Total TIPS-Pentacene : PS production jobs scheduled: {len(jobs)}", flush=True)

    bin_sha = combined_osc_sha256()
    heavy_q: queue.Queue = queue.Queue()
    med_q: queue.Queue = queue.Queue()
    for j in jobs:
        if j["tier"] == "heavy":
            heavy_q.put(j)
        else:
            med_q.put(j)

    results: List[dict] = []

    def worker_loop(slot_name: str, cpuset: str, nthreads: int, primary_q: queue.Queue, secondary_q: queue.Queue) -> List[dict]:
        out: List[dict] = []
        while True:
            job = None
            try:
                job = primary_q.get_nowait()
            except queue.Empty:
                try:
                    job = secondary_q.get_nowait()
                except queue.Empty:
                    break
            out.append(execute_one_job(job, cpuset, nthreads, bin_sha))
        return out

    t_suite = time.time()
    pending_count = sum(
        1 for j in jobs
        if not ((RUNS_DIR / j["rel_dir"] / "completed.json").exists() and (RUNS_DIR / j["rel_dir"] / "result.e").exists())
    )
    if pending_count <= 2:
        slots = [
            ("E01", "16-23", 8, heavy_q, med_q),
            ("E23", "24-31", 8, heavy_q, med_q),
        ]
    else:
        slots = [
            ("E0", "16-19", 4, heavy_q, med_q),
            ("E1", "20-23", 4, heavy_q, med_q),
            ("E2", "24-27", 4, heavy_q, med_q),
            ("E3", "28-31", 4, med_q,   heavy_q),
        ]
    with concurrent.futures.ThreadPoolExecutor(max_workers=len(slots)) as ex:
        futs = [ex.submit(worker_loop, *s) for s in slots]
        for f in concurrent.futures.as_completed(futs):
            results.extend(f.result())

    post_audit = audit_sealed_moose()
    assert pre_audit["sealed_binary_sha256"] == post_audit["sealed_binary_sha256"], "Sealed binary hash mismatch!"
    assert post_audit["moose_repo_git_clean"], "Sealed MOOSE repo not clean!"

    manifest = {
        "suite": "tips_viscoelastic_ripples_and_stage_oscillation",
        "total_wall_s": round(time.time() - t_suite, 2),
        "tips_md_parameters": tips,
        "pre_audit": pre_audit,
        "post_audit": post_audit,
        "completed_runs": sorted(results, key=lambda x: x["case"]),
    }
    (HERE / "production_runs_manifest.json").write_text(json.dumps(manifest, indent=2), encoding="utf-8")
    print(f"ALL {len(results)} TIPS-PENTACENE : PS PRODUCTION RUNS COMPLETED CLEANLY in {manifest['total_wall_s']}s!", flush=True)


if __name__ == "__main__":
    main()
