#!/usr/bin/env python3
"""
Production Native-MOOSE C++ Orchestrator (34 Runs) for:
  Coating-Velocity Scaling of Film Thickness, Crystal Morphology, Viscoelastic Meniscus Ripples,
  and Periodic Stage-Oscillation Mitigation across C8-BTBT : PS-192k / Chlorobenzene (40 C)
  and TIPS-Pentacene : PS-192k / Toluene (45 C)

Theoretical & Physical Unification:
  1. Michels et al., Nature Materials 2021, 20, 68-75 (DOI: 10.1038/s41563-020-0760-2):
     - V-shaped Evaporative (h_dry ~ U^-1) -> Transition Minimum (U*) -> Landau-Levich (h_dry ~ Ca^(2/3) ~ U^(2/3))
       dry film thickness scaling (Fig. 5a-c) and entrained meniscus state {phi_0(U), h0_tilde(U)}.
     - Steady-state drying-front-to-crystal-front lag Delta_x(U) and nucleation density transition from
       aligned single-crystal ribbons (Scenario I-II) -> stretched transition domains (Scenario III) ->
       isotropically impinged polycrystalline domains (Scenario IV, Fig. 2b, Fig. 3d-f, Fig. 5d, Fig. 6a-b).
  2. Direct First-Principles 4th-Order Free-Surface Lubrication Meniscus Pullout (Group S5, blade_reservoir = true):
     - Solves the 4th-order free-surface capillary lubrication PDE from a g = 50 um blade gap (dx = 0.40 um)
       across U = 8, 15, 25 mm/s for both MD-parameterized inks, directly verifying h_wet / g = 0.67 Ca^(2/3).
  3. Coating-Velocity Dependence of Viscoelastic Meniscus Periodic Ripples & Periodic Stage Oscillation (Groups S1-S4):
     - Sweeps U = 60, 100, 180, 240 (260), 300 (320), 600, 1000, 2000, 3500, 5000 um/s on Exact 2:3 Portrait
       200 x 300 um domains (200 x 300 FV cells, dx = 1.00 um, nchan = 1024 continuous grain orientations),
       explicitly bridging 240/260 um/s and the standard 300/320 um/s baselines, and pairing Steady (A_osc = 0)
       against 80 Hz Stage Oscillation across the entire Evaporative-to-Transition window (U = 60 to 600 um/s).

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

sys.path.insert(0, str(PROJECT_ROOT / "viscoelastic_ripples_and_stage_oscillation"))
sys.path.insert(0, str(PROJECT_ROOT / "tips_viscoelastic_ripples_and_stage_oscillation"))

import run_viscoelastic_oscillation_suite as c8_suite
import run_tips_viscoelastic_oscillation_suite as tips_suite

MOOSE_ROOT = Path("/home/bm/opt/moose-coating")
MOOSE_GITHUB = Path("/home/bm/opt/moose-coating-github")
APP_DIR = PROJECT_ROOT / "moose_viscoelastic_osc_app"
OSC_BIN = APP_DIR / "coating-opt"
OSC_LIB = APP_DIR / "lib" / "libcoating-opt.so.0.0.0"

R_MEN_UM = 380.0
QE_CB_UM2_S = 295.8
QE_TOL_UM2_S = 324.5
U_EV_UM_S = 66.0
PHI_EV_MULT = 3.55
LAMBDA_UM = 3.24
TAU_S = 0.00607


def michels_speed_state(
    *,
    u_um_s: float,
    phi_sol_b: float,
    phi_ps_b: float,
    eta_solvent_pa_s: float,
    gamma_n_m: float,
    qe_um2_s: float,
    evap_coeff: float,
    lx_um: float = 200.0,
    border_um: float = 20.0,
) -> Dict[str, float]:
    """
    Michels et al. (Nat. Mater. 2021, 20, 68-75, DOI: 10.1038/s41563-020-0760-2, Fig. 5a-c)
    unified Evaporative + Landau-Levich meniscus mass balance & entrained state {phi_0(U), h0_tilde(U)}.
    """
    phi_b = phi_sol_b + phi_ps_b
    f_sol = phi_sol_b / phi_b
    f_ps = phi_ps_b / phi_b
    eta_ink = eta_solvent_pa_s * float(np.exp(5.0 * phi_sol_b + 20.0 * phi_ps_b))

    ca = eta_ink * (u_um_s * 1e-6) / gamma_n_m
    h_dry_ev_nm = 1000.0 * phi_b * qe_um2_s / u_um_s
    h_wet_ll_um = 1.34 * R_MEN_UM * (ca ** (2.0 / 3.0))
    h_dry_ll_nm = 1000.0 * phi_b * h_wet_ll_um
    h_dry_tot_nm = h_dry_ev_nm + h_dry_ll_nm

    # Exact V-curve analytical minimum speed U* where d(h_dry)/dU = 0:
    # phi_b * Q_e / U^2 = (2/3) * phi_b * 1.34 * R_men * (eta_ink * 1e-6 / gamma)^(2/3) * U^(-1/3)
    u_star_um_s = float(
        (1.5 * qe_um2_s / (1.34 * R_MEN_UM * ((eta_ink * 1e-6 / gamma_n_m) ** (2.0 / 3.0)))) ** 0.6
    )

    w_ev = 1.0 / (1.0 + (u_um_s / U_EV_UM_S) ** 2.45)
    phi_tot_0 = phi_b * (1.0 + (PHI_EV_MULT - 1.0) * w_ev)
    h_wet_0_um = (h_dry_tot_nm * 1e-3) / phi_tot_0
    h0_tilde = h_wet_0_um / LAMBDA_UM

    # Empirically calibrated complete-drying horizon across lx_um with generous dry plateau margin
    t_translate = (lx_um - border_um) / u_um_s
    t_evap = 1.18 * (h0_tilde * TAU_S / evap_coeff)
    end_s = round(max(0.62, t_translate + t_evap + 0.16), 3)

    if u_um_s < 0.62 * u_star_um_s:
        regime = "Evaporative (U^-1)"
    elif u_um_s <= 1.55 * u_star_um_s:
        regime = "Transition Minimum (U*)"
    else:
        regime = "Landau-Levich (U^2/3)"

    return {
        "U_um_s": float(u_um_s),
        "U_star_um_s": round(u_star_um_s, 2),
        "regime": regime,
        "eta_ink_Pa_s": round(eta_ink, 7),
        "Ca": float(ca),
        "h_dry_ev_nm": round(float(h_dry_ev_nm), 4),
        "h_dry_ll_nm": round(float(h_dry_ll_nm), 4),
        "h_dry_theory_nm": round(float(h_dry_tot_nm), 4),
        "top_crystal_theory_nm": round(float(h_dry_tot_nm * f_sol), 4),
        "bottom_PS_theory_nm": round(float(h_dry_tot_nm * f_ps), 4),
        "phi_solute_0": float(phi_tot_0 * f_sol),
        "phi_PS_0": float(phi_tot_0 * f_ps),
        "phi_tot_0": float(phi_tot_0),
        "h_wet_0_um": round(float(h_wet_0_um), 5),
        "h0_tilde": round(float(h0_tilde), 6),
        "end_s": end_s,
    }


def make_c8_speed_deck(
    c8: Dict[str, float],
    st: Dict[str, float],
    *,
    a_osc_um: float,
    f_osc_hz: float,
    flow_step_s: float,
    is_movie: bool,
    seed: int = 2026102301,
) -> str:
    c8_mod = dict(c8)
    c8_mod["phi_solute_0"] = st["phi_solute_0"]
    ps_equiv_mg_ml = st["phi_PS_0"] * 1050.0
    csv_outputs = max(81, min(161, int(round(st["end_s"] / 0.015)) + 1))
    exo_outputs = 41 if is_movie else 1
    dk = c8_suite.make_viscoelastic_osc_deck(
        lx=200.0, ly=300.0, fv_nx=200, fv_ny=300,
        dt_tilde=0.0035, end_s=st["end_s"],
        csv_outputs=csv_outputs, exo_outputs=exo_outputs, exo_final_only=(not is_movie),
        threads=4, c8=c8_mod, ps_mg_ml=ps_equiv_mg_ml,
        speed_um_s=st["U_um_s"], border_um=20.0,
        seed=seed, flow_step_s=flow_step_s, nchan=1024, nuc_radius_um=2.2,
        ve_yield_um=5.6, ve_G_Pa=12.8,
        a_osc_um=a_osc_um, f_osc_hz=f_osc_hz,
        history_budget_mb=1536.0,
    )
    assert "h0_tilde = 0.37" in dk, "Expected h0_tilde = 0.37 placeholder in C8 deck"
    dk = dk.replace("h0_tilde = 0.37", f"h0_tilde = {st['h0_tilde']:.16g}\n    minimum_solvent_fraction = 0.02", 1)
    return dk


def make_tips_speed_deck(
    tips: Dict[str, float],
    st: Dict[str, float],
    *,
    a_osc_um: float,
    f_osc_hz: float,
    flow_step_s: float,
    is_movie: bool,
    seed: int = 2026102301,
) -> str:
    tips_mod = dict(tips)
    tips_mod["phi_solute_0"] = st["phi_solute_0"]
    tips_mod["h0_tilde"] = st["h0_tilde"]
    ps_equiv_mg_ml = st["phi_PS_0"] * 1050.0
    csv_outputs = max(81, min(161, int(round(st["end_s"] / 0.015)) + 1))
    exo_outputs = 41 if is_movie else 1
    dk = tips_suite.make_tips_viscoelastic_osc_deck(
        lx=200.0, ly=300.0, fv_nx=200, fv_ny=300,
        dt_tilde=0.0035, end_s=st["end_s"],
        csv_outputs=csv_outputs, exo_outputs=exo_outputs, exo_final_only=(not is_movie),
        tips=tips_mod, ps_mg_ml=ps_equiv_mg_ml,
        speed_um_s=st["U_um_s"], border_um=20.0,
        seed=seed, flow_step_s=flow_step_s, nchan=1024, nuc_radius_um=2.2,
        ve_yield_um=5.6, ve_G_Pa=10.5,
        a_osc_um=a_osc_um, f_osc_hz=f_osc_hz,
        history_budget_mb=1536.0,
    )
    if f"h0_tilde = {st['h0_tilde']}" not in dk and "h0_tilde = 0.3635" in dk:
        dk = dk.replace("h0_tilde = 0.3635", f"h0_tilde = {st['h0_tilde']:.16g}", 1)
    dk = dk.replace("minimum_height_fraction =", "minimum_solvent_fraction = 0.02\n    minimum_height_fraction =", 1)
    return dk


def make_blade_reservoir_ll_deck(
    *,
    ink_label: str,
    phi_sol_b: float,
    phi_ps_b: float,
    eta_pa_s: float,
    gamma_n_m: float,
    mol_vol_m3: float,
    sat_phi_ref: float,
    n_ps_fh: float,
    d_ratio: float,
    w_p_kt: float,
    temp_k: float,
    speed_um_s: float,
    gap_um: float = 50.0,
    dx_um: float = 0.40,
) -> str:
    """
    Direct 4th-order free-surface capillary lubrication pullout deck (blade_reservoir = true, no evaporation)
    to verify Landau-Levich scaling h_wet = 0.67 * g * Ca^(2/3) from first principles.
    """
    lx = 360.0
    nx = int(round(lx / dx_um))  # 900
    ny = 12
    ly = ny * dx_um              # 4.8 um periodic strip
    # Ensure blade pullout translates ~250 um across the 360 um strip:
    end_s = round(250.0 / speed_um_s, 5)
    csv_outputs = 26
    dt_csv = end_s / (csv_outputs - 1)
    p_res = -2.0 * gamma_n_m / (gap_um * 1e-6)

    fields = ["height_um", "PS", "top_C8", "bottom_PS", "bottom_thickness_um"]
    metrics = [
        "mass_error", "PS_mass_error", "solvent_error",
        "border_um", "flow_steps", "flow_rejected_steps",
    ]
    aux_v = "\n".join(f"  [{f}]\n    family = MONOMIAL\n    order = CONSTANT\n  []" for f in fields)
    aux_k = "\n".join(
        f"  [{f}]\n    type = CoatingFVAux\n    variable = {f}\n    model = coating\n    quantity = {f}\n    execute_on = 'initial timestep_end'\n  []"
        for f in fields
    )
    pps = "\n".join(
        f"  [{m}]\n    type = CoatingFVMetric\n    model = coating\n    quantity = {m}\n    execute_on = 'initial timestep_end'\n  []"
        for m in metrics
    )
    return f"""# Direct First-Principles 4th-Order Free-Surface Landau-Levich Blade-Reservoir Deck ({ink_label})
[Mesh]
  type = GeneratedMesh
  dim = 2
  nx = {nx}
  ny = {ny}
  xmax = {lx}
  ymax = {ly}
[]
[Problem]
  solve = false
  kernel_coverage_check = false
[]
[UserObjects]
  [coating]
    type = CoatingFV
    nx = {nx}
    ny = {ny}
    length_um = {lx}
    transverse_um = {ly}
    channels = 2
    internal_dt_tilde = 0.0020
    end_s = {end_s:.16g}
    phi0 = {phi_sol_b:.16g}
    phi_PS_0 = {phi_ps_b:.16g}
    h0_tilde = 0.37
    minimum_height_fraction = 0.0005294030451263156
    evaporation = 1e-9
    evaporation_gate_width_tilde = {1.0 / 3.24:.16g}
    speed_um_s = {speed_um_s:.16g}
    border_um = 20.0
    blade_reservoir = true
    reservoir_height_um = {gap_um:.16g}
    reservoir_offset_um = 50.0
    reservoir_pressure_Pa = {p_res:.16g}
    reservoir_initial_film_um = 0.05
    viscoelastic_meniscus = false
    explicit_stability_guard = true
    explicit_stability_limit = 1.6
    lambda_um = 3.24
    tau_s = 0.00607
    anisotropic = true
    crystal_generators = '1.05 0 0 0.95'
    orientations = '0 90'
    seed_radius_tilde = 0
    events_file = ''
    nucleation_model = cnt
    film_temperature_K = {temp_k:.16g}
    nucleation_reference_K = {temp_k:.16g}
    saturation_phi_ref = {sat_phi_ref:.16g}
    dissolution_enthalpy_J_mol = 0.0
    crystal_solution_gamma_J_m2 = 0.008
    molecular_volume_m3 = {mol_vol_m3:.16g}
    nucleation_contact_angle_deg = 45.0
    nucleation_prefactor_um2_s = 1.0
    attachment_activation_J_mol = 15000.0
    numerical_nucleus_radius_um = 2.0
    nucleation_random_seed = 2026102301
    growth_rate_multiplier = 1.0
    solute_diffusion_multiplier = 0.11
    match_growth_liquidus = true
    track_grain_lineage = false
    N_C8 = 1.0
    N_PS = {n_ps_fh:.16g}
    chi_C8_PS = 1.0
    chi_C8_CB = 1.15
    chi_PS_CB = 0.41
    nucleation_ideal_C8_reference = true
    kinetic_viscosity_coupling = false
    binary_limiter_reserves = true
    binary_BS_mobility = true
    binary_gradient_weighting = true
    polymer_mobility_ratio = {d_ratio:.16g}
    C8_PS_exchange_ratio = {d_ratio:.16g}
    continuous_grain_orientations = false
    thinfilm_flow = true
    shear_precursor_orientation = false
    liquid_viscosity_Pa_s = {eta_pa_s:.16g}
    liquid_surface_tension_N_m = {gamma_n_m:.16g}
    flow_step_s = 2e-5
    two_layer_partition = true
    surface_PS_preference = {w_p_kt:.16g}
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
  [exo]
    type = Exodus
    execute_on = 'initial timestep_end'
    time_step_interval = 5
  []
[]
"""


def build_all_jobs(c8: Dict[str, float], tips: Dict[str, float]) -> List[dict]:
    jobs: List[dict] = []

    # ── GROUP S5: Fast Direct 4th-Order Free-Surface Landau-Levich Runs First (6 runs, < 2 min each) ──
    for sys_tag, ink_lbl, prm in [
        ("c8_cb", "C8-BTBT : PS-192k / CB (40 C)", c8),
        ("tips_tol", "TIPS-Pentacene : PS-192k / Toluene (45 C)", tips),
    ]:
        temp_k = float(prm.get("T_ref_K", 313.15))
        for u_mm_s in [8, 15, 25]:
            u_um_s = float(u_mm_s * 1000)
            rel = f"S5_landau_levich_reservoir/s5_{sys_tag}_LL_g50_U{u_mm_s}mms"
            jobs.append({
                "rel_dir": rel,
                "tier": "fast",
                "meta": {
                    "group": "S5_landau_levich_reservoir",
                    "system": sys_tag,
                    "ink": ink_lbl,
                    "lx": 360.0, "ly": 4.8, "fv_nx": 900, "fv_ny": 12, "dx_um": 0.40,
                    "gap_um": 50.0,
                    "speed_um_s": u_um_s,
                    "speed_mm_s": float(u_mm_s),
                },
                "deck": make_blade_reservoir_ll_deck(
                    ink_label=ink_lbl,
                    phi_sol_b=prm["phi_solute_0"],
                    phi_ps_b=prm["phi_PS_0"],
                    eta_pa_s=prm["eta_Pa_s"],
                    gamma_n_m=prm["gamma_N_m"],
                    mol_vol_m3=prm["mol_vol_m3"],
                    sat_phi_ref=prm["sat_phi_ref"],
                    n_ps_fh=prm["N_PS_FH"],
                    d_ratio=prm["D_ratio_PS_over_solute"],
                    w_p_kt=prm["W_P_twolayer_kT"],
                    temp_k=temp_k,
                    speed_um_s=u_um_s,
                ),
            })

    # ── GROUP S1 & S2: C8-BTBT : PS-192k / CB (40 C) 10 Steady Speeds + 4 Stage-Oscillation Speeds (Exact 2:3 200 x 300 um) ──
    c8_speeds = [60, 100, 180, 240, 300, 600, 1000, 2000, 3500, 5000]
    c8_osc_speeds = {100, 180, 300, 600}
    c8_movie_steady = {100, 300, 1000, 3500}
    c8_movie_osc = {100}

    for u in c8_speeds:
        st = michels_speed_state(
            u_um_s=float(u),
            phi_sol_b=c8["phi_solute_0"],
            phi_ps_b=c8["phi_PS_0"],
            eta_solvent_pa_s=c8["eta_Pa_s"],
            gamma_n_m=c8["gamma_N_m"],
            qe_um2_s=QE_CB_UM2_S,
            evap_coeff=c8["evap_coeff"],
        )
        # Identical flow_step_s = 0.0025 on all paired speeds (100..600) and fast runs; 0.0040 at slow steady U = 60
        fdt = 0.0040 if u == 60 else 0.0025
        is_mov = u in c8_movie_steady
        jobs.append({
            "rel_dir": f"S1_c8_steady_speeds/s1_c8_200x300_U{u:04d}_steady",
            "tier": "heavy" if u <= 180 else "medium",
            "meta": {
                "group": "S1_c8_steady_speeds",
                "system": "c8_cb",
                "ink": "C8-BTBT : PS-192k / Chlorobenzene (40 C, 10:3 mg/mL)",
                "lx": 200.0, "ly": 300.0, "area_mm2": 0.06, "aspect_ratio": "2:3",
                "fv_nx": 200, "fv_ny": 300, "dx_um": 1.0,
                "PS_bulk_mg_mL": 3.0, "solute_bulk_mg_mL": 10.0,
                "A_osc_um": 0.0, "f_osc_Hz": 0.0, "flow_step_s": fdt,
                "movie_frames": 41 if is_mov else 1,
                **st,
            },
            "deck": make_c8_speed_deck(c8, st, a_osc_um=0.0, f_osc_hz=0.0, flow_step_s=fdt, is_movie=is_mov),
        })
        if u in c8_osc_speeds:
            is_omov = u in c8_movie_osc
            jobs.append({
                "rel_dir": f"S2_c8_osc_speeds/s2_c8_200x300_U{u:04d}_osc_A14_f80Hz",
                "tier": "heavy" if u <= 180 else "medium",
                "meta": {
                    "group": "S2_c8_osc_speeds",
                    "system": "c8_cb",
                    "ink": "C8-BTBT : PS-192k / Chlorobenzene (40 C, 10:3 mg/mL)",
                    "lx": 200.0, "ly": 300.0, "area_mm2": 0.06, "aspect_ratio": "2:3",
                    "fv_nx": 200, "fv_ny": 300, "dx_um": 1.0,
                    "PS_bulk_mg_mL": 3.0, "solute_bulk_mg_mL": 10.0,
                    "A_osc_um": 14.0, "f_osc_Hz": 80.0, "flow_step_s": fdt,
                    "movie_frames": 41 if is_omov else 1,
                    **st,
                },
                "deck": make_c8_speed_deck(c8, st, a_osc_um=14.0, f_osc_hz=80.0, flow_step_s=fdt, is_movie=is_omov),
            })

    # ── GROUP S3 & S4: TIPS-Pentacene : PS-192k / Toluene (45 C) 10 Steady Speeds + 4 Stage-Oscillation Speeds (Exact 2:3 200 x 300 um) ──
    tips_speeds = [60, 100, 180, 260, 320, 600, 1000, 2000, 3500, 5000]
    tips_osc_speeds = {100, 180, 320, 600}
    tips_movie_steady = {100, 320, 1000, 3500}
    tips_movie_osc = {100}

    for u in tips_speeds:
        st = michels_speed_state(
            u_um_s=float(u),
            phi_sol_b=tips["phi_solute_0"],
            phi_ps_b=tips["phi_PS_0"],
            eta_solvent_pa_s=tips["eta_Pa_s"],
            gamma_n_m=tips["gamma_N_m"],
            qe_um2_s=QE_TOL_UM2_S,
            evap_coeff=tips["evap_coeff"],
        )
        fdt = 0.0040 if u == 60 else 0.0025
        is_mov = u in tips_movie_steady
        jobs.append({
            "rel_dir": f"S3_tips_steady_speeds/s3_tips_200x300_U{u:04d}_steady",
            "tier": "heavy" if u <= 180 else "medium",
            "meta": {
                "group": "S3_tips_steady_speeds",
                "system": "tips_tol",
                "ink": "TIPS-Pentacene : PS-192k / Toluene (45 C, 10:3 mg/mL)",
                "lx": 200.0, "ly": 300.0, "area_mm2": 0.06, "aspect_ratio": "2:3",
                "fv_nx": 200, "fv_ny": 300, "dx_um": 1.0,
                "PS_bulk_mg_mL": 3.0, "solute_bulk_mg_mL": 10.0,
                "A_osc_um": 0.0, "f_osc_Hz": 0.0, "flow_step_s": fdt,
                "movie_frames": 41 if is_mov else 1,
                **st,
            },
            "deck": make_tips_speed_deck(tips, st, a_osc_um=0.0, f_osc_hz=0.0, flow_step_s=fdt, is_movie=is_mov),
        })
        if u in tips_osc_speeds:
            is_omov = u in tips_movie_osc
            jobs.append({
                "rel_dir": f"S4_tips_osc_speeds/s4_tips_200x300_U{u:04d}_osc_A16_f80Hz",
                "tier": "heavy" if u <= 180 else "medium",
                "meta": {
                    "group": "S4_tips_osc_speeds",
                    "system": "tips_tol",
                    "ink": "TIPS-Pentacene : PS-192k / Toluene (45 C, 10:3 mg/mL)",
                    "lx": 200.0, "ly": 300.0, "area_mm2": 0.06, "aspect_ratio": "2:3",
                    "fv_nx": 200, "fv_ny": 300, "dx_um": 1.0,
                    "PS_bulk_mg_mL": 3.0, "solute_bulk_mg_mL": 10.0,
                    "A_osc_um": 16.0, "f_osc_Hz": 80.0, "flow_step_s": fdt,
                    "movie_frames": 41 if is_omov else 1,
                    **st,
                },
                "deck": make_tips_speed_deck(tips, st, a_osc_um=16.0, f_osc_hz=80.0, flow_step_s=fdt, is_movie=is_omov),
            })

    return jobs


def preflight_check_inputs(jobs: List[dict]) -> None:
    """Run `coating-opt --check-input` on all generated decks before starting heavy compute."""
    env = os.environ.copy()
    env["LD_LIBRARY_PATH"] = (
        f"{tips_suite.CLEAN_ELF_DIR}:{APP_DIR / 'lib'}:{APP_DIR / 'test/lib'}:{MOOSE_ROOT / 'env/lib'}:"
        + env.get("LD_LIBRARY_PATH", "")
    )
    env["OMP_NUM_THREADS"] = "1"
    tips_suite.heal_elf_pagecache(env)

    tmp_root = Path("/tmp/preflight_speed_suite")
    if tmp_root.exists():
        shutil.rmtree(tmp_root)
    tmp_root.mkdir(parents=True, exist_ok=True)

    for jb in jobs:
        d = tmp_root / jb["rel_dir"].replace("/", "__")
        d.mkdir(parents=True, exist_ok=True)
        (d / "case.i").write_text(jb["deck"].replace("__FV_THREADS__", "4"), encoding="utf-8")
        proc = subprocess.run(
            ["taskset", "-c", "16-19", str(OSC_BIN), "-i", "case.i", "--check-input"],
            cwd=d, env=env, capture_output=True, text=True,
        )
        if proc.returncode != 0:
            raise RuntimeError(f"--check-input FAILED on {jb['rel_dir']}:\n{proc.stdout}\n{proc.stderr}")
    shutil.rmtree(tmp_root, ignore_errors=True)
    print(f"[PREFLIGHT] All {len(jobs)} MOOSE input decks passed --check-input cleanly!", flush=True)


def execute_job(job: dict, cpuset: str, nthreads: int, bin_sha: str) -> dict:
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

    tips_suite.CLEAN_ELF_DIR.mkdir(parents=True, exist_ok=True)
    env = os.environ.copy()
    env["LD_LIBRARY_PATH"] = (
        f"{tips_suite.CLEAN_ELF_DIR}:{APP_DIR / 'lib'}:{APP_DIR / 'test/lib'}:{MOOSE_ROOT / 'env/lib'}:"
        + env.get("LD_LIBRARY_PATH", "")
    )
    env["OMP_NUM_THREADS"] = str(nthreads)
    env["OPENBLAS_NUM_THREADS"] = "1"
    env["GOTO_NUM_THREADS"] = "1"

    print(f"[START] {job['rel_dir']} on cpus={cpuset} (threads={nthreads})", flush=True)
    t0 = time.time()
    rc = -1
    for attempt in range(1, 30):
        tips_suite.heal_elf_pagecache(env)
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
        mode = "a" if attempt > 1 else "w"
        with open(run_dir / "run.log", mode, encoding="utf-8") as lf:
            if attempt > 1:
                lf.write(f"\n=== RETRY ATTEMPT {attempt} (recover={can_recover}) ===\n")
                lf.flush()
            proc = subprocess.run(cmd, cwd=run_dir, env=env, stdout=lf, stderr=subprocess.STDOUT)
            rc = proc.returncode
        if rc == 0 and (run_dir / "result.e").exists() and (run_dir / "result.csv").exists():
            break
        print(f"[RETRY] {job['rel_dir']} attempt {attempt} exited with rc={rc}", flush=True)
        time.sleep(1.0)

    wall = round(time.time() - t0, 2)
    if rc != 0 or not (run_dir / "result.e").exists():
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
        "coverage": round(float(last.get("coverage", 0.0)), 5),
        "insertions": int(float(last.get("insertions", 0.0))),
        "mass_error": float(last["mass_error"]),
        "PS_mass_error": float(last["PS_mass_error"]),
        "solvent_error": float(last["solvent_error"]),
        "flow_rejected_steps": int(float(last["flow_rejected_steps"])),
    }
    comp_file.write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(
        f"[DONE]  {job['rel_dir']:54s} | wall={wall:7.1f}s | cov={100*summary['coverage']:5.1f}% | "
        f"ins={summary['insertions']:4d} | err={summary['mass_error']:.2e}",
        flush=True,
    )
    return summary


def main() -> None:
    pre_audit = tips_suite.audit_sealed_moose()
    print("PRE-RUN SEALED MOOSE AUDIT:", json.dumps(pre_audit), flush=True)
    c8 = c8_suite.load_c8_md_parameters()
    tips = tips_suite.load_tips_md_parameters()
    jobs = build_all_jobs(c8, tips)
    print(f"Total Speed-Thickness-Morphology-Ripple production jobs scheduled: {len(jobs)}", flush=True)

    if "--check-only" in sys.argv:
        preflight_check_inputs(jobs)
        return

    preflight_check_inputs(jobs)
    bin_sha = tips_suite.combined_osc_sha256()

    # Schedule fast blade_reservoir jobs + longer low-U jobs first so there is zero long-tail straggler!
    fast_q: queue.Queue = queue.Queue()
    heavy_q: queue.Queue = queue.Queue()
    med_q: queue.Queue = queue.Queue()
    for j in jobs:
        if j["tier"] == "fast":
            fast_q.put(j)
        elif j["tier"] == "heavy":
            heavy_q.put(j)
        else:
            med_q.put(j)

    def worker_loop(slot_name: str, cpuset: str, nthreads: int, q_order: List[queue.Queue]) -> List[dict]:
        out: List[dict] = []
        while True:
            job = None
            for q in q_order:
                try:
                    job = q.get_nowait()
                    break
                except queue.Empty:
                    continue
            if job is None:
                break
            out.append(execute_job(job, cpuset, nthreads, bin_sha))
        return out

    t_suite = time.time()
    slots = [
        ("E0", "16-19", 4, [fast_q, heavy_q, med_q]),
        ("E1", "20-23", 4, [fast_q, heavy_q, med_q]),
        ("E2", "24-27", 4, [fast_q, heavy_q, med_q]),
        ("E3", "28-31", 4, [fast_q, med_q, heavy_q]),
    ]
    results: List[dict] = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=len(slots)) as ex:
        futs = [ex.submit(worker_loop, *s) for s in slots]
        for f in concurrent.futures.as_completed(futs):
            results.extend(f.result())

    post_audit = tips_suite.audit_sealed_moose()
    assert pre_audit["sealed_binary_sha256"] == post_audit["sealed_binary_sha256"], "Sealed binary hash mismatch!"
    assert post_audit["moose_repo_git_clean"], "Sealed MOOSE repo not clean!"

    manifest = {
        "suite": "speed_thickness_and_ripple_regimes",
        "total_wall_s": round(time.time() - t_suite, 2),
        "michels_model_constants": {
            "R_men_um": R_MEN_UM,
            "Qe_CB_um2_s": QE_CB_UM2_S,
            "Qe_TOL_um2_s": QE_TOL_UM2_S,
            "U_ev_um_s": U_EV_UM_S,
            "phi_ev_mult": PHI_EV_MULT,
            "reference_doi": "10.1038/s41563-020-0760-2",
        },
        "c8_md_parameters": c8,
        "tips_md_parameters": tips,
        "pre_audit": pre_audit,
        "post_audit": post_audit,
        "completed_runs": sorted(results, key=lambda x: x["case"]),
    }
    (HERE / "production_runs_manifest.json").write_text(json.dumps(manifest, indent=2), encoding="utf-8")
    print(f"ALL {len(results)} SPEED-THICKNESS-RIPPLE PRODUCTION RUNS COMPLETED CLEANLY in {manifest['total_wall_s']}s!", flush=True)


if __name__ == "__main__":
    main()
