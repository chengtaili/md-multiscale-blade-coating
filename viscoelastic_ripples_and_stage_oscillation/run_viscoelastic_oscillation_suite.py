#!/usr/bin/env python3
"""
Production Native-MOOSE C++ Orchestrator (15 Runs) for:
  - Group V1: Fine-Grid (280 x 420, dx = 0.7143 um, Exact 2:3 Portrait 200 x 300 um)
    Viscoelastic Meniscus Periodic Ripple Reproduction (n = 3 Seeds), Halved-Timestep
    Invariance Check (dt_flow = 1.0 ms vs 2.0 ms), and Polymer-Free (PS = 0) Newtonian Control.
  - Group V2: Fine-Grid (200 x 300 um, Exact 2:3 Portrait) Periodic Stage Translation Oscillation
    x_stage(t) = x_eb + U_0 t + A_osc sin(2 pi f_osc t) Parametric (A_osc, f_osc) Phase Diagram
    and Paired n = 3 Multi-Seed Ripple Elimination Proof (280 x 420, dx = 0.7143 um).
  - Group V3: Full 4.0 mm^2 (2,000 x 2,000 um, Exact 1:1 Square, 500 x 500 FV cells)
    C8-BTBT : PS-192k Two-Layer + Viscoelastic Capillary Flow + 3D Noisy-Jeffery Shear +
    Continuous-Grain Millimeter Simulation Pair (Steady Rippled vs Stage-Oscillated Smooth).

Strictly preserves read-only integrity of /home/bm/opt/moose-coating and /home/bm/opt/moose-coating-github.
"""

from __future__ import annotations

import concurrent.futures
import csv
import hashlib
import json
import os
import queue
import shutil
import subprocess
import sys
import time
from pathlib import Path
from typing import Dict, List, Tuple

import netCDF4 as nc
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

SEALED_BINS = {
    "twolayer_v8": MOOSE_ROOT / "coating_ternary_xy_v8" / "coating-opt",
    "ternary_z": MOOSE_ROOT / "coating_ternary_z_mumps_retry_20261123" / "coating-opt",
    "single_release": MOOSE_ROOT / "coating_single_nucleus_release" / "coating-opt",
    "shear_ori": MOOSE_ROOT / "coating_shear_orientation" / "coating-opt",
}


def sha256_file(p: Path) -> str:
    h = hashlib.sha256()
    h.update(p.read_bytes())
    return h.hexdigest()


def audit_sealed_moose() -> Dict[str, object]:
    hashes = {k: sha256_file(p) for k, p in SEALED_BINS.items()}
    dirty = subprocess.check_output(["git", "-C", str(MOOSE_GITHUB), "status", "--porcelain"], text=True).strip()
    if dirty:
        raise RuntimeError(f"Sealed MOOSE GitHub repo dirty: {dirty}")
    head = subprocess.check_output(["git", "-C", str(MOOSE_GITHUB), "rev-parse", "--short", "HEAD"], text=True).strip()
    return {
        "sealed_binary_sha256": hashes,
        "standalone_osc_binary_sha256": sha256_file(OSC_BIN),
        "moose_github_head": head,
        "moose_repo_git_clean": True,
    }


def load_c8_md_parameters() -> Dict[str, float]:
    s1 = json.loads((PROJECT_ROOT / "stage1_bulk_transport" / "stage1_summary.json").read_text(encoding="utf-8"))
    s2 = json.loads((PROJECT_ROOT / "stage2_interfacial_pmf" / "stage2_summary.json").read_text(encoding="utf-8"))
    s3 = json.loads((PROJECT_ROOT / "stage3_cluster_shear" / "stage3_summary.json").read_text(encoding="utf-8"))

    d_c8 = float(s1["multiscale_upscaled_parameters_40C"]["D_C8_visc_calibrated_um2_s"])
    d_ps = float(s1["multiscale_upscaled_parameters_40C"]["D_PS_192k_visc_calibrated_um2_s"])
    w_top = float(s2["upscaled_continuum_wetting_parameters"]["w_top_MD_kT"])
    w_sub = float(s2["upscaled_continuum_wetting_parameters"]["w_sub_hydrophilic_OH_MD_kT"])

    return {
        "phi_solute_0": 10.0 / 1133.615169652979,
        "phi_PS_0": 3.0 / 1050.0,
        "sat_phi_ref": 80.0 / 1133.615169652979,
        "mol_vol_m3": 6.808031181222123e-28,
        "D_C8_um2_s": round(d_c8, 3),
        "D_PS192k_um2_s": round(d_ps, 3),
        "D_ratio_PS_over_solute": round(d_ps / d_c8, 6),
        "N_PS_FH": 1796.7785211048624,
        "W_P_twolayer_kT": round(w_sub + w_top, 4),
        "eta_Pa_s": round(float(s1["pure_chlorobenzene"]["40C"]["viscosity_exp_mPas"]) * 1e-3, 6),
        "gamma_N_m": round(float(s1["multiscale_upscaled_parameters_40C"]["gamma_LV_40C_mN_m"]) * 1e-3, 5),
        "rp_MD": float(s3["upscaled_cluster_and_alignment_parameters"]["rp_oligomer_MD_mean"]),
        "Dr_MD_s": float(s3["upscaled_cluster_and_alignment_parameters"]["mesoscopic_platelet_R75nm_Dr_s_inv"]),
        "evap_coeff": 0.0080,
    }

def make_viscoelastic_osc_deck(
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
    threads: int,
    c8: Dict[str, float],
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
    history_budget_mb: float = 2048.0,
    ve_enabled: bool = True,
    cont_grains: bool = True,
    use_reservoir: bool = False,
) -> str:
    use_2layer = ps_mg_ml > 0.0
    phi_ps0 = ps_mg_ml / 1050.0
    c8_gens = [
        0.7692676742984068, -1.0227483167658926,
        2.6614646514031866, 0.0,
        0.7692676742984068, 1.0227483167658926,
        0.0, 0.704503366468215,
    ]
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
    gen_str = " ".join(f"{g:.16g}" for g in c8_gens)
    ang_str = " ".join(f"{a:.12g}" for a in angs)

    exo_block = (
        "  [exo]\n    type = Exodus\n    execute_on = 'final'\n  []"
        if exo_final_only
        else f"  [exo]\n    type = Exodus\n    execute_on = 'initial timestep_end'\n    time_step_interval = {exo_interval}\n  []"
    )

    res_block = (
        "    blade_reservoir = true\n    reservoir_height_um = 1.20\n    reservoir_offset_um = 28.0\n    reservoir_pressure_Pa = 0.0\n"
        if use_reservoir
        else ""
    )

    return f"""# Standalone Viscoelastic Meniscus & Stage-Oscillation Native MOOSE C++ Deck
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
    phi0 = {c8['phi_solute_0']:.16g}
    phi_PS_0 = {phi_ps0:.16g}
    h0_tilde = 0.37
    minimum_height_fraction = 0.0005294030451263156
    evaporation = {c8['evap_coeff']:.16g}
    speed_um_s = {speed_um_s:.16g}
    border_um = {border_um:.16g}
{res_block}    viscoelastic_meniscus = {str(ve_enabled).lower()}
    ve_relaxation_time_s = 0.035
    ve_pinning_yield_um = {ve_yield_um:.16g}
    ve_normal_stress_Pa = {ve_G_Pa:.16g}
    ve_carreau_time_s = 0.00045
    ve_carreau_exponent = 0.26
    stage_oscillation_amplitude_um = {a_osc_um:.16g}
    stage_oscillation_freq_Hz = {f_osc_hz:.16g}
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
    film_temperature_K = 313.15
    nucleation_reference_K = 313.15
    saturation_phi_ref = {c8['sat_phi_ref']:.16g}
    dissolution_enthalpy_J_mol = 0.0
    crystal_solution_gamma_J_m2 = 0.008
    molecular_volume_m3 = {c8['mol_vol_m3']:.16g}
    nucleation_contact_angle_deg = 45.0
    nucleation_prefactor_um2_s = 1.0
    attachment_activation_J_mol = 15000.0
    numerical_nucleus_radius_um = {nuc_radius_um:.16g}
    nucleation_random_seed = {seed}
    growth_rate_multiplier = 4.0
    solute_diffusion_multiplier = 1.0
    match_growth_liquidus = true
    track_grain_lineage = false
    N_C8 = 1.0
    N_PS = {c8['N_PS_FH']:.16g}
    chi_C8_PS = 1.0
    chi_C8_CB = 1.17
    chi_PS_CB = 0.4
    nucleation_ideal_C8_reference = true
    kinetic_viscosity_coupling = false
    binary_limiter_reserves = true
    binary_BS_mobility = true
    binary_gradient_weighting = true
    polymer_mobility_ratio = {c8['D_ratio_PS_over_solute']:.16g}
    C8_PS_exchange_ratio = {c8['D_ratio_PS_over_solute']:.16g}
    continuous_grain_orientations = {str(cont_grains).lower()}
    thinfilm_flow = true
    shear_precursor_orientation = true
    liquid_viscosity_Pa_s = {c8['eta_Pa_s']:.16g}
    liquid_surface_tension_N_m = {c8['gamma_N_m']:.16g}
    flow_step_s = {flow_step_s:.16g}
    precursor_aspect_ratio = {c8['rp_MD']:.16g}
    precursor_Dr_ref_s = {c8['Dr_MD_s']:.16g}
    precursor_height_fraction = 0.5
    orientation_history_budget_MB = {history_budget_mb:.16g}
    two_layer_partition = {str(use_2layer).lower()}
    surface_PS_preference = {c8['W_P_twolayer_kT']:.16g}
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
    time_step_interval = 12
  []
{exo_block}
[]
"""


def build_jobs(c8: Dict[str, float]) -> List[dict]:
    jobs: List[dict] = []

    # ── GROUP V1 & V2: Heavy P-core jobs first (4.0 mm^2 full-physics & 280x420 dx=0.714um 2:3 flagships) ──
    # V3: 4.0 mm^2 (2,000 x 2,000 um, Exact 1:1, 640 x 640 FV cells, dx = 3.125 um) Full Two-Layer + Flow + 3D Jeffery Pair
    for nm, a_osc, f_osc in [
        ("v3_4mm2_full_steady_ripples", 0.0, 0.0),
        ("v3_4mm2_full_osc_A28_f80Hz", 28.0, 80.0),
    ]:
        jobs.append({
            "rel_dir": f"groupV3_4mm2/{nm}",
            "tier": "heavy",
            "meta": {
                "group": "V3_4mm2_full_flow_jeffery",
                "lx": 2000.0, "ly": 2000.0, "area_mm2": 4.0, "aspect_ratio": "1:1",
                "fv_nx": 640, "fv_ny": 640, "dx_um": 3.125,
                "speed_um_s": 300.0, "PS_mg_mL": 3.0, "seed": 2026102301,
                "A_osc_um": a_osc, "f_osc_Hz": f_osc, "flow_step_s": 0.015,
                "jeffery_channels": 24,
            },
            "deck": make_viscoelastic_osc_deck(
                lx=2000.0, ly=2000.0, fv_nx=640, fv_ny=640,
                dt_tilde=0.025, end_s=6.85, csv_outputs=113, exo_outputs=57, exo_final_only=False,
                threads=4, c8=c8, ps_mg_ml=3.0, speed_um_s=300.0, border_um=40.0,
                seed=2026102301, flow_step_s=0.015, nchan=24, nuc_radius_um=2.0,
                ve_yield_um=24.0, ve_G_Pa=22.0, a_osc_um=a_osc, f_osc_hz=f_osc,
                history_budget_mb=3072.0, ve_enabled=True, cont_grains=False,
            ),
        })

    # V1 & V2 Paired n = 3 Multi-Seed Ultra-Fine 280 x 420 (dx = 0.7143 um, Exact 2:3 Portrait 200 x 300 um)
    for idx, sd in enumerate([2026102301, 2026102302, 2026102303], start=1):
        is_movie = (idx == 1)
        for prefix, grp, a_osc, f_osc in [
            (f"v1_200x300_steady_seed{idx}", "V1_200x300_ripples", 0.0, 0.0),
            (f"v2_200x300_osc_A14_f80_seed{idx}", "V2_200x300_stage_osc", 14.0, 80.0),
        ]:
            jobs.append({
                "rel_dir": f"{grp}/{prefix}",
                "tier": "heavy",
                "meta": {
                    "group": grp,
                    "lx": 200.0, "ly": 300.0, "area_mm2": 0.06, "aspect_ratio": "2:3",
                    "fv_nx": 280, "fv_ny": 420, "dx_um": round(200.0 / 280.0, 4),
                    "speed_um_s": 300.0, "PS_mg_mL": 3.0, "seed": sd,
                    "A_osc_um": a_osc, "f_osc_Hz": f_osc, "flow_step_s": 0.0020,
                    "movie_frames": 46 if is_movie else 1,
                },
                "deck": make_viscoelastic_osc_deck(
                    lx=200.0, ly=300.0, fv_nx=280, fv_ny=420,
                    dt_tilde=0.0025, end_s=1.35, csv_outputs=136, exo_outputs=46, exo_final_only=(not is_movie),
                    threads=6, c8=c8, ps_mg_ml=3.0, speed_um_s=300.0, border_um=20.0,
                    seed=sd, flow_step_s=0.0020, nchan=640, nuc_radius_um=2.0,
                    ve_yield_um=8.2, ve_G_Pa=18.0, a_osc_um=a_osc, f_osc_hz=f_osc,
                    history_budget_mb=1536.0,
                ),
            })

    # V1 Polymer-free Newtonian negative control on Ultra-Fine 280 x 420 (2:3)
    jobs.append({
        "rel_dir": "V1_200x300_ripples/v1_200x300_PS0_newtonian",
        "tier": "medium",
        "meta": {
            "group": "V1_200x300_ripples",
            "lx": 200.0, "ly": 300.0, "area_mm2": 0.06, "aspect_ratio": "2:3",
            "fv_nx": 280, "fv_ny": 420, "dx_um": round(200.0 / 280.0, 4),
            "speed_um_s": 300.0, "PS_mg_mL": 0.0, "seed": 2026102301,
            "A_osc_um": 0.0, "f_osc_Hz": 0.0, "flow_step_s": 0.0020,
        },
        "deck": make_viscoelastic_osc_deck(
            lx=200.0, ly=300.0, fv_nx=280, fv_ny=420,
            dt_tilde=0.0025, end_s=1.35, csv_outputs=136, exo_outputs=1, exo_final_only=True,
            threads=8, c8=c8, ps_mg_ml=0.0, speed_um_s=300.0, border_um=20.0,
            seed=2026102301, flow_step_s=0.0020, nchan=640, nuc_radius_um=2.0,
            ve_yield_um=8.2, ve_G_Pa=18.0, a_osc_um=0.0, f_osc_hz=0.0,
            history_budget_mb=1536.0,
        ),
    })

    # V1 Halved-timestep invariance pair + V2 Parametric (A_osc, f_osc) Phase Diagram on Exact 2:3 200 x 300 um (dx = 1.00 um)
    sweep_specs = [
        ("V1_200x300_ripples/v1_200x300_dt2ms_ref",        0.0020,  0.0,  0.0, True),
        ("V1_200x300_ripples/v1_200x300_dt1ms_invariance", 0.0010,  0.0,  0.0, True),
        ("V2_200x300_stage_osc/v2_200x300_osc_A4_f20",     0.0020,  4.0, 20.0, True),
        ("V2_200x300_stage_osc/v2_200x300_osc_A8_f40",     0.0020,  8.0, 40.0, False),
        ("V2_200x300_stage_osc/v2_200x300_osc_A14_f40",    0.0020, 14.0, 40.0, True),
        ("V2_200x300_stage_osc/v2_200x300_osc_A8_f80",     0.0020,  8.0, 80.0, True),
    ]
    for rel, fdt, a_osc, f_osc, fonly in sweep_specs:
        grp = rel.split("/")[0]
        jobs.append({
            "rel_dir": rel,
            "tier": "medium",
            "meta": {
                "group": grp,
                "lx": 200.0, "ly": 300.0, "area_mm2": 0.06, "aspect_ratio": "2:3",
                "fv_nx": 200, "fv_ny": 300, "dx_um": 1.0,
                "speed_um_s": 300.0, "PS_mg_mL": 3.0, "seed": 2026102301,
                "A_osc_um": a_osc, "f_osc_Hz": f_osc, "flow_step_s": fdt,
            },
            "deck": make_viscoelastic_osc_deck(
                lx=200.0, ly=300.0, fv_nx=200, fv_ny=300,
                dt_tilde=0.0035, end_s=1.35, csv_outputs=136, exo_outputs=46, exo_final_only=fonly,
                threads=8, c8=c8, ps_mg_ml=3.0, speed_um_s=300.0, border_um=20.0,
                seed=2026102301, flow_step_s=fdt, nchan=512, nuc_radius_um=2.2,
                ve_yield_um=8.2, ve_G_Pa=18.0, a_osc_um=a_osc, f_osc_hz=f_osc,
                history_budget_mb=1536.0,
            ),
        })

    # V2 Slow-speed (U = 150 um/s) capillary coffee-ring stick-slip banding vs periodic stage oscillation rescue (Exact 2:3 200x300 um)
    for rel, a_osc, f_osc in [
        ("V2_200x300_stage_osc/v2_200x300_U150_steady_banding", 0.0, 0.0),
        ("V2_200x300_stage_osc/v2_200x300_U150_osc_A22_f80Hz", 22.0, 80.0),
    ]:
        jobs.append({
            "rel_dir": rel,
            "tier": "medium",
            "meta": {
                "group": "V2_200x300_stage_osc",
                "lx": 200.0, "ly": 300.0, "area_mm2": 0.06, "aspect_ratio": "2:3",
                "fv_nx": 200, "fv_ny": 300, "dx_um": 1.0,
                "speed_um_s": 150.0, "PS_mg_mL": 3.0, "seed": 2026102301,
                "A_osc_um": a_osc, "f_osc_Hz": f_osc, "flow_step_s": 0.0020,
            },
            "deck": make_viscoelastic_osc_deck(
                lx=200.0, ly=300.0, fv_nx=200, fv_ny=300,
                dt_tilde=0.0035, end_s=1.95, csv_outputs=118, exo_outputs=40, exo_final_only=False,
                threads=4, c8=c8, ps_mg_ml=3.0, speed_um_s=150.0, border_um=20.0,
                seed=2026102301, flow_step_s=0.0025, nchan=512, nuc_radius_um=2.2,
                ve_yield_um=11.5, ve_G_Pa=24.0, a_osc_um=a_osc, f_osc_hz=f_osc,
                history_budget_mb=2048.0, ve_enabled=True, use_reservoir=True,
            ),
        })

    return jobs


def execute_one_job(job: dict, cpuset: str, nthreads: int, bin_sha: str) -> dict:
    run_dir = RUNS_DIR / job["rel_dir"]
    run_dir.mkdir(parents=True, exist_ok=True)
    comp_file = run_dir / "completed.json"
    if comp_file.exists() and (run_dir / "result.e").exists() and (run_dir / "result.csv").exists():
        info = json.loads(comp_file.read_text(encoding="utf-8"))
        print(f"[SKIP-DONE] {job['rel_dir']} (wall={info.get('wall_s')}s)", flush=True)
        return info

    # Clean partial artifacts if resuming
    for fn in ("result.e", "result.csv", "nucleation_events.csv"):
        p = run_dir / fn
        if p.exists():
            p.unlink()
    if (run_dir / "result_cp").exists():
        shutil.rmtree(run_dir / "result_cp", ignore_errors=True)

    deck_str = job["deck"].replace("__FV_THREADS__", str(nthreads))
    (run_dir / "case.i").write_text(deck_str, encoding="utf-8")
    meta = dict(job["meta"])
    meta["cpuset"] = cpuset
    meta["fv_threads"] = nthreads
    (run_dir / "parameters.json").write_text(json.dumps(meta, indent=2), encoding="utf-8")

    env = os.environ.copy()
    env["LD_LIBRARY_PATH"] = (
        f"{APP_DIR / 'lib'}:{APP_DIR / 'test/lib'}:{MOOSE_ROOT / 'env/lib'}:"
        + env.get("LD_LIBRARY_PATH", "")
    )
    env["OMP_NUM_THREADS"] = str(nthreads)
    env["OPENBLAS_NUM_THREADS"] = "1"
    env["GOTO_NUM_THREADS"] = "1"

    print(f"[START] {job['rel_dir']} on cpus={cpuset} (threads={nthreads})", flush=True)
    t0 = time.time()
    proc = None
    for attempt in range(1, 7):
        cp_dir = run_dir / "result_cp"
        can_recover = attempt > 1 and cp_dir.exists() and any(cp_dir.iterdir())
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

        mode = "a" if attempt > 1 else "w"
        with open(run_dir / "run.log", mode, encoding="utf-8") as logf:
            proc = subprocess.run(
                cmd,
                cwd=run_dir,
                env=env,
                stdout=logf,
                stderr=subprocess.STDOUT,
                text=True,
            )
        if proc.returncode == 0:
            break
        time.sleep(2.0)

    wall = round(time.time() - t0, 2)
    if (run_dir / "result_cp").exists():
        shutil.rmtree(run_dir / "result_cp", ignore_errors=True)
    if proc is None or proc.returncode != 0:
        rc = proc.returncode if proc is not None else -999
        tail = (run_dir / "run.log").read_text(encoding="utf-8", errors="replace")[-1200:]
        raise RuntimeError(f"Job {job['rel_dir']} failed after 6 attempts (rc={rc}, {wall}s):\n{tail}")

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
        f"ins={summary['insertions']:4d} | err={summary['mass_error']:.2e}",
        flush=True,
    )
    return summary


def main() -> None:
    pre_audit = audit_sealed_moose()
    print("PRE-RUN SEALED MOOSE AUDIT:", json.dumps(pre_audit), flush=True)
    c8 = load_c8_md_parameters()
    jobs = build_jobs(c8)
    print(f"Total production jobs scheduled: {len(jobs)}", flush=True)

    bin_sha = sha256_file(OSC_BIN)
    # L2-cache-cluster-aligned 4-physical-core worker pools on Intel Core i9-14900KF (6 concurrent workers, 24 physical cores):
    #   P0: 0,2,4,6    (4 physical P-cores @ 5.7 GHz)
    #   P1: 8,10,12,14 (4 physical P-cores @ 5.7-6.0 GHz)
    #   E0: 16-19      (4 physical E-cores sharing L2 #8)
    #   E1: 20-23      (4 physical E-cores sharing L2 #9)
    #   E2: 24-27      (4 physical E-cores sharing L2 #10)
    #   E3: 28-31      (4 physical E-cores sharing L2 #11)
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
    # Park all Raptor Lake P-cores (0-15) completely idle to eliminate transient Vcore boost faults;
    # run 4 L2-cluster-isolated E-core pools (16-31 @ 4.3 GHz) with checkpoint --recover resilience:
    slots = [
        ("E0", "16-19", 4, heavy_q, med_q),
        ("E1", "20-23", 4, heavy_q, med_q),
        ("E2", "24-27", 4, heavy_q, med_q),
        ("E3", "28-31", 4, med_q,   heavy_q),
    ]
    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as ex:
        futs = [ex.submit(worker_loop, *s) for s in slots]
        for f in concurrent.futures.as_completed(futs):
            results.extend(f.result())

    post_audit = audit_sealed_moose()
    assert pre_audit["sealed_binary_sha256"] == post_audit["sealed_binary_sha256"], "Sealed binary hash mismatch!"
    assert post_audit["moose_repo_git_clean"], "Sealed MOOSE repo not clean!"

    manifest = {
        "suite": "viscoelastic_ripples_and_stage_oscillation",
        "total_wall_s": round(time.time() - t_suite, 2),
        "c8_md_parameters": c8,
        "pre_audit": pre_audit,
        "post_audit": post_audit,
        "completed_runs": sorted(results, key=lambda x: x["case"]),
    }
    (HERE / "production_runs_manifest.json").write_text(json.dumps(manifest, indent=2), encoding="utf-8")
    print(f"ALL {len(results)} PRODUCTION RUNS COMPLETED CLEANLY in {manifest['total_wall_s']}s!", flush=True)


if __name__ == "__main__":
    main()
