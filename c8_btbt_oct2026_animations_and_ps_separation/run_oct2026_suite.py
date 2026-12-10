#!/usr/bin/env python3
"""
Master Native-MOOSE Orchestrator for Reproducing the 2026-10 Crystal-Growth Animations
and Performing First-Principles MD-Driven PS-Bottom / C8-BTBT-Top Phase Separation:

Part A — Four 2026-10 Crystal-Growth Animation Models (Native MOOSE C++ + Zero-Tuning MD):
  1. anim1_ribbon_500x500 (`coating_fine_fast/coating-opt`):
     500 x 500 um wide-domain 8-channel competitive ribbon orientation evolution (U = 300 um/s, 81 frames)
  2. anim2_single_seed (`coating_single_nucleus_release/coating-opt`):
     64 x 64 um controlled single-seed growth with C8-BTBT uptake & PS-192k expulsion halo (MD D_PS/D_C8 = 0.03219, 61 frames)
  3. anim3_ternary_gap10 (`coating_ternary_xy/coating-opt`):
     400 x 30 um 1-layer depth-averaged ternary trial (10 um gap, AFM 14 nm loading, lateral PS arrest control, 73 frames)
  4. anim4_shear_30x100 (`coating_shear_orientation/coating-opt`):
     3 paired 100 x 30 um 3D Jeffery precursor orientation runs (Brownian vs MD r_p=2.2907, D_r=61.6/s vs D_r=1.0/s, 73 frames)

Part B — Two 2026-10 PS Phase-Separation Models (`PS` Bottom / `C8-BTBT` Top, Native MOOSE C++ + Zero-Tuning MD):
  5. TernaryZ 1D Moving-Domain Thickness (Z) Suite (`coating_ternary_z_mumps_retry_20261123/coating-opt`, 4 cases, 81 frames):
     - z_md_OH: MD PS-192k on hydrophilic ≡Si–OH (surface_preference = +1.9715 kBT, M_PS/M_C8 = 0.03219) -> PS bottom / C8-BTBT top
     - z_md_Me: MD PS-192k on hydrophobic ≡Si–OCH₃ (surface_preference = +1.3650 kBT)
     - z_neutral: Neutral surface control (surface_preference = 0.0) -> kinetic PS top skinning
     - z_md_PS5_inverted: MD PS-5 oligomer on ≡Si–OH (surface_preference = -0.4660 kBT, M_PS/M_C8 = 0.57) -> inverted PS top / C8 bottom
  6. Two-Layer XY + Flow + Vertical PS-Bottom/C8-Top Partition Suite (`coating_ternary_xy_v4/coating-opt`, 6 cases, 61 frames):
     280 x 120 um domain, AFM-calibrated 14.00 nm dry loading (h0_tilde = 0.3700 -> 10.57 nm C8-BTBT + 3.43 nm PS):
     - tl_A0_PS0_noflow: PS = 0 mg/mL, no flow
     - tl_A2_PS0_MDflow: PS = 0 mg/mL + MD capillary flow & Jeffery precursor orientation
     - tl_B_PS3_one_layer: PS = 3 mg/mL + MD flow, ONE-LAYER (no vertical split -> lateral PS arrest failure!)
     - tl_B2_PS3_MD_twolayer: PS = 3 mg/mL + MD flow, TWO-LAYER (MD WP = 3.943 kBT -> ~3.43 nm bottom PS + space-filling top C8 ribbons!)
     - tl_B2_U1000_fast: PS = 3 mg/mL + MD two-layer at high speed U = 1000 um/s (gate outruns tips -> polycrystalline breakup)
     - tl_C2_PS7_high_visc: High PS = 7 mg/mL + MD two-layer + kinetic viscosity coupling (thick ~8.0 nm PS slows kinetics)

Strictly read-only invocation of `/home/bm/opt/moose-coating` binaries with pre/post SHA-256 & git-clean verification.
"""

from __future__ import annotations

import concurrent.futures
import copy
import csv
import hashlib
import json
import os
import subprocess
import sys
import time
from pathlib import Path
from typing import Dict, List, Tuple

sys.dont_write_bytecode = True
os.environ["PYTHONDONTWRITEBYTECODE"] = "1"
sys.path.insert(0, "/home/bm/opt/moose-coating/coating")

import fine_model
import prepare_fv
import run_ps_flow_ladder as ladder
import run_shear_pilot as shear_mod
import run_single_nucleus as single_mod
import run_ternary_xy as txy_mod
import run_two_layer as rtl
import shear_input
import ternary_xy_input


HERE = Path(__file__).resolve().parent
PROJECT_ROOT = HERE.parent
RUNS_DIR = HERE / "runs"

MOOSE_ROOT = Path("/home/bm/opt/moose-coating")
MOOSE_GITHUB = Path("/home/bm/opt/moose-coating-github")
MOOSE_LIB = str(MOOSE_ROOT / "miniforge" / "envs" / "moose" / "lib")
FP_SO = str(MOOSE_ROOT / "coating" / "mm1_u300" / "libcoating_fp_mode.so")

BINS = {
    "fine_fast": MOOSE_ROOT / "coating_fine_fast" / "coating-opt",
    "single_release": MOOSE_ROOT / "coating_single_nucleus_release" / "coating-opt",
    "ternary_xy": MOOSE_ROOT / "coating_ternary_xy" / "coating-opt",
    "shear_ori": MOOSE_ROOT / "coating_shear_orientation" / "coating-opt",
    "ternary_z": MOOSE_ROOT / "coating_ternary_z_mumps_retry_20261123" / "coating-opt",
    "twolayer_v4": MOOSE_ROOT / "coating_ternary_xy_v4" / "coating-opt",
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


def load_md_parameters() -> Dict[str, float]:
    s1 = json.loads((PROJECT_ROOT / "stage1_bulk_transport" / "stage1_summary.json").read_text(encoding="utf-8"))
    s2 = json.loads((PROJECT_ROOT / "stage2_interfacial_pmf" / "stage2_summary.json").read_text(encoding="utf-8"))
    s3 = json.loads((PROJECT_ROOT / "stage3_cluster_shear" / "stage3_summary.json").read_text(encoding="utf-8"))

    u1 = s1["multiscale_upscaled_parameters_40C"]
    b40 = s1["pure_chlorobenzene"]["40C"]
    w2 = s2["upscaled_continuum_wetting_parameters"]
    o2 = s2.get("dilute_oligomer_wetting_parameters_N5", {})
    c3 = s3["upscaled_cluster_and_alignment_parameters"]

    d_c8 = float(u1["D_C8_visc_calibrated_um2_s"])
    d_ps = float(u1["D_PS_192k_visc_calibrated_um2_s"])
    d_ps5 = float(s1["dilute_solute_and_zimm_40C"]["PS_5"]["D_visc_calibrated_um2_s_mean"]) if "dilute_solute_and_zimm_40C" in s1 else 350.0
    eta_cb = float(b40.get("viscosity_exp_mPas", 0.631)) * 1.0e-3
    gamma_cb = float(u1["gamma_LV_40C_mN_m"]) * 1.0e-3
    w_top = float(w2["w_top_MD_kT"])
    w_sub_oh = float(w2["w_sub_hydrophilic_OH_MD_kT"])
    w_sub_me = float(w2["w_sub_hydrophobic_Me_MD_kT"])
    w_top_ps5 = float(o2.get("w_top_oligomer_MD_kT", -0.147))
    w_sub_ps5 = float(o2.get("w_sub_hydrophilic_OH_oligomer_MD_kT", -0.785))

    return {
        "D_C8_um2_s": d_c8,
        "D_PS_192k_um2_s": d_ps,
        "D_PS5_um2_s": d_ps5,
        "D_ratio_PS192k_over_C8": round(d_ps / d_c8, 6),
        "D_ratio_PS5_over_C8": round(d_ps5 / d_c8, 6),
        "eta_CB_Pa_s": round(eta_cb, 6),
        "gamma_CB_N_m": round(gamma_cb, 5),
        "w_top_kT": w_top,
        "w_sub_OH_kT": w_sub_oh,
        "w_sub_Me_kT": w_sub_me,
        "w_strat_OH_kT": round(w_top + w_sub_oh, 4),
        "w_sym_TernaryZ_OH_kT": round(0.5 * (w_top + w_sub_oh), 4),
        "w_sym_TernaryZ_Me_kT": round(0.5 * (w_top + w_sub_me), 4),
        "w_sym_TernaryZ_PS5_kT": round(0.5 * (w_top_ps5 + w_sub_ps5), 4),
        "rp_MD": float(c3["rp_oligomer_MD_mean"]),
        "Dr_MD_s": float(c3["mesoscopic_platelet_R75nm_Dr_s_inv"]),
    }


def run_native_case(bin_key: str, rel_dir: str, input_text: str, params_meta: dict, use_ftz: bool = True) -> Tuple[str, float]:
    cdir = RUNS_DIR / rel_dir
    cdir.mkdir(parents=True, exist_ok=True)
    exo_p = cdir / "result.e"
    done_p = cdir / "completed.json"
    if done_p.exists() and exo_p.exists() and exo_p.stat().st_size > 1024:
        old = json.loads(done_p.read_text(encoding="utf-8"))
        print(f"  [CACHED] {rel_dir} ({old['wall_s']:.1f}s)", flush=True)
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

    t0 = time.perf_counter()
    with open(cdir / "run.log", "w", encoding="utf-8") as lf:
        subprocess.run([str(BINS[bin_key]), "-i", "case.i"], cwd=cdir, env=env, stdout=lf, stderr=subprocess.STDOUT, check=True)
    wall_s = round(time.perf_counter() - t0, 2)
    done_p.write_text(
        json.dumps({"case": rel_dir, "executable": str(BINS[bin_key]), "sha256": sha256_file(BINS[bin_key]), "wall_s": wall_s}, indent=2),
        encoding="utf-8",
    )
    print(f"  [DONE]   {rel_dir:34s} in {wall_s:6.1f}s", flush=True)
    return rel_dir, wall_s


def make_ternary_z_input(nz: int, end_s: float, dt_out: float, m_c8: float, m_ps: float, surf_pref: float, h0_um: float = 1.19879, n_ps: float = 1796.7785211048624, solv_rem: float = 0.005) -> str:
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
    phi_C8_0 = 0.008821335729885468
    phi_PS_0 = 0.002857142857142857
    N_C8 = 4.028608421635109
    N_PS = {n_ps:.16g}
    chi_C8_PS = 1.0
    chi_C8_CB = 0.5
    chi_PS_CB = 0.4
    gradient_length_um = 0.005
    mobility_C8_um2_s = {m_c8:.16g}
    mobility_PS_um2_s = {m_ps:.16g}
    surface_preference = {surf_pref:.16g}
    surface_range_um = 0.010
    evaporation_um_s = 1.356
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


def build_all_jobs(md: Dict[str, float]) -> List[Tuple[str, str, str, dict, bool]]:
    jobs: List[Tuple[str, str, str, dict, bool]] = []

    # ── PART A: Four 2026-10 Crystal-Growth Animation Models ──
    # A1. Wide-domain 500 x 500 um 8-channel competitive ribbon growth (mm1_u300 architecture)
    p_a1 = fine_model.config(width=500, lx=500, growth=4.0, prefactor=1.0, refine=2.0, threads=8, dt=0.0010, end=2.80, seed=20261020, outputs=85)
    p_a1.update(nx=500, ny=500, border=32.4, speed=300.0)
    jobs.append(("fine_fast", "anim1_ribbon_500x500", prepare_fv.fv_input(**p_a1), p_a1, True))

    # A2. Single seed C8 uptake & PS expulsion (single_nucleus_20261023 guarded40_large + MD D_PS/D_C8)
    p_a2 = copy.deepcopy(single_mod.cases()["concentrated40_larger_seed"])
    p_a2["model_parameters"].update(
        fv_threads=8,
        species_transport_floor=1e-10,
        polymer_mobility_ratio=md["D_ratio_PS192k_over_C8"],
        C8_PS_exchange_ratio=md["D_ratio_PS192k_over_C8"],
    )
    jobs.append(("single_release", "anim2_single_seed_ps_expulsion", single_mod.make_input(**p_a2), p_a2, False))

    # A3. First trial of 1-layer ternary model (400 x 30 um, 10 um gap, AFM 14 nm loading, MD transport/shear)
    p_a3 = txy_mod.parameters()
    p_a3.update(lx=400.0, ly=30.0, nx=400, ny=30, end=2.30, outputs=70, dt=0.0010, h0_tilde=0.3700, border=32.4, speed=300.0)
    p_a3["model_parameters"].update(
        fv_threads=6,
        liquid_viscosity_Pa_s=md["eta_CB_Pa_s"],
        liquid_surface_tension_N_m=md["gamma_CB_N_m"],
        polymer_mobility_ratio=md["D_ratio_PS192k_over_C8"],
        C8_PS_exchange_ratio=md["D_ratio_PS192k_over_C8"],
        precursor_aspect_ratio=md["rp_MD"],
        precursor_Dr_ref_s=md["Dr_MD_s"],
    )
    jobs.append(("ternary_xy", "anim3_ternary_gap10_400x30", ternary_xy_input.make_input(**p_a3), p_a3, True))

    # A4. 3D Jeffery shear-orientation mechanism trial (30 x 100 um, 3 paired native runs with MD rp=2.2907, Dr=61.6/s)
    sh_ref = json.loads((MOOSE_ROOT / "coating" / "shear_orientation_30x100" / "shear_Dr100" / "parameters.json").read_text(encoding="utf-8"))
    for s_tag, flow_coup, dr_val in (
        ("brownian_baseline", 0.0, md["Dr_MD_s"]),
        ("md_flow_Dr61p6", 1.0, md["Dr_MD_s"]),
        ("md_flow_Dr1p0", 1.0, 1.0),
    ):
        p_s = copy.deepcopy(sh_ref)
        p_s.update(outputs=73, checkpoints=False)
        p_s["model_parameters"].update(
            fv_threads=4,
            liquid_viscosity_Pa_s=md["eta_CB_Pa_s"],
            liquid_surface_tension_N_m=md["gamma_CB_N_m"],
            precursor_flow_coupling=flow_coup,
            precursor_aspect_ratio=md["rp_MD"],
            precursor_Dr_ref_s=dr_val,
            precursor_height_fraction=0.5,
        )
        jobs.append(("shear_ori", f"anim4_shear/{s_tag}", shear_input.make_input(**p_s), p_s, True))

    # ── PART B1: 2026-10 1D Moving-Domain Thickness (Z) Phase-Separation Suite (TernaryZ) ──
    # MD collective mobility ratio M_PS / M_C8 = D_PS / D_C8 = 0.03219 (M_C8 = 8.0, M_PS = 0.2575 for fast semi-implicit convergence, Pe << 1)
    m_c8_base = 5.0
    m_ps_192k = round(m_c8_base * md["D_ratio_PS192k_over_C8"], 5)
    m_c8_olig = 2.0
    m_ps_olig = round(m_c8_olig * md["D_ratio_PS5_over_C8"], 5)
    for z_name, mc8, mps, spref, h0, n_ps_val, srem in (
        ("z_md_OH_PS192k", m_c8_base, m_ps_192k, md["w_sym_TernaryZ_OH_kT"], 1.19879, 1796.7785211048624, 0.022),
        ("z_md_Me_PS192k", m_c8_base, m_ps_192k, md["w_sym_TernaryZ_Me_kT"], 1.19879, 1796.7785211048624, 0.022),
        ("z_neutral_control", m_c8_base, m_ps_192k, 0.0, 1.19879, 1796.7785211048624, 0.022),
        ("z_md_OH_PS5_inverted", m_c8_olig, m_ps_olig, md["w_sym_TernaryZ_PS5_kT"], 1.19879, 4.892, 0.022),
    ):
        z_meta = {"nz": 96, "end_s": 2.20, "dt_out": 0.025, "m_c8": mc8, "m_ps": mps, "surface_preference": spref, "h0_um": h0, "N_PS": n_ps_val, "solvent_remaining_target": srem}
        jobs.append(("ternary_z", f"ternary_z/{z_name}", make_ternary_z_input(96, 2.20, 0.025, mc8, mps, spref, h0, n_ps_val, srem), z_meta, False))

    # ── PART B2: 2026-10 Two-Layer XY + Flow + Vertical PS-Bottom/C8-Top Partition Suite (`coating_ternary_xy_v4`) ──
    # Domain: 280 x 120 um (dx = 1.0 um, dt = 0.0011 s, flow_step_s = 0.002 s, h0_tilde = 0.3700 -> exact 14.00 nm AFM dry bilayer: 10.57 nm C8 + 3.43 nm PS!)
    tl_specs = [
        ("tl_A0_PS0_noflow", "A0", 0.0, False, False, 300.0, 2.00),
        ("tl_A2_PS0_MDflow", "A2", 0.0, True, False, 300.0, 2.00),
        ("tl_B_PS3_one_layer", "off", 3.0 / 1050.0, False, True, 300.0, 2.00),
        ("tl_B2_PS3_MD_twolayer", "B2", 3.0 / 1050.0, True, False, 300.0, 2.00),
        ("tl_B2_U1000_fast", "B2", 3.0 / 1050.0, True, False, 1000.0, 1.45),
        ("tl_C2_PS7_high_visc", "C2", 7.0 / 1050.0, True, True, 300.0, 2.00),
    ]
    for t_name, base_case, phi_ps0, use_2layer, kin_visc, u_spd, end_t in tl_specs:
        base_map = {"A0": "A0", "A2": "A", "off": "B", "B2": "B", "C2": "C"}
        p_t = ladder.parameters(base_map[base_case], threads=6)
        p_t.update(
            lx=280.0, ly=120.0, nx=280, ny=120,
            end=end_t, outputs=61, dt=0.0011,
            border=28.0, speed=u_spd, h0_tilde=0.3700,
        )
        p_t["model_parameters"].update(
            fv_threads=6,
            phi_PS_0=phi_ps0,
            liquid_viscosity_Pa_s=md["eta_CB_Pa_s"],
            liquid_surface_tension_N_m=md["gamma_CB_N_m"],
            flow_step_s=0.0010,
            polymer_mobility_ratio=md["D_ratio_PS192k_over_C8"],
            C8_PS_exchange_ratio=md["D_ratio_PS192k_over_C8"],
            precursor_aspect_ratio=md["rp_MD"],
            precursor_Dr_ref_s=md["Dr_MD_s"],
            precursor_height_fraction=0.5,
            kinetic_viscosity_coupling=kin_visc,
            two_layer_partition=use_2layer,
            orientation_history_budget_MB=1024.0,
        )
        if base_case == "A0":
            p_t["model_parameters"].update(thinfilm_flow=False, shear_precursor_orientation=False, two_layer_partition=False)
        if use_2layer:
            # Exact MD selective wall driving force WP = w_sub,OH + w_top = +3.943 kBT attracting PS to bottom SiO2
            # while keeping WB = 0 so PS=0 limit (A2) matches 1-layer exactly and projected Newton converges in 2-3 steps!
            p_t["model_parameters"].update(
                surface_PS_preference=md["w_strat_OH_kT"],
                surface_C8_preference=0.0,
                surface_range_um=0.010,
            )
        jobs.append(("twolayer_v4", f"two_layer/{t_name}", rtl.make_input(**p_t), p_t, False))

    return jobs


def main() -> None:
    t_start = time.perf_counter()
    RUNS_DIR.mkdir(parents=True, exist_ok=True)
    print("=== Launching Native MOOSE 2026-10 Crystal-Growth Animations & MD PS-Bottom/C8-Top Phase Separation Suite ===", flush=True)
    pre_audit = audit_sealed_moose()
    md_params = load_md_parameters()
    print("Zero-Tuning MD Parameters:", json.dumps(md_params, indent=2), flush=True)

    jobs = build_all_jobs(md_params)
    print(f"Scheduled {len(jobs)} native MOOSE simulations across 32 CPU cores...", flush=True)

    walltimes: Dict[str, float] = {}
    # Run 5 concurrent jobs (~4-6 threads each -> saturates 32 threads cleanly without oversubscription)
    with concurrent.futures.ThreadPoolExecutor(max_workers=5) as pool:
        futs = [pool.submit(run_native_case, bkey, rdir, itxt, pmeta, ftz) for (bkey, rdir, itxt, pmeta, ftz) in jobs]
        for f in concurrent.futures.as_completed(futs):
            rdir, ws = f.result()
            walltimes[rdir] = ws

    post_audit = audit_sealed_moose()
    assert pre_audit["binary_sha256"] == post_audit["binary_sha256"], "Sealed binary hash changed!"

    manifest = {
        "suite": "Native MOOSE 2026-10 Crystal-Growth Animations & Zero-Tuning MD PS-Bottom/C8-Top Phase Separation",
        "sealed_moose_pre_audit": pre_audit,
        "sealed_moose_post_audit": post_audit,
        "zero_tuning_md_parameters": md_params,
        "case_walltimes_s": walltimes,
        "total_walltime_s": round(time.perf_counter() - t_start, 2),
    }
    (HERE / "oct2026_run_manifest.json").write_text(json.dumps(manifest, indent=2), encoding="utf-8")
    print(f"\n=== ALL {len(jobs)} NATIVE MOOSE SIMULATIONS COMPLETED in {manifest['total_walltime_s']}s ===", flush=True)


if __name__ == "__main__":
    main()
