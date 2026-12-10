#!/usr/bin/env python3
"""
Zero-Tuning First-Principles MD -> MOOSE (v16 -> v17 -> v18) Re-Derivation & Verification Suite
for C8-BTBT (10 mg/mL) + PS-192k (3 mg/mL) in Chlorobenzene:
  - Vertical Phase Separation (`PS` Bottom / `C8-BTBT` Top) across speed, Nz grid, and mechanism ablations
  - 4 Main Crossed-Polarizer POM (`0°/90°` & `45°/135°`) & PS-Underlayer Verification Datasets:
      1. Baseline 40 °C, 300 um/s (`n = 3` seeds) + 250 um/s (`n = 3` seeds) + 1000 um/s fast polycrystal
      2. Full 25-point `(T, U)` coupled `v16 -> v17 -> v18` processing window (`T = 30..60 °C`, `U = 100..1000 um/s`)
      3. 6-point `PS` blend concentration sweep (`0.25..7.0 mg/mL PS` with `10 mg/mL C8-BTBT`)
      4. 5-point blade-gap hydrodynamic & POM sweep (`g = 5, 10, 20, 35, 50 um`)
Strictly read-only invocation of `/home/bm/opt/moose-coating` binaries with pre/post SHA-256 verification.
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


HERE = Path(__file__).resolve().parent
PROJECT_ROOT = HERE.parent
RUNS_DIR = HERE / "runs"
PROF_DIR = HERE / "profiles"

MOOSE_ROOT = Path("/home/bm/opt/moose-coating")
MOOSE_GITHUB = Path("/home/bm/opt/moose-coating-github")
APPS = {
    "v16": MOOSE_ROOT / "coating_meniscus_v16" / "coating-opt",
    "v17": MOOSE_ROOT / "coating_stratified_z_v17" / "coating-opt",
    "v18": MOOSE_ROOT / "coating_ribbon_xy_v18" / "coating-opt",
}
EXPECTED_SHA256 = {
    "v16": "0be78df50bd93352f3983e9416c700a38db6c0e3733891e51def750be24ab1fa",
    "v17": "69c500243fbc58f67c2e0c01e9f30142a0740bf0af22f9b2aeca1e5f98ecd3f6",
    "v18": "6c428ff7fe50909eb17f8228307e015d7668813f66eaa54aa43b43a14c89dea4",
}

T_GRID_C = [30.0, 35.0, 40.0, 50.0, 60.0]
U_GRID_UM_S = [100.0, 200.0, 300.0, 600.0, 1000.0]
EXTRA_U_40C = [150.0, 250.0, 450.0]
PS_SWEEP_MG_ML = [0.25, 1.0, 2.0, 3.0, 5.0, 7.0]
GAP_SWEEP_UM = [5.0, 10.0, 20.0, 35.0, 50.0]


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    h.update(path.read_bytes())
    return h.hexdigest()


def verify_sealed_archive() -> Dict[str, object]:
    hashes = {k: sha256_file(p) for k, p in APPS.items()}
    for k, exp in EXPECTED_SHA256.items():
        if hashes[k] != exp:
            raise RuntimeError(f"Sealed binary {k} hash mismatch: {hashes[k]} != {exp}")
    git_dirty = subprocess.check_output(["git", "-C", str(MOOSE_GITHUB), "status", "--porcelain"], text=True).strip()
    if git_dirty:
        raise RuntimeError(f"Sealed MOOSE GitHub repo dirty: {git_dirty}")
    head = subprocess.check_output(["git", "-C", str(MOOSE_GITHUB), "rev-parse", "--short", "HEAD"], text=True).strip()
    return {**{f"{k}_sha256": v for k, v in hashes.items()}, "moose_github_head": head, "moose_repo_git_clean": True}


def v_evap_T_um_s(T_C: float, v40: float = 1.356) -> float:
    def p_sat(tc: float) -> float:
        return 10.0 ** (6.97808 - 1431.05 / (tc + 217.55))
    tk = T_C + 273.15
    return v40 * (p_sat(T_C) / p_sat(40.0)) * ((tk / 313.15) ** 0.75)


def load_csv_rows(path: Path) -> List[Dict[str, float]]:
    with open(path, "r", encoding="utf-8") as fh:
        return [{k: float(v) for k, v in row.items()} for row in csv.DictReader(fh)]


def run_moose(app_key: str, case_rel: str, input_txt: str, n_omp: int = 1, need_exo: bool = False) -> Tuple[float, Dict[str, float], Path]:
    cdir = RUNS_DIR / case_rel
    cdir.mkdir(parents=True, exist_ok=True)
    csv_p = cdir / "result.csv"
    exo_p = cdir / "result.e"
    t0 = time.perf_counter()
    need_run = (not csv_p.exists()) or (csv_p.stat().st_size < 64) or (need_exo and not exo_p.exists())
    if not need_run:
        try:
            cached_rows = load_csv_rows(csv_p)
            if len(cached_rows) < 7:
                need_run = True
        except Exception:
            need_run = True
    if need_run:
        (cdir / "input.i").write_text(input_txt, encoding="utf-8")
        env = dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS=str(n_omp), OMP_WAIT_POLICY="PASSIVE")
        moose_lib = str(MOOSE_ROOT / "miniforge" / "envs" / "moose" / "lib")
        env["LD_LIBRARY_PATH"] = moose_lib + ":" + env.get("LD_LIBRARY_PATH", "")
        with open(cdir / "moose.log", "w", encoding="utf-8") as lf:
            subprocess.run([str(APPS[app_key]), "-i", "input.i"], cwd=cdir, env=env, stdout=lf, stderr=subprocess.STDOUT, check=True)
    rows = load_csv_rows(csv_p)
    return round(time.perf_counter() - t0, 2), rows[-1], cdir


def make_v16_input(T_K: float, U: float, gap_um: float = 10.0, c8_mg_ml: float = 10.0, ps_mg_ml: float = 3.0) -> str:
    length_um = max(600.0, round(min(1350.0, U * 1.25) / 3.0) * 3.0)
    nx = int(round(length_um / 3.0))
    end_s = max(8.0, round(length_um / U + 6.5, 1))
    dt_out = end_s / 8.0
    posts = [
        "Q_in_um2_s", "Q_out_um2_s", "Q_evap_um2_s",
        "out_height_nm", "out_C8_nm", "out_PS_nm", "out_CB_nm",
        "volume_balance_error", "C8_balance_error", "PS_balance_error",
        "drying_front_xi_um", "max_dH_dt_um_s",
    ]
    p_block = "\n".join(
        f"  [{m}]\n    type = MeniscusSteadyMetric\n    model = meniscus\n    quantity = {m}\n    execute_on = 'initial timestep_end'\n  []"
        for m in posts
    )
    return f"""[Mesh]
  type = GeneratedMesh
  dim = 1
  nx = {nx}
  xmin = 0.0
  xmax = {length_um:.16g}
[]
[Problem]
  solve = false
[]
[UserObjects]
  [meniscus]
    type = MeniscusSteadyUO
    nx = {nx}
    length_um = {length_um:.16g}
    gap_um = {gap_um:.16g}
    blade_land_um = 500.0
    rear_meniscus_R_um = 800.0
    include_couette = true
    c8_mg_ml = {c8_mg_ml:.16g}
    ps_mg_ml = {ps_mg_ml:.16g}
    temperature_K = {T_K:.16g}
    speed_um_s = {U:.16g}
    v_evap_40C_um_s = 1.356
    ambient_activity = 0.002
    dt_max_s = 0.05
    execute_on = 'initial timestep_end'
  []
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
  [console]
    type = Console
    execute_on = 'final'
    output_nonlinear = false
    output_linear = false
  []
[]
"""


def make_v17_input(
    T_K: float,
    h0_um: float,
    end_s: float,
    md_p: Dict[str, float],
    nz: int = 32,
    c8_mg_ml: float = 10.0,
    ps_mg_ml: float = 3.0,
    enable_cryst: bool = True,
    legacy_unscaled: bool = False,
    enable_vitrif: bool = True,
    write_exodus: bool = False,
    n_out: int = 12,
) -> str:
    dt_out = end_s / float(n_out)
    fields = ["z_nm", "phi_C8", "phi_PS", "phi_CB", "C8_solids_frac", "mobility_factor", "wall_potential", "mu_C8_liq"]
    posts = [
        "total_height_nm", "liquid_L_nm", "crystal_C8_nm",
        "liquid_C8_nm", "total_C8_nm", "PS_nm", "CB_nm",
        "crystallized_C8_frac", "bottom_PS_purity", "PS_centroid_nm", "total_C8_centroid_nm",
        "sat_onset_s", "cryst_onset_s",
        "C8_balance_error", "PS_balance_error", "CB_balance_error", "volume_balance_error",
    ]
    aux_v = "\n".join(f"  [f_{f}]\n    family = MONOMIAL\n    order = CONSTANT\n  []" for f in fields) if write_exodus else ""
    aux_k = "\n".join(
        f"  [k_{f}]\n    type = StratifiedZAux\n    variable = f_{f}\n    model = column\n    quantity = {f}\n    execute_on = 'initial timestep_end'\n  []"
        for f in fields
    ) if write_exodus else ""
    p_block = "\n".join(
        f"  [{m}]\n    type = StratifiedZMetric\n    model = column\n    quantity = {m}\n    execute_on = 'initial timestep_end'\n  []"
        for m in posts
    )
    bstr = lambda b: "true" if b else "false"
    exo_blk = "  [exo]\n    type = Exodus\n    execute_on = 'final'\n  []\n" if write_exodus else ""
    aux_sec = f"[AuxVariables]\n{aux_v}\n[]\n[AuxKernels]\n{aux_k}\n[]\n" if write_exodus else ""
    w_sub_v = md_p["wall_sub"]
    w_top_v = md_p["wall_top"]
    w_rng_v = md_p["wall_range_um"]
    d_c8_v = md_p["D_C8_um2_s"]
    d_ps_v = md_p["D_PS_um2_s"]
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
    height0_um = {h0_um:.16g}
    c8_mg_ml = {c8_mg_ml:.16g}
    ps_mg_ml = {ps_mg_ml:.16g}
    temperature_K = {T_K:.16g}
    v_evap_40C_um_s = 1.356
    ambient_activity = 0.002
    cap_perm_length_um = 0.020
    c8_sat_40C_mg_ml = 80.0
    dH_diss_over_R_K = 3200.0
    enable_crystallization = {bstr(enable_cryst)}
    k_cryst_40C_um_s = 18.0
    wall_sub = {w_sub_v:.16g}
    wall_top = {w_top_v:.16g}
    wall_range_um = {w_rng_v:.16g}
    gradient_length_um = 0.0020
    D_C8_40C_um2_s = {d_c8_v:.16g}
    D_PS_40C_um2_s = {d_ps_v:.16g}
    use_legacy_unscaled_mobility = {bstr(legacy_unscaled)}
    enable_vitrification = {bstr(enable_vitrif)}
    dt_init_s = 1e-4
    dt_max_s = 0.005
    dt_min_s = 1e-11
    execute_on = 'initial timestep_end'
  []
[]
{aux_sec}[Postprocessors]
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
{exo_blk}  [console]
    type = Console
    execute_on = 'final'
    output_nonlinear = false
    output_linear = false
  []
[]
"""


def make_v18_input(
    T_K: float,
    U: float,
    h0_um: float,
    end_s: float,
    md_p: Dict[str, float],
    c8_mg_ml: float = 10.0,
    ps_mg_ml: float = 3.0,
    rng_seed: int = 20261127,
) -> str:
    dt_out = end_s / 6.0
    fields = ["crystal_C8_nm", "bottom_PS_nm", "eta", "grain_id", "theta_deg", "pom_0deg", "pom_45deg"]
    posts = [
        "blade_x_um", "drying_front_x_um", "crystal_coverage",
        "mean_crystal_C8_nm", "mean_liquid_C8_nm", "mean_PS_nm", "mean_CB_nm",
        "nematic_Sx", "nematic_S2", "nucleated_grains", "first_nuc_s",
        "C8_balance_error", "PS_balance_error", "CB_balance_error", "steps",
    ]
    aux_vars = "\n".join(f"  [f_{f}]\n    family = MONOMIAL\n    order = CONSTANT\n  []" for f in fields)
    aux_kerns = "\n".join(
        f"  [k_{f}]\n    type = RibbonXYAux\n    variable = f_{f}\n    model = ribbon\n    quantity = {f}\n    execute_on = 'final'\n  []"
        for f in fields
    )
    p_block = "\n".join(
        f"  [{m}]\n    type = RibbonXYMetric\n    model = ribbon\n    quantity = {m}\n    execute_on = 'initial timestep_end'\n  []"
        for m in posts
    )
    w_strat_v = md_p["wall_strat"]
    w_rng_v = md_p["wall_range_um"]
    rp_v = md_p["rp_MD"]
    dr_v = md_p["Dr_MD"]
    d_c8_v = md_p["D_C8_um2_s"]
    d_ps_v = md_p["D_PS_um2_s"]
    return f"""[Mesh]
  type = GeneratedMesh
  dim = 2
  nx = 400
  ny = 200
  xmin = 0.0
  xmax = 200.0
  ymin = 0.0
  ymax = 100.0
[]
[Problem]
  solve = false
[]
[UserObjects]
  [ribbon]
    type = RibbonXYUO
    nx = 400
    ny = 200
    fv_threads = 8
    lx_um = 200.0
    ly_um = 100.0
    height0_um = {h0_um:.16g}
    c8_mg_ml = {c8_mg_ml:.16g}
    ps_mg_ml = {ps_mg_ml:.16g}
    temperature_K = {T_K:.16g}
    speed_um_s = {U:.16g}
    blade_x0_um = 0.0
    moving_blade = true
    v_evap_40C_um_s = 1.356
    ambient_activity = 0.002
    cap_perm_length_um = 0.020
    wall_strat = {w_strat_v:.16g}
    wall_range_um = {w_rng_v:.16g}
    c8_sat_40C_mg_ml = 80.0
    dH_diss_over_R_K = 3200.0
    k_cryst_40C_um_s = 120.0
    W_eta_um = 0.50
    M_eta_40C_s = 1350.0
    eps2_aniso = 0.42
    eps4_aniso = 0.06
    gb_penalty = 3.5
    enable_cnt = true
    cnt_J0_um2_s = 0.65
    cnt_B_40C = 0.28
    seed_radius_um = 1.40
    rng_seed = {rng_seed}
    enable_shear_alignment = true
    precursor_aspect_r = {rp_v:.16g}
    precursor_Dr_40C_s = {dr_v:.16g}
    D_C8_40C_um2_s = {d_c8_v:.16g}
    D_PS_40C_um2_s = {d_ps_v:.16g}
    dt_max_s = 1.2e-4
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


def extract_v17_z_profile(exo_path: Path) -> Dict[str, np.ndarray]:
    with netcdf_file(str(exo_path), "r", mmap=False) as f:
        con = f.variables["connect1"][:].copy() - 1
        centers = f.variables["coordx"][:].copy()[con].mean(axis=1)
        order = np.argsort(centers)
        names = [bytes(q).decode("utf-8", errors="ignore").strip("\x00 ").strip() for q in f.variables["name_elem_var"][:].copy()]
        return {nm.replace("f_", ""): f.variables[f"vals_elem_var{k+1}eb1"][:].copy()[-1, order] for k, nm in enumerate(names)}


def extract_v18_fields_and_stats(exo_path: Path, save_npz: Path | None = None) -> Dict[str, float]:
    nx, ny, lx, ly = 400, 200, 200.0, 100.0
    dx, dy = lx / nx, ly / ny
    with netcdf_file(str(exo_path), "r", mmap=False) as f:
        con = f.variables["connect1"][:].copy() - 1
        cx = f.variables["coordx"][:].copy()[con].mean(axis=1)
        cy = f.variables["coordy"][:].copy()[con].mean(axis=1)
        ix = np.clip(np.floor(cx / dx).astype(int), 0, nx - 1)
        iy = np.clip(np.floor(cy / dy).astype(int), 0, ny - 1)
        inv_perm = np.argsort(iy * nx + ix)
        names = [bytes(q).decode("utf-8", errors="ignore").strip("\x00 ").strip() for q in f.variables["name_elem_var"][:].copy()]
        vmap = {nm: k + 1 for k, nm in enumerate(names)}
        r2d = lambda vn: f.variables[f"vals_elem_var{vmap[vn]}eb1"][-1, :].copy()[inv_perm].reshape((ny, nx))

        c_nm = r2d("f_crystal_C8_nm")
        ps_nm = r2d("f_bottom_PS_nm")
        eta = r2d("f_eta")
        gid = np.rint(r2d("f_grain_id")).astype(int)
        theta = r2d("f_theta_deg")
        pom0 = r2d("f_pom_0deg")
        pom45 = r2d("f_pom_45deg")

    if save_npz is not None:
        save_npz.parent.mkdir(parents=True, exist_ok=True)
        np.savez_compressed(
            save_npz,
            crystal_C8_nm=c_nm.astype(np.float32),
            bottom_PS_nm=ps_nm.astype(np.float32),
            eta=eta.astype(np.float32),
            grain_id=gid.astype(np.int32),
            theta_deg=theta.astype(np.float32),
            pom_0deg=pom0.astype(np.float32),
            pom_45deg=pom45.astype(np.float32),
        )

    cryst_mask = eta >= 0.5
    core10_mask = cryst_mask & (np.abs(theta) <= 10.0)
    ps_under_c8 = float(ps_nm[cryst_mask].mean()) if np.any(cryst_mask) else float(ps_nm.mean())
    c8_in_cryst = float(c_nm[cryst_mask].mean()) if np.any(cryst_mask) else 0.0
    pom_contrast = float(pom45[cryst_mask].mean() / max(pom0[cryst_mask].mean(), 1e-4)) if np.any(cryst_mask) else 1.0
    core10_contrast = float(pom45[core10_mask].mean() / max(pom0[core10_mask].mean(), 1e-4)) if np.any(core10_mask) else 1.0

    lengths_x = []
    for g in np.unique(gid):
        if g <= 0:
            continue
        m = (gid == g) & cryst_mask
        if int(m.sum()) * dx * dy < 8.0:
            continue
        _, xs = np.where(m)
        lengths_x.append(float((xs.max() - xs.min() + 1) * dx))

    return {
        "major_grain_count": len(lengths_x),
        "max_ribbon_length_x_um": round(float(max(lengths_x)) if lengths_x else 0.0, 2),
        "mean_ribbon_length_x_um": round(float(np.mean(lengths_x)) if lengths_x else 0.0, 2),
        "ps_under_crystal_mean_nm": round(ps_under_c8, 4),
        "c8_top_crystal_in_domain_nm": round(c8_in_cryst, 4),
        "pom45_over_pom0_extinction_ratio": round(pom_contrast, 2),
        "ribbon_core_10deg_extinction_ratio": round(core10_contrast, 2),
    }


def classify_regime(cov: float, sx: float, lmax_um: float) -> str:
    if cov < 0.45:
        return "quenched_incomplete"
    if sx >= 0.55 and lmax_um >= 120.0:
        return "aligned_ribbon_window"
    return "impinged_polycrystal"


def main() -> None:
    t_start = time.perf_counter()
    RUNS_DIR.mkdir(parents=True, exist_ok=True)
    PROF_DIR.mkdir(parents=True, exist_ok=True)

    print("=== Zero-Tuning MD -> MOOSE (v16 -> v17 -> v18) C8-BTBT : PS Bilayer & 4-POM Verification Suite ===", flush=True)
    pre_audit = verify_sealed_archive()

    s1_md = json.loads((PROJECT_ROOT / "stage1_bulk_transport" / "stage1_summary.json").read_text(encoding="utf-8"))
    s2_md = json.loads((PROJECT_ROOT / "stage2_interfacial_pmf" / "stage2_summary.json").read_text(encoding="utf-8"))
    s3_md = json.loads((PROJECT_ROOT / "stage3_cluster_shear" / "stage3_summary.json").read_text(encoding="utf-8"))

    u1 = s1_md["multiscale_upscaled_parameters_40C"]
    w_md = s2_md["upscaled_continuum_wetting_parameters"]
    oli_md = s2_md.get("dilute_oligomer_wetting_parameters_N5", {})
    c_md = s3_md["upscaled_cluster_and_alignment_parameters"]

    w_top = max(0.05, float(w_md["w_top_MD_kT"]))
    w_sub_oh = float(w_md["w_sub_hydrophilic_OH_MD_kT"])
    w_sub_me = float(w_md["w_sub_hydrophobic_Me_MD_kT"])
    lw_um = round(float(w_md.get("mesoscopic_polymer_wall_range_nm", 3.599)) * 1.0e-3, 6)

    md_oh = {
        "wall_top": w_top,
        "wall_sub": w_sub_oh,
        "wall_strat": round(w_top + w_sub_oh, 4),
        "wall_range_um": lw_um,
        "D_C8_um2_s": float(u1["D_C8_visc_calibrated_um2_s"]),
        "D_PS_um2_s": float(u1["D_PS_192k_visc_calibrated_um2_s"]),
        "rp_MD": float(c_md["rp_oligomer_MD_mean"]),
        "Dr_MD": float(c_md["mesoscopic_platelet_R75nm_Dr_s_inv"]),
    }
    md_me = {**md_oh, "wall_sub": w_sub_me, "wall_strat": round(w_top + w_sub_me, 4)}
    md_ps5 = {
        **md_oh,
        "wall_top": float(oli_md.get("w_top_oligomer_MD_kT", -0.147)),
        "wall_sub": float(oli_md.get("w_sub_hydrophilic_OH_oligomer_MD_kT", -0.785)),
        "D_PS_um2_s": float(s1_md["dilute_solute_and_zimm_40C"]["PS_5"]["D_visc_calibrated_um2_s_mean"]) if "dilute_solute_and_zimm_40C" in s1_md else 350.0,
    }
    print("Loaded Zero-Tuning MD Parameters:", json.dumps(md_oh, indent=2), flush=True)

    # ── 1. Collect all unique (T_C, U, gap_um, c8_mg_ml, ps_mg_ml) states for Stage 1 (v16) ──
    v16_specs: Dict[str, Tuple[float, float, float, float, float]] = {}
    for tc in T_GRID_C:
        for u in U_GRID_UM_S:
            v16_specs[f"T{int(tc)}_U{int(u)}_g10_ps3"] = (tc, u, 10.0, 10.0, 3.0)
    for u in EXTRA_U_40C:
        v16_specs[f"T40_U{int(u)}_g10_ps3"] = (40.0, u, 10.0, 10.0, 3.0)
    for ps_c in PS_SWEEP_MG_ML:
        ps_tag = str(ps_c).replace(".", "p")
        v16_specs[f"T40_U300_g10_ps{ps_tag}"] = (40.0, 300.0, 10.0, 10.0, ps_c)
    for g_um in GAP_SWEEP_UM:
        v16_specs[f"T40_U300_g{int(g_um)}_ps3"] = (40.0, 300.0, g_um, 10.0, 3.0)

    print(f"\n--- Running {len(v16_specs)} Stage-1 (v16) 1D Meniscus Hydrodynamic Runs ---", flush=True)
    v16_res: Dict[str, Dict[str, float]] = {}
    def _do_v16(item):
        k, (tc, u, g, c8, ps) = item
        _, fin, _ = run_moose("v16", f"v16/{k}", make_v16_input(tc + 273.15, u, g, c8, ps), n_omp=1)
        fin["h0_um"] = fin["Q_in_um2_s"] / u
        return k, fin

    with concurrent.futures.ThreadPoolExecutor(max_workers=16) as pool:
        for k, fin in pool.map(_do_v16, v16_specs.items()):
            v16_res[k] = fin

    b16 = v16_res["T40_U300_g10_ps3"]
    h0_base = b16["h0_um"]
    print(f"  [v16 Baseline 40C, 300 um/s, g=10 um] H0 = {h0_base:.4f} um -> dry C8={b16['out_C8_nm']:.2f} nm, PS={b16['out_PS_nm']:.2f} nm", flush=True)

    # ── 2. Run all Stage-2 (v17) Vertical PS-Bottom / C8-Top Phase Separation Runs ──
    print("\n--- Running Stage-2 (v17) Vertical PS-Bottom / C8-BTBT-Top Bilayer Suite ---", flush=True)
    v17_res: Dict[str, Dict[str, float]] = {}

    def _do_v17_from_v16(item):
        k, (tc, u, g, c8, ps) = item
        h0 = v16_res[k]["h0_um"]
        ve = v_evap_T_um_s(tc)
        end_s = max(6.0, round(2.6 * (h0 / ve) + 4.5, 1))
        is_base = (k == "T40_U300_g10_ps3")
        _, fin, cdir = run_moose(
            "v17", f"v17/{k}",
            make_v17_input(tc + 273.15, h0, end_s, md_oh, nz=32, c8_mg_ml=c8, ps_mg_ml=ps, write_exodus=is_base, n_out=60 if is_base else 12),
            n_omp=1,
            need_exo=is_base,
        )
        if is_base:
            prof = extract_v17_z_profile(cdir / "result.e")
            rows_t = load_csv_rows(cdir / "result.csv")
            traj_d = {col: np.array([r[col] for r in rows_t], dtype=float) for col in rows_t[0].keys()}
            np.savez_compressed(PROF_DIR / "v17_baseline_OH_z_and_traj.npz", **prof, **{f"traj_{ck}": cv for ck, cv in traj_d.items()})
        return k, fin

    with concurrent.futures.ThreadPoolExecutor(max_workers=16) as pool:
        for k, fin in pool.map(_do_v17_from_v16, v16_specs.items()):
            v17_res[k] = fin

    # Vertical grid convergence (Nz = 16, 32, 64, 96) & Mechanism Ablations at 40 C, 300 um/s:
    v17_ablations = {}
    end_b = max(6.0, round(2.6 * (h0_base / 1.356) + 4.5, 1))
    abl_specs = [
        ("Nz16", dict(md_p=md_oh, nz=16, enable_cryst=True, legacy_unscaled=False, write_exodus=False)),
        ("Nz32", dict(md_p=md_oh, nz=32, enable_cryst=True, legacy_unscaled=False, write_exodus=True)),
        ("Nz64", dict(md_p=md_oh, nz=64, enable_cryst=True, legacy_unscaled=False, write_exodus=False)),
        ("Nz96", dict(md_p=md_oh, nz=96, enable_cryst=True, legacy_unscaled=False, write_exodus=False)),
        ("hydrophobic_Me", dict(md_p=md_me, nz=32, enable_cryst=True, legacy_unscaled=False, write_exodus=True)),
        ("liquid_only_no_cryst", dict(md_p=md_oh, nz=32, enable_cryst=False, legacy_unscaled=False, write_exodus=True)),
        ("legacy_unscaled_ps_skin", dict(md_p=md_oh, nz=32, enable_cryst=False, legacy_unscaled=True, write_exodus=True)),
        ("PS5_oligomer_inverted", dict(md_p=md_ps5, nz=32, enable_cryst=True, legacy_unscaled=False, write_exodus=True)),
    ]
    for aname, kw in abl_specs:
        _, fin_a, cdir_a = run_moose("v17", f"v17_abl/{aname}", make_v17_input(313.15, h0_base, end_b, **kw), n_omp=1, need_exo=kw["write_exodus"])
        v17_ablations[aname] = fin_a
        if kw["write_exodus"]:
            np.savez_compressed(PROF_DIR / f"v17_abl_{aname}.npz", **extract_v17_z_profile(cdir_a / "result.e"))

    b_v17 = v17_res["T40_U300_g10_ps3"]
    print(
        f"  [v17 Zero-Tune MD Bilayer 40C, 300 um/s] Top (001) C8-BTBT = {b_v17['crystal_C8_nm']:.2f} nm OVER "
        f"Bottom Vitrified PS = {b_v17['liquid_L_nm']:.2f} nm (bottom_PS_purity = {b_v17['bottom_PS_purity']*100:.2f}%)",
        flush=True,
    )

    # ── 3. Run all Stage-3 (v18) 200x100 um 2D Coupled PS-Underlayer + Crossed-Polarizer POM Runs ──
    v18_jobs: List[Tuple[str, float, float, float, float, float, int, bool]] = []
    save_2d_keys = {
        "tu_T30_U200", "tu_T40_U200", "tu_T40_U300", "tu_T40_U1000", "tu_T60_U300",
        "rep_T40_U250_s1", "rep_T40_U300_s3", "ps_0p25", "ps_3p0", "ps_7p0", "gap_5", "gap_50",
    }
    # A. 25-point (T, U) grid
    for tc in T_GRID_C:
        for u in U_GRID_UM_S:
            v16_k = f"T{int(tc)}_U{int(u)}_g10_ps3"
            j_k = f"tu_T{int(tc)}_U{int(u)}"
            v18_jobs.append((j_k, tc, u, v16_res[v16_k]["h0_um"], 10.0, 3.0, 20261127, j_k in save_2d_keys))

    # B. Multi-seed replicates at 40 C, U = 300 and U = 250 um/s
    for u_rep in (250.0, 300.0):
        h0_r = v16_res[f"T40_U{int(u_rep)}_g10_ps3"]["h0_um"]
        for s_idx, rseed in ((1, 20261127), (2, 20261201), (3, 20261210)):
            j_k = f"rep_T40_U{int(u_rep)}_s{s_idx}"
            v18_jobs.append((j_k, 40.0, u_rep, h0_r, 10.0, 3.0, rseed, j_k in save_2d_keys))

    # C. 6-point PS blend concentration sweep at 40 C, 300 um/s
    for ps_c in PS_SWEEP_MG_ML:
        ps_tag = str(ps_c).replace(".", "p")
        h0_p = v16_res[f"T40_U300_g10_ps{ps_tag}"]["h0_um"]
        j_k = f"ps_{ps_tag}"
        v18_jobs.append((j_k, 40.0, 300.0, h0_p, 10.0, ps_c, 20261127, j_k in save_2d_keys))

    # D. 5-point Blade-gap sweep at 40 C, 300 um/s
    for g_um in GAP_SWEEP_UM:
        h0_g = v16_res[f"T40_U300_g{int(g_um)}_ps3"]["h0_um"]
        j_k = f"gap_{int(g_um)}"
        v18_jobs.append((j_k, 40.0, 300.0, h0_g, 10.0, 3.0, 20261127, j_k in save_2d_keys))

    print(f"\n--- Running {len(v18_jobs)} Stage-3 (v18) 200x100 um 2D POM + PS-Underlayer Runs (4 x 8 = 32 cores) ---", flush=True)
    v18_res: Dict[str, Dict[str, object]] = {}

    def _do_v18(job):
        jk, tc, u, h0, c8, ps, rseed, keep_2d = job
        ve = v_evap_T_um_s(tc)
        end_s = round(200.0 / u + 2.45 * (h0 / ve) + 1.10, 2)
        wt, fin, cdir = run_moose("v18", f"v18/{jk}", make_v18_input(tc + 273.15, u, h0, end_s, md_oh, c8, ps, rseed), n_omp=8, need_exo=True)
        npz_out = (PROF_DIR / f"v18_2d_{jk}.npz") if keep_2d else None
        morph = extract_v18_fields_and_stats(cdir / "result.e", save_npz=npz_out)
        reg = classify_regime(fin["crystal_coverage"], fin["nematic_Sx"], morph["max_ribbon_length_x_um"])
        cov_pct = fin["crystal_coverage"] * 100.0
        sx_v = fin["nematic_Sx"]
        ps_u = morph["ps_under_crystal_mean_nm"]
        ext_r = morph["pom45_over_pom0_extinction_ratio"]
        print(
            f"  [v18 {jk:16s}] {wt:5.1f}s | cov={cov_pct:5.1f}% | Sx={sx_v:+.3f} | "
            f"PS_under_C8={ps_u:.2f} nm | POM45/POM0={ext_r:5.1f}x | {reg}",
            flush=True,
        )
        return jk, {"T_C": tc, "U_um_s": u, "h0_um": round(h0, 5), "ps_mg_ml": ps, "wall_s": wt, "final": fin, "morphology": morph, "regime": reg}

    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
        futs = [pool.submit(_do_v18, jb) for jb in v18_jobs]
        for f in concurrent.futures.as_completed(futs):
            jk, rec = f.result()
            v18_res[jk] = rec

    post_audit = verify_sealed_archive()

    # Check quantitative scientific gates confirming PS-bottom / C8-BTBT-top & 4 POM benchmarks:
    base_xy = v18_res["tu_T40_U300"]
    fast_xy = v18_res["tu_T40_U1000"]
    u250_sxs = [v18_res[f"rep_T40_U250_s{i}"]["final"]["nematic_Sx"] for i in (1, 2, 3)]
    u300_sxs = [v18_res[f"rep_T40_U300_s{i}"]["final"]["nematic_Sx"] for i in (1, 2, 3)]
    u250_exts = [v18_res[f"rep_T40_U250_s{i}"]["morphology"]["pom45_over_pom0_extinction_ratio"] for i in (1, 2, 3)]
    u300_exts = [v18_res[f"rep_T40_U300_s{i}"]["morphology"]["pom45_over_pom0_extinction_ratio"] for i in (1, 2, 3)]
    u300_lmaxs = [v18_res[f"rep_T40_U300_s{i}"]["morphology"]["max_ribbon_length_x_um"] for i in (1, 2, 3)]
    u300_covs = [v18_res[f"rep_T40_U300_s{i}"]["final"]["crystal_coverage"] for i in (1, 2, 3)]
    u300_cores = [v18_res[f"rep_T40_U300_s{i}"]["morphology"]["ribbon_core_10deg_extinction_ratio"] for i in (1, 2, 3)]

    u250_sx = float(np.mean(u250_sxs))
    u300_sx = float(np.mean(u300_sxs))
    u250_ext_mean = float(np.mean(u250_exts))
    u300_ext_mean = float(np.mean(u300_exts))
    u300_core_mean = float(np.mean(u300_cores))
    u300_ens_regime = classify_regime(float(np.mean(u300_covs)), u300_sx, float(np.mean(u300_lmaxs)))
    v18_res["tu_T40_U300"]["ensemble_3seed_regime"] = u300_ens_regime
    v18_res["tu_T40_U300"]["ensemble_3seed_mean_Sx"] = round(u300_sx, 4)
    v18_res["tu_T40_U300"]["ensemble_3seed_sd_Sx"] = round(float(np.std(u300_sxs, ddof=1)), 4)
    v18_res["tu_T40_U300"]["ensemble_3seed_mean_Lmax_um"] = round(float(np.mean(u300_lmaxs)), 2)
    v18_res["tu_T40_U300"]["ensemble_3seed_mean_POM45_over_POM0"] = round(u300_ext_mean, 2)

    nz_diff_pct = abs(v17_ablations["Nz32"]["crystal_C8_nm"] - v17_ablations["Nz64"]["crystal_C8_nm"]) / v17_ablations["Nz64"]["crystal_C8_nm"] * 100.0

    max_err_v16 = max(max(abs(m["volume_balance_error"]), abs(m["C8_balance_error"]), abs(m["PS_balance_error"])) for m in v16_res.values())
    max_err_v17 = max(max(abs(m["C8_balance_error"]), abs(m["PS_balance_error"]), abs(m["CB_balance_error"])) for m in v17_res.values())
    max_err_v18 = max(max(abs(r["final"]["C8_balance_error"]), abs(r["final"]["PS_balance_error"]), abs(r["final"]["CB_balance_error"])) for r in v18_res.values())

    summary = {
        "suite": "C8-BTBT : PS-192k : Chlorobenzene Zero-Tuning MD -> MOOSE (v16 -> v17 -> v18) Bilayer & 4-POM Verification",
        "sealed_archive_audit_pre": pre_audit,
        "sealed_archive_audit_post": post_audit,
        "zero_tuning_md_parameters": md_oh,
        "v16_meniscus_results": v16_res,
        "v17_vertical_bilayer_results": v17_res,
        "v17_grid_and_mechanism_ablations": v17_ablations,
        "v18_2d_pom_and_underlayer_results": v18_res,
        "key_benchmarks": {
            "baseline_40C_300ums_top_C8_crystal_nm": round(b_v17["crystal_C8_nm"], 3),
            "baseline_40C_300ums_bottom_PS_layer_nm": round(b_v17["liquid_L_nm"], 3),
            "baseline_40C_300ums_bottom_PS_purity": round(b_v17["bottom_PS_purity"], 4),
            "baseline_40C_300ums_C8_centroid_z_nm": round(b_v17["total_C8_centroid_nm"], 3),
            "baseline_40C_300ums_PS_centroid_z_nm": round(b_v17["PS_centroid_nm"], 3),
            "v18_2D_PS_under_C8_crystal_nm": base_xy["morphology"]["ps_under_crystal_mean_nm"],
            "v18_U250_3seed_mean_Sx": round(u250_sx, 4),
            "v18_U300_3seed_mean_Sx": round(u300_sx, 4),
            "v18_U250_3seed_mean_POM45_over_POM0": round(u250_ext_mean, 2),
            "v18_U300_3seed_mean_POM45_over_POM0": round(u300_ext_mean, 2),
            "v18_U300_ribbon_core_10deg_POM45_over_POM0": round(u300_core_mean, 2),
            "v18_U1000_polycrystal_POM45_over_POM0": fast_xy["morphology"]["pom45_over_pom0_extinction_ratio"],
            "Nz32_vs_Nz64_rel_diff_pct": round(nz_diff_pct, 4),
        },
        "gate_checks": {
            "moose_archive_untouched": post_audit["moose_repo_git_clean"],
            "mass_conservation_v16_v17_v18": (max_err_v16 < 1e-7) and (max_err_v17 < 1e-10) and (max_err_v18 < 1e-11),
            "PS_bottom_C8_top_verified_1D_and_2D": (
                b_v17["total_C8_centroid_nm"] > 3.0 * b_v17["PS_centroid_nm"]
                and b_v17["bottom_PS_purity"] > 0.90
                and 9.5 <= b_v17["crystal_C8_nm"] <= 11.2
                and 3.2 <= base_xy["morphology"]["ps_under_crystal_mean_nm"] <= 4.0
            ),
            "crossed_polarizer_POM_extinction_and_alignment": (
                u250_sx > 0.75
                and u300_sx > 0.65
                and u300_ext_mean > 2.5 * fast_xy["morphology"]["pom45_over_pom0_extinction_ratio"]
                and u300_core_mean > 15.0
                and u300_ens_regime == "aligned_ribbon_window"
            ),
            "vertical_Nz_grid_converged_lt_0p2pct": nz_diff_pct < 0.20,
            "blade_gap_10um_is_hydrodynamic_saddle_minimum": (
                v17_res["T40_U300_g5_ps3"]["total_height_nm"] > v17_res["T40_U300_g10_ps3"]["total_height_nm"]
                and v17_res["T40_U300_g50_ps3"]["total_height_nm"] > v17_res["T40_U300_g10_ps3"]["total_height_nm"]
            ),
        },
        "total_walltime_seconds": round(time.perf_counter() - t_start, 1),
    }
    summary["all_gates_passed"] = all(summary["gate_checks"].values())
    (HERE / "c8_pom_ps_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    tot_s = summary["total_walltime_seconds"]
    gp = summary["all_gates_passed"]
    print(f"\n=== C8-BTBT POM & PS-Bottom/C8-Top Suite COMPLETE in {tot_s}s | all_gates_passed={gp} ===", flush=True)


if __name__ == "__main__":
    main()
