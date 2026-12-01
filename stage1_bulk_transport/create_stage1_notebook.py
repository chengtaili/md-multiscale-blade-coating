#!/usr/bin/env python3
"""Generate and execute `MD_Stage1_Bulk_and_Transport.ipynb` from real Stage 1 GPU MD outputs."""

from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path


def make_cell(cell_type: str, source: str) -> dict:
    c = {
        "cell_type": cell_type,
        "metadata": {},
        "source": [line + "\n" for line in source.strip("\n").splitlines()],
    }
    if cell_type == "code":
        c["execution_count"] = None
        c["outputs"] = []
    return c


def main() -> None:
    base = Path(__file__).resolve().parent
    nb_path = base / "MD_Stage1_Bulk_and_Transport.ipynb"

    cells = [
        make_cell(
            "markdown",
            """# Stage 1: All-Atom Explicit-Solvent GPU MD — Bulk Chlorobenzene, `LJPME` Surface Tension & Yeh–Hummer / Zimm Solute Transport

**Force Field & Hardware**: `OpenFF 2.1.0 ("Sage")` + `AM1-BCC` (`AmberTools sqm` / `NAGL ELF10`) on `NVIDIA GeForce RTX 4090` (`OpenMM 8.2 CUDA`, mixed precision).""",
        ),
        make_cell(
            "code",
            """import json
from pathlib import Path
import pandas as pd
from IPython.display import Image, display

s0 = json.loads(Path("../stage0_topologies/stage0_gate_report.json").read_text())
s1 = json.loads(Path("stage1_summary.json").read_text())
print("Stage 0 gates passed:", s0["all_gates_passed"], "| RTX 4090 benchmark:", s0["cuda_benchmark"]["throughput_ns_per_day"], "ns/day")
print("Stage 1 gates passed:", s1["all_gates_passed"], "| Cumulative GPU walltime:", s1["cumulative_gpu_walltime_seconds"], "s")""",
        ),
        make_cell(
            "code",
            """# 1. Pure Chlorobenzene Bulk Density, Enthalpy of Vaporization & Viscosity (30-60 C)
rows_cb = []
for k, v in s1["pure_chlorobenzene"].items():
    rows_cb.append({
        "T (C)": v["temperature_C"],
        "rho_MD (g/cm3)": f"{v['density_g_cm3_mean']:.4f} +- {v['density_g_cm3_sem']:.4f}",
        "rho_exp (g/cm3)": v["density_exp_g_cm3"],
        "Error (%)": v["density_rel_error_pct"],
        "dH_vap (kJ/mol)": v["dH_vap_kJ_mol"],
        "eta0_MD (mPa*s)": f"{v['viscosity_eta0_mPas_mean']:.3f} +- {v['viscosity_eta0_mPas_sd']:.3f}",
        "eta0_exp (mPa*s)": v["viscosity_exp_mPas"],
        "D_CB_inf (um2/s)": f"{v['D_self_inf_um2_s_mean']:.0f} +- {v['D_self_inf_um2_s_sd']:.0f}",
    })
display(pd.DataFrame(rows_cb))

lv = s1["liquid_vapor_surface_tension"]
print(f"LJPME Surface Tension 40 C: {lv['40C']['gamma_LV_LJPME_mN_m_mean']:.2f} +- {lv['40C']['gamma_LV_LJPME_mN_m_sem']:.2f} mN/m (exp {lv['40C']['gamma_LV_exp_mN_m']} mN/m)")
print(f"LJPME Surface Tension 60 C: {lv['60C']['gamma_LV_LJPME_mN_m_mean']:.2f} +- {lv['60C']['gamma_LV_LJPME_mN_m_sem']:.2f} mN/m (exp {lv['60C']['gamma_LV_exp_mN_m']} mN/m)")""",
        ),
        make_cell(
            "code",
            """# 2. Dilute Solute Yeh-Hummer Transport & Two-Regime Kuhn-Zimm Scaling to Mw = 192,000
rows_sol = []
for name, d in s1["dilute_transport_40C"].items():
    rows_sol.append({
        "Solute": name,
        "Atoms": d["total_atoms"],
        "Box L (nm)": d["mean_box_L_nm"],
        "Rg (nm)": f"{d['Rg_nm_mean']:.3f} +- {d['Rg_nm_sd']:.3f}",
        "D_PBC (um2/s)": d["D_PBC_um2_s_mean"],
        "Yeh-Hummer +dD": d["D_YH_corr_um2_s"],
        "D_inf_MD (um2/s)": f"{d['D_inf_MD_um2_s_mean']:.1f} +- {d['D_inf_MD_um2_s_sd']:.1f}",
        "D_inf_visc_cal (um2/s)": f"{d['D_inf_visc_calibrated_um2_s_mean']:.1f} +- {d['D_inf_visc_calibrated_um2_s_sd']:.1f}",
        "Ensemble MSD R2": d["msd_ensemble_r2"],
    })
display(pd.DataFrame(rows_sol))
print("Upscaled Multiscale Parameters at 40 C:")
print(json.dumps(s1["multiscale_upscaled_parameters_40C"], indent=2))""",
        ),
        make_cell(
            "code",
            """display(Image(filename="figures/md_stage1_bulk_and_zimm.png", width=850))""",
        ),
    ]

    nb = {
        "cells": cells,
        "metadata": {
            "kernelspec": {"display_name": "Python 3", "language": "python", "name": "python3"},
            "language_info": {"name": "python", "version": "3.11"},
        },
        "nbformat": 4,
        "nbformat_minor": 5,
    }
    nb_path.write_text(json.dumps(nb, indent=2), encoding="utf-8")

    jup = Path(sys.executable).resolve().parent / "jupyter"
    subprocess.run(
        [str(jup), "nbconvert", "--to", "notebook", "--execute", "--inplace", str(nb_path)],
        cwd=base,
        check=True,
    )
    print(f"Executed {nb_path.name} cleanly!")


if __name__ == "__main__":
    main()
