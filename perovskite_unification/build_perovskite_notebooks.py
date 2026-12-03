#!/usr/bin/env python3
"""
Builds and executes the four Phase II reproducible Jupyter notebooks:
  - p1_cosolvent_transport/MD_P1_Cosolvent_and_Transport.ipynb
  - p2_adduct_interfacial_pmf/MD_P2_Adduct_and_SiO2_PMFs.ipynb
  - p3_iodoplumbate_shear/MD_P3_Iodoplumbate_and_Shear.ipynb
  - p4_perovskite_closure/MD_P4_Perovskite_Unification.ipynb
"""

from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path
from typing import Dict, List


PEROV_DIR = Path(__file__).resolve().parent


def make_nb(cells: List[Dict[str, object]]) -> Dict[str, object]:
    return {
        "cells": cells,
        "metadata": {
            "kernelspec": {"display_name": "Python 3", "language": "python", "name": "python3"},
            "language_info": {"name": "python", "version": "3.11"},
        },
        "nbformat": 4,
        "nbformat_minor": 5,
    }


def md_cell(text: str) -> Dict[str, object]:
    return {"cell_type": "markdown", "metadata": {}, "source": [line + "\n" for line in text.strip().splitlines()]}


def code_cell(code: str) -> Dict[str, object]:
    return {
        "cell_type": "code",
        "execution_count": None,
        "metadata": {},
        "outputs": [],
        "source": [line + "\n" for line in code.strip().splitlines()],
    }


def build_all_notebooks() -> List[Path]:
    nbs: List[Path] = []

    # 1. Stage P1 Notebook
    p1_nb = PEROV_DIR / "p1_cosolvent_transport" / "MD_P1_Cosolvent_and_Transport.ipynb"
    p1_nb.write_text(
        json.dumps(
            make_nb(
                [
                    md_cell(
                        "# Stage P1: Halide Perovskite Cosolvent Bulk Thermodynamics, `LJPME` Surface Tension & Solvated `Pb` Transport\n\n"
                        "Evaluates explicit-solvent `OpenFF 2.1.0 + AM1-BCC + ECC` properties for `DMF`, `DMSO`, `4:1 DMF:DMSO`, and `GBL` at `55 °C` and `100 °C`, "
                        "microcanonical `NVE` transverse-current shear viscosity $\\eta_0(T)$, exact `LJPME` liquid–vapor surface tension $\\gamma_{\\mathrm{LV}}(T)$, "
                        "and Yeh–Hummer calibrated solvated `MAPbI₃` diffusivity $D_{\\mathrm{Pb}}^{\\mathrm{cal}}(T)$."
                    ),
                    code_cell(
                        "import json\n"
                        "from pathlib import Path\n"
                        "from IPython.display import Image, display\n\n"
                        "s = json.loads(Path('p1_summary.json').read_text())\n"
                        "print('Stage:', s['stage'])\n"
                        "print('Cumulative GPU walltime (s):', s['cumulative_gpu_walltime_seconds'])\n"
                        "for k, d in s['bulk_solvents'].items():\n"
                        "    b55 = d['55C']\n"
                        "    print(f\"{k:14s} 55C: rho={b55['density_g_cm3_mean']:.4f} g/cm3 ({b55['density_rel_error_pct']:+.2f}%), \"\n"
                        "          f\"dH_vap={b55['dH_vap_kJ_mol']:.1f} kJ/mol, eta0={b55['viscosity_eta0_mPas_mean']:.3f} mPa*s\")\n"
                        "print('\\nLJPME Slabs:')\n"
                        "for k, v in s['liquid_vapor_slabs'].items():\n"
                        "    print(f\"  {k:20s}: gamma_LV = {v['gamma_LV_LJPME_mN_m_mean']:.2f} +- {v['gamma_LV_LJPME_mN_m_sem']:.2f} mN/m\")\n"
                        "print('\\nDilute MAPbI3 Transport:')\n"
                        "for k, v in s['dilute_mapbi3_transport'].items():\n"
                        "    print(f\"  {k:20s}: D_Pb(cal) = {v['D_Pb_visc_calibrated_um2_s_mean']:.1f} +- {v['D_Pb_visc_calibrated_um2_s_sd']:.1f} um2/s, \"\n"
                        "          f\"R_h = {v['Rh_solvated_complex_nm']:.2f} nm, CN = {v['first_shell_CN']}\")"
                    ),
                    code_cell("display(Image(filename='figures/md_p1_cosolvent_and_transport.png', width=820))"),
                ]
            ),
            indent=2,
        ),
        encoding="utf-8",
    )
    nbs.append(p1_nb)

    # 2. Stage P2 Notebook
    p2_nb = PEROV_DIR / "p2_adduct_interfacial_pmf" / "MD_P2_Adduct_and_SiO2_PMFs.ipynb"
    p2_nb.write_text(
        json.dumps(
            make_nb(
                [
                    md_cell(
                        "# Stage P2: Multi-Replica Inner-Sphere Adduct Coordination & `SiO₂` Substrate PMFs (`270` GPU Windows)\n\n"
                        "Quantifies 3D radial inner-sphere desolvation barriers (with exact $+2 k_B T \\ln r$ spherical Jacobian) for "
                        "`Pb²⁺···O(DMSO)`, `Pb²⁺···O(DMF)`, `Pb²⁺···O(GBL)`, and `Pb²⁺···I⁻`, plus `≡Si–OH` vs `≡Si–OCH₃` substrate affinity."
                    ),
                    code_cell(
                        "import json\n"
                        "from pathlib import Path\n"
                        "from IPython.display import Image, display\n\n"
                        "s = json.loads(Path('p2_summary.json').read_text())\n"
                        "print('Total umbrella windows:', s['total_umbrella_simulations'], '| all_gates_passed:', s['all_gates_passed'])\n"
                        "for k, t in s['tracks'].items():\n"
                        "    if 'dG_desolv_barrier_kJ_mol' in t:\n"
                        "        print(f\"  {k:16s}: r_min={t['r_min_nm']:.3f} nm, W_min={t['W_min_kT']:+.2f} kT, \"\n"
                        "              f\"dG_act={t['dG_desolv_barrier_kJ_mol']:.2f} kJ/mol (E/R={t['E_adduct_over_R_K']:.0f} K), ov_min={t['min_adjacent_overlap']:.3f}\")\n"
                        "    else:\n"
                        "        print(f\"  {k:16s}: xi_min={t['adsorption_min_xi_nm']:.3f} nm, W_ads={t['W_ads_min_kT']:+.2f} kT, ov_min={t['min_adjacent_overlap']:.3f}\")\n"
                        "print('\\nUpscaled continuum adduct parameters:', json.dumps(s['upscaled_adduct_and_wetting_parameters'], indent=2))"
                    ),
                    code_cell("display(Image(filename='figures/md_p2_adduct_and_sio2_pmfs.png', width=820))"),
                ]
            ),
            indent=2,
        ),
        encoding="utf-8",
    )
    nbs.append(p2_nb)

    # 3. Stage P3 Notebook
    p3_nb = PEROV_DIR / "p3_iodoplumbate_shear" / "MD_P3_Iodoplumbate_and_Shear.ipynb"
    p3_nb.write_text(
        json.dumps(
            make_nb(
                [
                    md_cell(
                        "# Stage P3: Concentrated `MAPbI₃` Polynuclear Clustering & Explicit-Wall Couette Shear MD\n\n"
                        "Demonstrates atomistically why octahedral `[PbI_x(solv)_{6-x}]` complexes have a much smaller Jeffery shape factor "
                        "$\\beta_{\\mathrm{Jeffery}}$ than rod-like `C8-BTBT` oligomers and therefore resist flat-blade hydrodynamic alignment."
                    ),
                    code_cell(
                        "import json\n"
                        "from pathlib import Path\n"
                        "from IPython.display import Image, display\n\n"
                        "s = json.loads(Path('p3_summary.json').read_text())\n"
                        "print('all_gates_passed:', s['all_gates_passed'])\n"
                        "print('Upscaled cluster & shear parameters:', json.dumps(s['upscaled_cluster_and_alignment_parameters'], indent=2))\n"
                        "for row in s['couette_shear_nemd']['shear_sweep']:\n"
                        "    print(f\"  gd={row['imposed_gamma_dot_ps_inv']*1000:5.1f} ns^-1 -> S2x={row['S2x_mean']:+.3f}+-{row['S2x_sem']:.3f}, \"\n"
                        "          f\"S4x={row['S4x_mean']:+.3f}+-{row['S4x_sem']:.3f} (vel R2={row['velocity_profile_r2']:.4f})\")"
                    ),
                    code_cell("display(Image(filename='figures/md_p3_iodoplumbate_and_shear.png', width=820))"),
                ]
            ),
            indent=2,
        ),
        encoding="utf-8",
    )
    nbs.append(p3_nb)

    # 4. Stage P4 Notebook
    p4_nb = PEROV_DIR / "p4_perovskite_closure" / "MD_P4_Perovskite_Unification.ipynb"
    p4_nb.write_text(
        json.dumps(
            make_nb(
                [
                    md_cell(
                        "# Stage P4: Zero-Tuning Perovskite Continuum Closure (`MOOSE v19`) & Organic–Inorganic Grand Unification\n\n"
                        "Injects parameter-free `Stages P1–P3` all-atom MD observables directly into the immutable sealed `coating_universal_v19` "
                        "solver (`symmetry_fold = 4`), proving both thermal adduct pinhole suppression (`55 -> 100 °C`) and single-crystal domain "
                        "selection in a `40 μm` geometric necking microchannel."
                    ),
                    code_cell(
                        "import json\n"
                        "from pathlib import Path\n"
                        "from IPython.display import Image, display\n\n"
                        "s = json.loads(Path('p4_summary.json').read_text())\n"
                        "print('all_gates_passed:', s['all_gates_passed'])\n"
                        "print('Sealed archive audit (post):', s['sealed_archive_audit_post'])\n"
                        "print('Mechanistic ratios:', s['key_mechanistic_ratios'])\n"
                        "for k, m in s['v19_perovskite_results'].items():\n"
                        "    print(f\"  {k:24s}: cov={m['crystal_coverage']:.3f}, pinhole={m['mean_pinhole_risk']:.4f}, \"\n"
                        "          f\"grains={int(m['nucleated_grains']):2d}, |S4_dom|={m['intrinsic_domain_S4']:.3f}\")"
                    ),
                    code_cell("display(Image(filename='figures/md_p4_perovskite_and_unification.png', width=820))"),
                ]
            ),
            indent=2,
        ),
        encoding="utf-8",
    )
    nbs.append(p4_nb)
    return nbs


def main() -> None:
    nbs = build_all_notebooks()
    if "--execute" in sys.argv:
        for nb in nbs:
            print(f"Executing {nb.relative_to(PEROV_DIR)} ...", flush=True)
            subprocess.run(
                [
                    sys.executable,
                    "-m",
                    "jupyter",
                    "nbconvert",
                    "--to",
                    "notebook",
                    "--execute",
                    "--inplace",
                    "--ExecutePreprocessor.timeout=300",
                    nb.name,
                ],
                cwd=nb.parent,
                check=True,
            )
            print(f"  [OK] {nb.name}", flush=True)


if __name__ == "__main__":
    main()
