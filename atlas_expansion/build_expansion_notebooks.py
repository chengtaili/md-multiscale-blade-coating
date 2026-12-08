#!/usr/bin/env python3
"""
Builds and executes the four Phase III (6-Family Atlas Expansion) Jupyter notebooks:
  - e1_multisolvent_transport/MD_E1_Expansion_Solvents_and_Transport.ipynb
  - e2_interfacial_chelation_pmf/MD_E2_Cross_Symmetry_PMFs.ipynb
  - e3_clustering_and_shear/MD_E3_Clustering_and_Shear.ipynb
  - e4_six_family_closure/MD_E4_Six_Family_Grand_Atlas.ipynb
"""

from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path
from typing import Dict, List


EXP_DIR = Path(__file__).resolve().parent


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
    return {"cell_type": "code", "execution_count": None, "metadata": {}, "outputs": [], "source": [line + "\n" for line in code.strip().splitlines()]}


def build_all_notebooks() -> List[Path]:
    nbs: List[Path] = []

    nb1 = EXP_DIR / "e1_multisolvent_transport" / "MD_E1_Expansion_Solvents_and_Transport.ipynb"
    nb1.write_text(
        json.dumps(
            make_nb([
                md_cell("# Stage E1: Aromatic (`Toluene`), Alkoxyethanol (`2-ME + MEA`) & Hot-`DMSO` Bulk Properties, `LJPME` Tension & Transport"),
                code_cell(
                    "import json\nfrom pathlib import Path\nfrom IPython.display import Image, display\n\n"
                    "s = json.loads(Path('e1_summary.json').read_text())\n"
                    "print('all_gates_passed:', s['all_gates_passed'], '| GPU walltime (s):', s['cumulative_gpu_walltime_seconds'])\n"
                    "print('PS Zimm extrapolation in Toluene (45 C):', s['ps_zimm_extrapolation_toluene_45C'])\n"
                    "for k, v in s['solute_and_polymer_transport'].items():\n"
                    "    print(f\"  {k:22s}: D_cal = {v['D_visc_calibrated_um2_s_mean']:6.1f} +- {v['D_visc_calibrated_um2_s_sd']:5.1f} um2/s, R2={v['ensemble_msd_r2']:.4f}\")"
                ),
                code_cell("display(Image(filename='figures/md_e1_expansion_solvents_and_transport.png', width=820))"),
            ]),
            indent=2,
        ),
        encoding="utf-8",
    )
    nbs.append(nb1)

    nb2 = EXP_DIR / "e2_interfacial_chelation_pmf" / "MD_E2_Cross_Symmetry_PMFs.ipynb"
    nb2.write_text(
        json.dumps(
            make_nb([
                md_cell("# Stage E2: `288`-Window Cross-Symmetry Coordination, `Zn–MEA` Chelation & `TIPS-Pentacene` Interfacial PMFs"),
                code_cell(
                    "import json\nfrom pathlib import Path\nfrom IPython.display import Image, display\n\n"
                    "s = json.loads(Path('e2_summary.json').read_text())\n"
                    "print('Total umbrella windows:', s['total_umbrella_simulations'], '| all_gates_passed:', s['all_gates_passed'])\n"
                    "print('Upscaled continuum parameters:', json.dumps(s['upscaled_continuum_parameters'], indent=2))"
                ),
                code_cell("display(Image(filename='figures/md_e2_cross_symmetry_pmfs.png', width=820))"),
            ]),
            indent=2,
        ),
        encoding="utf-8",
    )
    nbs.append(nb2)

    nb3 = EXP_DIR / "e3_clustering_and_shear" / "MD_E3_Clustering_and_Shear.ipynb"
    nb3.write_text(
        json.dumps(
            make_nb([
                md_cell("# Stage E3: Brickwork `TIPS-Pentacene`, Bromoplumbate `CsPbBr₃` & Acetate-Bridged `ZnO` Sol-Gel Clustering & Shear"),
                code_cell(
                    "import json\nfrom pathlib import Path\nfrom IPython.display import Image, display\n\n"
                    "s = json.loads(Path('e3_summary.json').read_text())\n"
                    "print('all_gates_passed:', s['all_gates_passed'])\n"
                    "print('Upscaled anisotropy parameters:', json.dumps(s['upscaled_anisotropy_parameters'], indent=2))"
                ),
                code_cell("display(Image(filename='figures/md_e3_cross_symmetry_shear.png', width=820))"),
            ]),
            indent=2,
        ),
        encoding="utf-8",
    )
    nbs.append(nb3)

    nb4 = EXP_DIR / "e4_six_family_closure" / "MD_E4_Six_Family_Grand_Atlas.ipynb"
    nb4.write_text(
        json.dumps(
            make_nb([
                md_cell("# Stage E4: Complete Six-Family Zero-Tuning Continuum Closure (`m = 2, 4, 6`) & Master Atlas"),
                code_cell(
                    "import json\nfrom pathlib import Path\nfrom IPython.display import Image, display\n\n"
                    "s = json.loads(Path('e4_summary.json').read_text())\n"
                    "print('all_gates_passed:', s['all_gates_passed'])\n"
                    "print('Six-Family Master Atlas:', json.dumps(s['six_family_master_atlas'], indent=2))"
                ),
                code_cell("display(Image(filename='figures/md_e4_six_family_grand_atlas.png', width=820))"),
            ]),
            indent=2,
        ),
        encoding="utf-8",
    )
    nbs.append(nb4)
    return nbs


def main() -> None:
    nbs = build_all_notebooks()
    if "--execute" in sys.argv:
        for nb in nbs:
            print(f"Executing {nb.relative_to(EXP_DIR)} ...", flush=True)
            subprocess.run(
                [sys.executable, "-m", "jupyter", "nbconvert", "--to", "notebook", "--execute", "--inplace", "--ExecutePreprocessor.timeout=300", nb.name],
                cwd=nb.parent,
                check=True,
            )
            print(f"  [OK] {nb.name}", flush=True)


if __name__ == "__main__":
    main()
