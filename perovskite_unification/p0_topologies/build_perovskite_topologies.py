#!/usr/bin/env python3
"""
Stage P0: Halide Perovskite Precursor Solution Topologies (AM1-BCC + Electronic Continuum Correction).

Builds and validates all-atom explicit-solvent OpenMM templates for Inorganic/Hybrid Perovskite
solution shearing (`MAPbI3` in `DMF`, `DMSO`, and `GBL`):
  1. `DMF`  (N,N-dimethylformamide, C3H7NO, 12 atoms, OpenFF 2.1.0 + sqm AM1-BCC)
  2. `DMSO` (dimethyl sulfoxide, C2H6OS, 10 atoms, OpenFF 2.1.0 + sqm AM1-BCC)
  3. `GBL`  (gamma-butyrolactone, C4H6O2, 12 atoms, OpenFF 2.1.0 + sqm AM1-BCC)
  4. `MA_ECC` (methylammonium cation CH3NH3+, 8 atoms, sqm AM1-BCC scaled by s_ECC = 0.75 -> +0.75 e)
  5. `PB_ECC` (divalent lead Pb2+, 1 atom, Li-Merz 12-6 LJ + ECC charge +1.50 e)
  6. `I_ECC`  (iodide anion I-, 1 atom, Joung-Cheatham/Merz 12-6 LJ + ECC charge -0.75 e)

Executes a 300-ps explicit-solvent GPU MD coordination verification of `MAPbI3` in `4:1 DMF:DMSO`
on `RTX 4090` to verify numerical stability at `dt = 2.0 fs` and physical `Pb-O` (~0.24 nm) and
`Pb-I` (~0.31-0.33 nm) inner-sphere coordination distances against EXAFS benchmarks.
"""

from __future__ import annotations

import json
import math
import os
import shutil
import subprocess
import sys
import tempfile
import time
from pathlib import Path
from typing import Dict, List, Tuple

_ENV_BIN = str(Path(sys.executable).resolve().parent)
if _ENV_BIN not in os.environ.get("PATH", "").split(os.pathsep):
    os.environ["PATH"] = _ENV_BIN + os.pathsep + os.environ.get("PATH", "")
os.environ.setdefault("AMBERHOME", str(Path(sys.executable).resolve().parent.parent))

import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem, rdMolDescriptors

import openmm as mm
from openmm import app, unit
from openff.toolkit import ForceField, Molecule, Topology

P0_DIR = Path(__file__).resolve().parent
PEROV_ROOT = P0_DIR.parent
PROJECT_ROOT = PEROV_ROOT.parent
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from common.openmm_templater import build_tiled_openmm_system, load_mol_template

MOL_DIR = P0_DIR / "molecules"
S_ECC = 0.75  # Electronic Continuum Correction 1/sqrt(eps_inf) for polarizable PbI_n in DMF/DMSO


def _build_rdkit_3d(smiles: str, expected_formula: str, seed: int = 20261202) -> Chem.Mol:
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise RuntimeError(f"Failed to parse SMILES: {smiles}")
    mol = Chem.AddHs(mol)
    formula = rdMolDescriptors.CalcMolFormula(mol)
    if formula != expected_formula:
        raise ValueError(f"Formula mismatch for {smiles}: {formula} != {expected_formula}")
    params = AllChem.ETKDGv3()
    params.randomSeed = seed
    AllChem.EmbedMolecule(mol, params)
    AllChem.MMFFOptimizeMolecule(mol, mmffVariant="MMFF94s", maxIters=1000)
    return mol


def _dipole_debye(coords_nm: np.ndarray, charges_e: np.ndarray) -> float:
    # 1 e * nm = 48.032047 Debye
    com = coords_nm.mean(axis=0)
    dip_vec = np.sum((coords_nm - com[None, :]) * charges_e[:, None], axis=0) * 48.032047
    return float(np.linalg.norm(dip_vec))


def parameterize_openff_species(
    name: str,
    smiles: str,
    expected_formula: str,
    ff: ForceField,
    charge_scale: float = 1.0,
    expected_net_q: float = 0.0,
    landmarks: Dict[str, object] | None = None,
) -> Dict[str, object]:
    MOL_DIR.mkdir(parents=True, exist_ok=True)
    rdmol = _build_rdkit_3d(smiles, expected_formula, seed=20261202 + len(name))
    off_mol = Molecule.from_rdkit(rdmol, allow_undefined_stereo=True)
    off_mol.assign_partial_charges(partial_charge_method="am1bcc")

    top_off = Topology.from_molecules([off_mol])
    sys_omm = ff.create_openmm_system(top_off)

    nb = next(sys_omm.getForce(i) for i in range(sys_omm.getNumForces()) if isinstance(sys_omm.getForce(i), mm.NonbondedForce))
    nb.setNonbondedMethod(mm.NonbondedForce.NoCutoff)

    n_a = sys_omm.getNumParticles()
    raw_qs = []
    for i in range(n_a):
        q, sig, eps = nb.getParticleParameters(i)
        q_val = q.value_in_unit(unit.elementary_charge) * charge_scale
        raw_qs.append(q_val)
    # Enforce exact target net charge to 1e-15 e
    q_corr = (expected_net_q - float(np.sum(raw_qs))) / n_a
    scaled_qs = [q_v + q_corr for q_v in raw_qs]
    for i, q_new in enumerate(scaled_qs):
        _, sig, eps = nb.getParticleParameters(i)
        nb.setParticleParameters(i, q_new * unit.elementary_charge, sig, eps)

    # Also scale 1-4 electrostatic exceptions by charge_scale^2!
    if abs(charge_scale - 1.0) > 1e-12:
        s2 = charge_scale * charge_scale
        for ex_i in range(nb.getNumExceptions()):
            p1, p2, qq, ss, ee = nb.getExceptionParameters(ex_i)
            nb.setExceptionParameters(ex_i, p1, p2, qq * s2, ss, ee)

    conf = rdmol.GetConformer(0)
    coords_nm = np.array([list(conf.GetAtomPosition(i)) for i in range(n_a)], dtype=float) * 0.1
    coords_nm -= coords_nm.mean(axis=0)

    top_omm = app.Topology()
    ch = top_omm.addChain("A")
    res = top_omm.addResidue(name[:3].upper(), ch)
    elem_counts: Dict[str, int] = {}
    omm_atoms = []
    for a in rdmol.GetAtoms():
        sym = a.GetSymbol()
        cnt = elem_counts.get(sym, 0)
        elem_counts[sym] = cnt + 1
        aname = f"{sym.upper()}{cnt:02d}"[:4]
        omm_atoms.append(top_omm.addAtom(aname, app.Element.getByAtomicNumber(a.GetAtomicNum()), res))
    for b in rdmol.GetBonds():
        top_omm.addBond(omm_atoms[b.GetBeginAtomIdx()], omm_atoms[b.GetEndAtomIdx()])

    pdb_path = MOL_DIR / f"{name}.pdb"
    with open(pdb_path, "w", encoding="utf-8") as fh:
        app.PDBFile.writeFile(top_omm, coords_nm * unit.nanometer, fh)

    Chem.MolToMolFile(rdmol, str(MOL_DIR / f"{name}.sdf"))
    (MOL_DIR / f"{name}_system.xml").write_text(mm.XmlSerializer.serialize(sys_omm), encoding="utf-8")

    # Auto-detect coordinating oxygen index for solvents
    lm = dict(landmarks or {})
    for a in rdmol.GetAtoms():
        if a.GetAtomicNum() == 8:
            # For GBL, distinguish carbonyl C=O (degree 1) from ring ester -O- (degree 2)
            if a.GetDegree() == 1:
                lm["coord_oxygen_idx"] = int(a.GetIdx())
                lm["coord_oxygen_q_e"] = round(float(scaled_qs[a.GetIdx()]), 5)

    q_arr = np.asarray(scaled_qs, dtype=float)
    meta = {
        "name": name,
        "smiles": smiles,
        "formula": expected_formula,
        "n_atoms": n_a,
        "charge_scale": charge_scale,
        "net_charge_e": float(np.sum(q_arr)),
        "dipole_D": round(_dipole_debye(coords_nm, q_arr), 3) if abs(expected_net_q) < 1e-6 else None,
        "partial_charges_e": [round(float(x), 6) for x in q_arr],
        "landmarks": lm,
    }
    (MOL_DIR / f"{name}.json").write_text(json.dumps(meta, indent=2), encoding="utf-8")
    print(
        f"  [Built {name}] formula={expected_formula}, n_atoms={n_a}, net_q={meta['net_charge_e']:+.2e} e, "
        f"O_coord_q={lm.get('coord_oxygen_q_e')}, dipole={meta['dipole_D']} D",
        flush=True,
    )
    return meta


def build_monatomic_ion_template(
    name: str,
    symbol: str,
    atomic_num: int,
    mass_da: float,
    charge_e: float,
    sigma_nm: float,
    epsilon_kj_mol: float,
    source_ref: str,
) -> Dict[str, object]:
    MOL_DIR.mkdir(parents=True, exist_ok=True)
    sys_ion = mm.System()
    sys_ion.addParticle(mass_da * unit.dalton)
    nb = mm.NonbondedForce()
    nb.setNonbondedMethod(mm.NonbondedForce.NoCutoff)
    nb.addParticle(
        charge_e * unit.elementary_charge,
        sigma_nm * unit.nanometer,
        epsilon_kj_mol * unit.kilojoules_per_mole,
    )
    sys_ion.addForce(nb)
    sys_ion.addForce(mm.HarmonicBondForce())
    sys_ion.addForce(mm.HarmonicAngleForce())
    sys_ion.addForce(mm.PeriodicTorsionForce())

    top = app.Topology()
    ch = top.addChain("I")
    res = top.addResidue(name[:3].upper(), ch)
    top.addAtom(symbol.upper(), app.Element.getByAtomicNumber(atomic_num), res)

    pdb_path = MOL_DIR / f"{name}.pdb"
    with open(pdb_path, "w", encoding="utf-8") as fh:
        app.PDBFile.writeFile(top, np.zeros((1, 3)) * unit.nanometer, fh)
    (MOL_DIR / f"{name}_system.xml").write_text(mm.XmlSerializer.serialize(sys_ion), encoding="utf-8")

    meta = {
        "name": name,
        "symbol": symbol,
        "atomic_number": atomic_num,
        "n_atoms": 1,
        "mass_da": mass_da,
        "net_charge_e": charge_e,
        "sigma_nm": sigma_nm,
        "epsilon_kj_mol": epsilon_kj_mol,
        "parameter_source": source_ref,
    }
    (MOL_DIR / f"{name}.json").write_text(json.dumps(meta, indent=2), encoding="utf-8")
    print(
        f"  [Built {name}] q={charge_e:+.3f} e, sigma={sigma_nm:.4f} nm, eps={epsilon_kj_mol:.3f} kJ/mol",
        flush=True,
    )
    return meta


def verify_coordination_shell_gpu() -> Dict[str, object]:
    """
    Run a 300-ps explicit-solvent GPU MD validation of 2 MAPbI3 formula units in 240 DMF + 60 DMSO
    (4:1 DMF:DMSO) at 55 C (328.15 K, dt = 2.0 fs) to verify numerical stability and measure
    equilibrium Pb-O(DMSO), Pb-O(DMF), and Pb-I first-shell coordination peaks.
    """
    t0 = time.perf_counter()
    dmf = load_mol_template(MOL_DIR, "DMF")
    dmso = load_mol_template(MOL_DIR, "DMSO")
    ma = load_mol_template(MOL_DIR, "MA_ECC")
    pb = load_mol_template(MOL_DIR, "PB_ECC")
    iod = load_mol_template(MOL_DIR, "I_ECC")

    n_pb, n_ma, n_i = 2, 2, 6
    n_dmf, n_dmso = 200, 50
    box_L = 3.45

    packmol_bin = shutil.which("packmol")
    with tempfile.TemporaryDirectory() as tmpd:
        tp = Path(tmpd)
        comps = [
            ("PB_ECC", pb, n_pb),
            ("I_ECC", iod, n_i),
            ("MA_ECC", ma, n_ma),
            ("DMSO", dmso, n_dmso),
            ("DMF", dmf, n_dmf),
        ]
        lines = ["tolerance 2.1", "filetype pdb", "seed 20261202", f"output {tp / 'packed.pdb'}"]
        hi = box_L * 10.0 - 1.8
        for k_i, (cn, tm, cnt) in enumerate(comps):
            p_f = tp / f"c_{k_i}.pdb"
            with open(p_f, "w", encoding="utf-8") as fh:
                app.PDBFile.writeFile(tm.top, tm.positions_nm * unit.nanometer, fh)
            lines.extend([f"structure {p_f}", f"  number {cnt}", f"  inside box 1.8 1.8 1.8 {hi:.2f} {hi:.2f} {hi:.2f}", "end structure"])
        inp = tp / "pack.inp"
        inp.write_text("\n".join(lines) + "\n", encoding="utf-8")
        subprocess.run([packmol_bin], stdin=open(inp, "r"), stdout=subprocess.PIPE, stderr=subprocess.STDOUT, check=True)
        coords = []
        for ln in (tp / "packed.pdb").read_text().splitlines():
            if ln.startswith(("ATOM  ", "HETATM")):
                coords.append((float(ln[30:38]) * 0.1, float(ln[38:46]) * 0.1, float(ln[46:54]) * 0.1))
        pos_init = np.asarray(coords, dtype=float)

    top_omm, sys_omm, groups = build_tiled_openmm_system(
        [("PB_ECC", pb, n_pb), ("I_ECC", iod, n_i), ("MA_ECC", ma, n_ma), ("DMSO", dmso, n_dmso), ("DMF", dmf, n_dmf)],
        np.eye(3) * box_L,
        use_dispersion_correction=True,
    )
    sys_omm.addForce(mm.MonteCarloBarostat(1.0 * unit.bar, 328.15 * unit.kelvin, 25))

    plat = mm.Platform.getPlatformByName("CUDA")
    integ = mm.LangevinMiddleIntegrator(328.15 * unit.kelvin, 1.0 / unit.picosecond, 0.002 * unit.picoseconds)
    sim = app.Simulation(top_omm, sys_omm, integ, plat, {"Precision": "mixed"})
    sim.context.setPositions(pos_init * unit.nanometer)
    sim.minimizeEnergy(maxIterations=1500)
    sim.context.setVelocitiesToTemperature(328.15 * unit.kelvin, 2026)
    sim.step(75000)  # 150 ps equilibration

    pb_idx = groups["PB_ECC"]["idx_mat"][:, 0]
    i_idx = groups["I_ECC"]["idx_mat"][:, 0]
    dmso_o_idx = groups["DMSO"]["idx_mat"][:, int(dmso.meta["landmarks"]["coord_oxygen_idx"])]
    dmf_o_idx = groups["DMF"]["idx_mat"][:, int(dmf.meta["landmarks"]["coord_oxygen_idx"])]

    r_bins = np.linspace(0.18, 0.60, 85)
    r_mid = 0.5 * (r_bins[:-1] + r_bins[1:])
    h_pbi = np.zeros(len(r_mid))
    h_dmso = np.zeros(len(r_mid))
    h_dmf = np.zeros(len(r_mid))

    t_md = time.perf_counter()
    for _ in range(150):
        sim.step(500)  # 1.0 ps x 150 = 150 ps sampling
        st = sim.context.getState(getPositions=True, enforcePeriodicBox=True)
        pos = st.getPositions(asNumpy=True).value_in_unit(unit.nanometer)
        bv = st.getPeriodicBoxVectors(asNumpy=True).value_in_unit(unit.nanometer)
        L = float(bv[0, 0])
        p_pb = pos[pb_idx]
        for arr_idx, hist_acc in ((i_idx, h_pbi), (dmso_o_idx, h_dmso), (dmf_o_idx, h_dmf)):
            dv = p_pb[:, None, :] - pos[arr_idx][None, :, :]
            dv -= L * np.round(dv / L)
            dists = np.linalg.norm(dv, axis=2).ravel()
            hc, _ = np.histogram(dists, bins=r_bins)
            hist_acc += hc

    ns_per_day = (0.150 / (time.perf_counter() - t_md)) * 86400.0
    r_pbi_peak = float(r_mid[int(np.argmax(h_pbi))]) if np.sum(h_pbi) > 0 else float("nan")
    r_dmso_peak = float(r_mid[int(np.argmax(h_dmso))]) if np.sum(h_dmso) > 0 else float("nan")
    r_dmf_peak = float(r_mid[int(np.argmax(h_dmf))]) if np.sum(h_dmf) > 0 else float("nan")

    # Average first-shell coordination numbers per Pb2+ (r <= 0.38 nm for I-, r <= 0.31 nm for O)
    cn_i = float(np.sum(h_pbi[r_mid <= 0.38]) / (150.0 * n_pb))
    cn_dmso = float(np.sum(h_dmso[r_mid <= 0.31]) / (150.0 * n_pb))
    cn_dmf = float(np.sum(h_dmf[r_mid <= 0.31]) / (150.0 * n_pb))

    out = {
        "n_atoms": int(top_omm.getNumAtoms()),
        "throughput_ns_per_day": round(ns_per_day, 1),
        "r_Pb_I_peak_nm": round(r_pbi_peak, 3),
        "r_Pb_O_DMSO_peak_nm": round(r_dmso_peak, 3),
        "r_Pb_O_DMF_peak_nm": round(r_dmf_peak, 3),
        "mean_CN_Pb_I": round(cn_i, 2),
        "mean_CN_Pb_O_DMSO": round(cn_dmso, 2),
        "mean_CN_Pb_O_DMF": round(cn_dmf, 2),
        "exafs_benchmarks_nm": {"Pb_I": 0.318, "Pb_O_DMSO": 0.242, "Pb_O_DMF": 0.245},
        "walltime_s": round(time.perf_counter() - t0, 1),
    }
    print(
        f"  [GPU Coordination Check] {out['n_atoms']} atoms @ {out['throughput_ns_per_day']} ns/day | "
        f"r(Pb-I)={out['r_Pb_I_peak_nm']} nm (CN={cn_i:.2f}), "
        f"r(Pb-O_DMSO)={out['r_Pb_O_DMSO_peak_nm']} nm (CN={cn_dmso:.2f}), "
        f"r(Pb-O_DMF)={out['r_Pb_O_DMF_peak_nm']} nm (CN={cn_dmf:.2f})",
        flush=True,
    )
    return out


def main() -> None:
    t0 = time.perf_counter()
    print("=== Stage P0: Halide Perovskite Precursor Topologies (OpenFF 2.1.0 + AM1-BCC + ECC) ===", flush=True)
    ff = ForceField("openff-2.1.0.offxml")

    m_dmf = parameterize_openff_species("DMF", "CN(C)C=O", "C3H7NO", ff, charge_scale=1.0, expected_net_q=0.0)
    m_dmso = parameterize_openff_species("DMSO", "CS(=O)C", "C2H6OS", ff, charge_scale=1.0, expected_net_q=0.0)
    m_gbl = parameterize_openff_species("GBL", "O=C1CCCO1", "C4H6O2", ff, charge_scale=1.0, expected_net_q=0.0)
    m_ma = parameterize_openff_species("MA_ECC", "C[NH3+]", "CH6N+", ff, charge_scale=S_ECC, expected_net_q=+S_ECC)

    # Li, Roberts, Chakravorty & Merz (JCTC 2013, 9, 2733) divalent Pb2+ + Joung-Cheatham/Merz I- with s_ECC = 0.75
    m_pb = build_monatomic_ion_template(
        "PB_ECC", "Pb", 82, 207.2, +2.0 * S_ECC, sigma_nm=0.2560, epsilon_kj_mol=0.490,
        source_ref="Li & Merz JCTC 2013 divalent Pb2+ 12-6 LJ + Leontyev-Stuchebrukhov ECC (s=0.75)"
    )
    m_i = build_monatomic_ion_template(
        "I_ECC", "I", 53, 126.90447, -1.0 * S_ECC, sigma_nm=0.4810, epsilon_kj_mol=1.790,
        source_ref="Joung-Cheatham JPCB 2008 / Li-Merz I- 12-6 LJ + ECC (s=0.75)"
    )

    net_mapbi3_q = m_pb["net_charge_e"] + m_ma["net_charge_e"] + 3.0 * m_i["net_charge_e"]
    coord_bench = verify_coordination_shell_gpu()

    report = {
        "stage": "Stage P0 — Perovskite Precursor Topologies (DMF, DMSO, GBL, MA+, Pb2+, I- with ECC)",
        "ecc_scale_factor": S_ECC,
        "species": {"DMF": m_dmf, "DMSO": m_dmso, "GBL": m_gbl, "MA_ECC": m_ma, "PB_ECC": m_pb, "I_ECC": m_i},
        "mapbi3_formula_net_charge_e": net_mapbi3_q,
        "gpu_coordination_benchmark": coord_bench,
        "gate_checks": {
            "solvents_neutral": all(abs(m["net_charge_e"]) < 1e-12 for m in (m_dmf, m_dmso, m_gbl)),
            "mapbi3_stoichiometry_neutral": abs(net_mapbi3_q) < 1e-12,
            "pb_o_distance_physical_0p22_to_0p27_nm": 0.22 <= coord_bench["r_Pb_O_DMSO_peak_nm"] <= 0.27,
            "pb_i_distance_physical_0p29_to_0p35_nm": 0.29 <= coord_bench["r_Pb_I_peak_nm"] <= 0.35,
            "octahedral_inner_shell_CN_5_to_7": 4.5 <= (coord_bench["mean_CN_Pb_I"] + coord_bench["mean_CN_Pb_O_DMSO"] + coord_bench["mean_CN_Pb_O_DMF"]) <= 7.5,
        },
        "total_walltime_seconds": round(time.perf_counter() - t0, 1),
    }
    report["all_gates_passed"] = all(report["gate_checks"].values())
    (P0_DIR / "p0_gate_report.json").write_text(json.dumps(report, indent=2), encoding="utf-8")
    print(f"\n=== Stage P0 COMPLETE in {report['total_walltime_seconds']}s | all_gates_passed={report['all_gates_passed']} ===", flush=True)


if __name__ == "__main__":
    main()
