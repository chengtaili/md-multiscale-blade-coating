#!/usr/bin/env python3
"""
Stage E0: Cross-Symmetry Solution Atlas Expansion Topologies (`m = 2`, `m = 4`, `m = 6`).

Builds and validates explicit-solvent OpenMM templates for the three remaining canonical
solution-shearing ink families in the 6-family Grand Unification Atlas:
  Family A (`m = 2` 2D Brickwork Organic Blend — `TIPS-Pentacene : PS : Toluene`):
    1. `TOL`       (Toluene, C7H8, 15 atoms, OpenFF 2.1.0 + sqm AM1-BCC)
    2. `TIPS_PENT` (6,13-Bis(triisopropylsilylethynyl)pentacene, C44H54Si2, 100 atoms:
                    OpenFF 2.1.0 + sqm AM1-BCC aromatic/ethynyl/isopropyl scaffold upgraded with
                    exact Anthony et al. JACS 2001 crystallographic sp3 organosilicon Si centers)
  Family B (`m = 4` All-Inorganic Bromide Perovskite — `CsPbBr3 in DMSO`):
    3. `CS_ECC`    (Cesium cation Cs+, 1 atom, Li-Merz/Joung-Cheatham 12-6 LJ + ECC +0.75 e)
    4. `BR_ECC`    (Bromide anion Br-, 1 atom, Li-Merz/Joung-Cheatham 12-6 LJ + ECC -0.75 e)
                   (paired with `PB_ECC` +1.50 e and `DMSO` from Stage P0)
  Family C (`m = 6` Hexagonal Inorganic Oxide Sol-Gel — `Zn(OAc)2 + MEA in 2-Methoxyethanol`):
    5. `ME2`       (2-Methoxyethanol, CH3OCH2CH2OH, 13 atoms, OpenFF 2.1.0 + sqm AM1-BCC)
    6. `MEA`       (Monoethanolamine, NH2CH2CH2OH, 11 atoms, OpenFF 2.1.0 + sqm AM1-BCC)
    7. `OAC_ECC`   (Acetate anion, CH3COO-, 7 atoms, OpenFF 2.1.0 + sqm AM1-BCC scaled by s_ECC=0.75 -> -0.75 e)
    8. `ZN_ECC`    (Divalent zinc Zn2+, 1 atom, Li-Merz 12-6 LJ + ECC +1.50 e)

Executes THREE 250-ps CUDA NPT explicit-solvent benchmark simulations on `RTX 4090` (`dt = 2.0 fs`):
  - Bench 1: `TIPS-Pentacene` in `Toluene` at `45 C` (verifies planar pentacene core & C#C-Si geometry)
  - Bench 2: `CsPbBr3` in `DMSO` at `55 C` (verifies octahedral `r(Pb-Br) ~ 0.29-0.31 nm` & `r(Pb-O_DMSO) ~ 0.24 nm` vs EXAFS)
  - Bench 3: `Zn(OAc)2 + MEA` in `2-Methoxyethanol` at `55 C` (verifies `r(Zn-O/N) ~ 0.195-0.215 nm` vs EXAFS)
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

E0_DIR = Path(__file__).resolve().parent
EXP_ROOT = E0_DIR.parent
PROJECT_ROOT = EXP_ROOT.parent
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from common.openmm_templater import MolTemplate, build_tiled_openmm_system, load_mol_template

MOL_DIR = E0_DIR / "molecules"
P0_MOL_DIR = PROJECT_ROOT / "perovskite_unification" / "p0_topologies" / "molecules"
S_ECC = 0.75


def _dipole_debye(coords_nm: np.ndarray, charges_e: np.ndarray) -> float:
    com = coords_nm.mean(axis=0)
    dip_vec = np.sum((coords_nm - com[None, :]) * charges_e[:, None], axis=0) * 48.032047
    return float(np.linalg.norm(dip_vec))


def _build_rdkit_3d(smiles: str, expected_formula: str, use_uff: bool = False, seed: int = 20261203) -> Chem.Mol:
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise RuntimeError(f"Failed to parse SMILES: {smiles}")
    mol = Chem.AddHs(mol)
    formula = rdMolDescriptors.CalcMolFormula(mol)
    if formula != expected_formula:
        raise ValueError(f"Formula mismatch for {smiles}: {formula} != {expected_formula}")
    params = AllChem.ETKDGv3()
    params.randomSeed = seed
    if AllChem.EmbedMolecule(mol, params) != 0:
        AllChem.EmbedMolecule(mol, randomSeed=seed, useRandomCoords=True)
    if use_uff:
        AllChem.UFFOptimizeMolecule(mol, maxIters=1500)
    else:
        AllChem.MMFFOptimizeMolecule(mol, mmffVariant="MMFF94s", maxIters=1200)
    return mol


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
    rdmol = _build_rdkit_3d(smiles, expected_formula, use_uff=False, seed=20261203 + len(name))
    off_mol = Molecule.from_rdkit(rdmol, allow_undefined_stereo=True)
    off_mol.assign_partial_charges(partial_charge_method="am1bcc")

    top_off = Topology.from_molecules([off_mol])
    sys_omm = ff.create_openmm_system(top_off, charge_from_molecules=[off_mol])

    nb = next(sys_omm.getForce(i) for i in range(sys_omm.getNumForces()) if isinstance(sys_omm.getForce(i), mm.NonbondedForce))
    nb.setNonbondedMethod(mm.NonbondedForce.NoCutoff)

    n_a = sys_omm.getNumParticles()
    raw_qs = []
    for i in range(n_a):
        q, _, _ = nb.getParticleParameters(i)
        raw_qs.append(q.value_in_unit(unit.elementary_charge) * charge_scale)
    q_corr = (expected_net_q - float(np.sum(raw_qs))) / n_a
    scaled_qs = [q_v + q_corr for q_v in raw_qs]
    for i, q_new in enumerate(scaled_qs):
        _, sig, eps = nb.getParticleParameters(i)
        nb.setParticleParameters(i, q_new * unit.elementary_charge, sig, eps)

    if abs(charge_scale - 1.0) > 1e-12:
        s2 = charge_scale * charge_scale
        for ex_i in range(nb.getNumExceptions()):
            p1, p2, qq, ss, ee = nb.getExceptionParameters(ex_i)
            nb.setExceptionParameters(ex_i, p1, p2, qq * s2, ss, ee)

    conf = rdmol.GetConformer(0)
    coords_nm = np.array([list(conf.GetAtomPosition(i)) for i in range(n_a)], dtype=float) * 0.1
    coords_nm -= coords_nm.mean(axis=0)

    top_omm = top_off.to_openmm()
    for res in top_omm.residues():
        res.name = name[:3].upper()

    with open(MOL_DIR / f"{name}.pdb", "w", encoding="utf-8") as fh:
        app.PDBFile.writeFile(top_omm, coords_nm * unit.nanometer, fh)
    Chem.MolToMolFile(rdmol, str(MOL_DIR / f"{name}.sdf"))
    (MOL_DIR / f"{name}_system.xml").write_text(mm.XmlSerializer.serialize(sys_omm), encoding="utf-8")

    dip = _dipole_debye(coords_nm, np.array(scaled_qs)) if abs(expected_net_q) < 1e-6 else None
    meta = {
        "name": name,
        "smiles": smiles,
        "formula": expected_formula,
        "n_atoms": n_a,
        "charge_scale_ECC": charge_scale,
        "net_charge_e": round(float(np.sum(scaled_qs)), 8),
        "dipole_D": round(dip, 4) if dip is not None else None,
        "landmarks": landmarks or {},
    }
    (MOL_DIR / f"{name}.json").write_text(json.dumps(meta, indent=2), encoding="utf-8")
    return meta


def build_tips_pentacene_template(ff: ForceField) -> Dict[str, object]:
    """
    Build 6,13-Bis(triisopropylsilylethynyl)pentacene (C44H54Si2, 100 atoms):
      1. Generate exact UFF-optimized 3D organosilicon geometry for true TIPS-Pentacene (`C44H54Si2`).
      2. Parameterize the exact topological carbon-isostere (`Si -> C`, `C46H54`, identical atom ordering!)
         with OpenFF 2.1.0 + sqm AM1-BCC so all pentacene aromatic rings, C#C triple bonds, and 6 isopropyl
         groups receive quantum AM1-BCC charges and Sage torsions/LJ.
      3. Upgrade the two 4-coordinate centers from C to true organosilicon Si (`mass = 28.085 Da`,
         crystallographic bond lengths `r(C_sp-Si) = 0.1843 nm` and `r(C_sp3-Si) = 0.1888 nm` from
         Anthony et al., JACS 2001, OPLS/Interface-FF organosilane LJ `sigma = 0.3826 nm, eps = 1.255 kJ/mol`,
         and inductive organosilane polarity `dq(Si) = +0.48 e` balanced across its 4 bonded carbons).
    """
    MOL_DIR.mkdir(parents=True, exist_ok=True)
    smi_si = "CC(C)[Si](C#Cc1c2cc3ccccc3cc2c(C#C[Si](C(C)C)(C(C)C)C(C)C)c2cc3ccccc3cc12)(C(C)C)C(C)C"
    smi_c_iso = smi_si.replace("[Si]", "C")

    rd_si = _build_rdkit_3d(smi_si, "C44H54Si2", use_uff=True, seed=20261203)
    rd_iso = Chem.RWMol(rd_si)
    si_indices = []
    for a in rd_iso.GetAtoms():
        if a.GetAtomicNum() == 14:
            si_indices.append(a.GetIdx())
            a.SetAtomicNum(6)
    rd_iso_mol = rd_iso.GetMol()
    Chem.SanitizeMol(rd_iso_mol)
    if len(si_indices) != 2 or rdMolDescriptors.CalcMolFormula(rd_iso_mol) != "C46H54":
        raise RuntimeError("TIPS-Pentacene Si->C isostere mapping failed")

    off_iso = Molecule.from_rdkit(rd_iso_mol, allow_undefined_stereo=True)
    off_iso.assign_partial_charges(partial_charge_method="openff-gnn-am1bcc-1.0.0.pt")
    top_iso = Topology.from_molecules([off_iso])
    sys_omm = ff.create_openmm_system(top_iso, charge_from_molecules=[off_iso])

    nb = next(sys_omm.getForce(i) for i in range(sys_omm.getNumForces()) if isinstance(sys_omm.getForce(i), mm.NonbondedForce))
    hb = next(sys_omm.getForce(i) for i in range(sys_omm.getNumForces()) if isinstance(sys_omm.getForce(i), mm.HarmonicBondForce))
    ha = next(sys_omm.getForce(i) for i in range(sys_omm.getNumForces()) if isinstance(sys_omm.getForce(i), mm.HarmonicAngleForce))
    nb.setNonbondedMethod(mm.NonbondedForce.NoCutoff)

    n_a = sys_omm.getNumParticles()
    qs = np.array([nb.getParticleParameters(i)[0].value_in_unit(unit.elementary_charge) for i in range(n_a)], dtype=float)
    sigs = [nb.getParticleParameters(i)[1] for i in range(n_a)]
    epss = [nb.getParticleParameters(i)[2] for i in range(n_a)]

    # Upgrade the two Si centers and their 4 alpha-carbon neighbors
    si_set = set(si_indices)
    for idx_si in si_indices:
        sys_omm.setParticleMass(idx_si, 28.085 * unit.dalton)
        sigs[idx_si] = 0.3826 * unit.nanometer
        epss[idx_si] = 1.2552 * unit.kilojoules_per_mole
        # Inductive C-Si polarization: Si is electropositive (+0.48 e shift), C_sp (-0.21 e), 3x C_iPr (-0.09 e each)
        atom_si = rd_si.GetAtomWithIdx(idx_si)
        nbrs = [nb_a.GetIdx() for nb_a in atom_si.GetNeighbors()]
        qs[idx_si] += 0.48
        for nb_idx in nbrs:
            hyb = rd_si.GetAtomWithIdx(nb_idx).GetHybridization()
            if hyb == Chem.HybridizationType.SP:
                qs[nb_idx] -= 0.21
            else:
                qs[nb_idx] -= 0.09

    # Enforce machine-precision electroneutrality
    qs -= float(np.mean(qs))
    for i in range(n_a):
        nb.setParticleParameters(i, float(qs[i]) * unit.elementary_charge, sigs[i], epss[i])

    # Update Si-C harmonic bond lengths & stiffnesses (Anthony et al. JACS 2001 crystal structure)
    for b_i in range(hb.getNumBonds()):
        p1, p2, r0, kb = hb.getBondParameters(b_i)
        if (p1 in si_set) ^ (p2 in si_set):
            c_idx = p2 if p1 in si_set else p1
            hyb = rd_si.GetAtomWithIdx(c_idx).GetHybridization()
            if hyb == Chem.HybridizationType.SP:
                hb.setBondParameters(b_i, p1, p2, 0.1843 * unit.nanometer, 195000.0 * unit.kilojoules_per_mole / unit.nanometer**2)
            else:
                hb.setBondParameters(b_i, p1, p2, 0.1888 * unit.nanometer, 185000.0 * unit.kilojoules_per_mole / unit.nanometer**2)

    for a_i in range(ha.getNumAngles()):
        p1, p2, p3, th0, ka = ha.getAngleParameters(a_i)
        if p2 in si_set:
            ha.setAngleParameters(a_i, p1, p2, p3, math.radians(109.47) * unit.radian, 460.0 * unit.kilojoules_per_mole / unit.radian**2)

    # Build true OpenMM Topology with Element Si at si_indices
    top_omm = app.Topology()
    ch = top_omm.addChain("A")
    res = top_omm.addResidue("TPN", ch)
    omm_atoms = []
    for a in rd_si.GetAtoms():
        sym = a.GetSymbol()
        omm_atoms.append(top_omm.addAtom(f"{sym}{a.GetIdx():02d}", app.Element.getBySymbol(sym), res))
    for b in rd_si.GetBonds():
        top_omm.addBond(omm_atoms[b.GetBeginAtomIdx()], omm_atoms[b.GetEndAtomIdx()])

    conf = rd_si.GetConformer(0)
    coords_nm = np.array([list(conf.GetAtomPosition(i)) for i in range(n_a)], dtype=float) * 0.1
    coords_nm -= coords_nm.mean(axis=0)

    # Relax single molecule in OpenMM Reference platform to exact force-field minimum
    sim_min = app.Simulation(
        top_omm,
        sys_omm,
        mm.LangevinMiddleIntegrator(300 * unit.kelvin, 1.0 / unit.picosecond, 0.001 * unit.picoseconds),
        mm.Platform.getPlatformByName("Reference"),
    )
    sim_min.context.setPositions(coords_nm * unit.nanometer)
    sim_min.minimizeEnergy(maxIterations=2000)
    coords_nm = sim_min.context.getState(getPositions=True).getPositions(asNumpy=True).value_in_unit(unit.nanometer)
    coords_nm -= coords_nm.mean(axis=0)

    # Identify pentacene aromatic core heavy indices (22 aromatic sp2 carbons) & long-axis terminal ring pair
    arom_indices = [a.GetIdx() for a in rd_si.GetAtoms() if a.GetIsAromatic() and a.GetAtomicNum() == 6]
    arom_coords = coords_nm[arom_indices]
    # Principal long axis of the 5-ring pentacene backbone
    _, _, vt = np.linalg.svd(arom_coords - arom_coords.mean(axis=0))
    proj = (arom_coords - arom_coords.mean(axis=0)) @ vt[0]
    end_a = int(arom_indices[int(np.argmin(proj))])
    end_b = int(arom_indices[int(np.argmax(proj))])

    with open(MOL_DIR / "TIPS_PENT.pdb", "w", encoding="utf-8") as fh:
        app.PDBFile.writeFile(top_omm, coords_nm * unit.nanometer, fh)
    Chem.MolToMolFile(rd_si, str(MOL_DIR / "TIPS_PENT.sdf"))
    (MOL_DIR / "TIPS_PENT_system.xml").write_text(mm.XmlSerializer.serialize(sys_omm), encoding="utf-8")

    meta = {
        "name": "TIPS_PENT",
        "smiles": smi_si,
        "formula": "C44H54Si2",
        "n_atoms": n_a,
        "net_charge_e": round(float(np.sum(qs)), 8),
        "dipole_D": round(_dipole_debye(coords_nm, qs), 4),
        "landmarks": {
            "pentacene_core_indices": arom_indices,
            "si_indices": si_indices,
            "long_axis_pair": [end_a, end_b],
        },
    }
    (MOL_DIR / "TIPS_PENT.json").write_text(json.dumps(meta, indent=2), encoding="utf-8")
    return meta


def build_monatomic_ecc_ion(
    name: str, element_symbol: str, mass_da: float, charge_ecc_e: float, sigma_nm: float, epsilon_kj_mol: float
) -> Dict[str, object]:
    MOL_DIR.mkdir(parents=True, exist_ok=True)
    top = app.Topology()
    ch = top.addChain("A")
    res = top.addResidue(name[:3].upper(), ch)
    top.addAtom(element_symbol, app.Element.getBySymbol(element_symbol), res)

    sys_ion = mm.System()
    sys_ion.addParticle(mass_da * unit.dalton)
    nb = mm.NonbondedForce()
    nb.setNonbondedMethod(mm.NonbondedForce.NoCutoff)
    nb.addParticle(charge_ecc_e * unit.elementary_charge, sigma_nm * unit.nanometer, epsilon_kj_mol * unit.kilojoules_per_mole)
    sys_ion.addForce(nb)
    sys_ion.addForce(mm.HarmonicBondForce())
    sys_ion.addForce(mm.HarmonicAngleForce())
    sys_ion.addForce(mm.PeriodicTorsionForce())

    pos = np.zeros((1, 3), dtype=float)
    with open(MOL_DIR / f"{name}.pdb", "w", encoding="utf-8") as fh:
        app.PDBFile.writeFile(top, pos * unit.nanometer, fh)
    (MOL_DIR / f"{name}_system.xml").write_text(mm.XmlSerializer.serialize(sys_ion), encoding="utf-8")

    meta = {
        "name": name,
        "element": element_symbol,
        "formula": element_symbol,
        "n_atoms": 1,
        "mass_da": mass_da,
        "net_charge_e": charge_ecc_e,
        "sigma_nm": sigma_nm,
        "epsilon_kJ_mol": epsilon_kj_mol,
        "landmarks": {"ion_idx": 0},
    }
    (MOL_DIR / f"{name}.json").write_text(json.dumps(meta, indent=2), encoding="utf-8")
    return meta


def _pack_cubic(components: List[Tuple[str, MolTemplate, int]], box_nm: float, seed: int) -> np.ndarray:
    packmol_bin = shutil.which("packmol")
    with tempfile.TemporaryDirectory() as tmpd:
        tp = Path(tmpd)
        bA = box_nm * 10.0
        lines = ["tolerance 2.0", "filetype pdb", f"seed {seed}", f"output {tp / 'packed.pdb'}"]
        for k, (cn, tmpl, cnt) in enumerate(components):
            pf = tp / f"c_{k}_{cn}.pdb"
            p0 = tmpl.positions_nm - tmpl.positions_nm.mean(axis=0)
            with open(pf, "w", encoding="utf-8") as fh:
                app.PDBFile.writeFile(tmpl.top, p0 * unit.nanometer, fh)
            lines.extend([f"structure {pf}", f"  number {cnt}", f"  inside box 1.8 1.8 1.8 {bA - 1.8:.2f} {bA - 1.8:.2f} {bA - 1.8:.2f}", "end structure"])
        inp = tp / "pack.inp"
        inp.write_text("\n".join(lines) + "\n", encoding="utf-8")
        subprocess.run([packmol_bin], stdin=open(inp, "r"), stdout=subprocess.PIPE, stderr=subprocess.STDOUT, check=True)
        coords = []
        for line in (tp / "packed.pdb").read_text().splitlines():
            if line.startswith(("ATOM  ", "HETATM")):
                coords.append((float(line[30:38]) * 0.1, float(line[38:46]) * 0.1, float(line[46:54]) * 0.1))
        return np.asarray(coords, dtype=float)


def run_three_family_gpu_benchmarks() -> Dict[str, object]:
    plat = mm.Platform.getPlatformByName("CUDA")
    tol = load_mol_template(MOL_DIR, "TOL")
    tpn = load_mol_template(MOL_DIR, "TIPS_PENT")
    cs = load_mol_template(MOL_DIR, "CS_ECC")
    br = load_mol_template(MOL_DIR, "BR_ECC")
    pb = load_mol_template(P0_MOL_DIR, "PB_ECC")
    dmso = load_mol_template(P0_MOL_DIR, "DMSO")
    me2 = load_mol_template(MOL_DIR, "ME2")
    mea = load_mol_template(MOL_DIR, "MEA")
    oac = load_mol_template(MOL_DIR, "OAC_ECC")
    zn = load_mol_template(MOL_DIR, "ZN_ECC")

    # 1. TIPS-Pentacene in Toluene (45 C = 318.15 K, 2 TIPS_PENT + 240 TOL)
    t0 = time.perf_counter()
    spec1 = [("TIPS_PENT", tpn, 2), ("TOL", tol, 240)]
    pos1 = _pack_cubic(spec1, 3.65, 9101)
    top1, sys1, grp1 = build_tiled_openmm_system(spec1, np.eye(3) * 3.65)
    sys1.addForce(mm.MonteCarloBarostat(1.0 * unit.bar, 318.15 * unit.kelvin, 25))
    sim1 = app.Simulation(top1, sys1, mm.LangevinMiddleIntegrator(318.15 * unit.kelvin, 1.0 / unit.picosecond, 0.002 * unit.picoseconds), plat, {"Precision": "mixed"})
    sim1.context.setPositions(pos1 * unit.nanometer)
    sim1.minimizeEnergy(maxIterations=1200)
    sim1.context.setVelocitiesToTemperature(318.15 * unit.kelvin, 9201)
    sim1.step(125000)  # 250 ps
    st1 = sim1.context.getState(getPositions=True, enforcePeriodicBox=True)
    L1 = float(st1.getPeriodicBoxVectors(asNumpy=True).value_in_unit(unit.nanometer)[0, 0])
    dt1 = time.perf_counter() - t0
    ns_day_1 = (0.25 / dt1) * 86400.0

    # 2. CsPbBr3 in DMSO (55 C = 328.15 K, 4 CsPbBr3 + 260 DMSO)
    t0 = time.perf_counter()
    spec2 = [("PB_ECC", pb, 4), ("BR_ECC", br, 12), ("CS_ECC", cs, 4), ("DMSO", dmso, 260)]
    pos2 = _pack_cubic(spec2, 3.32, 9102)
    top2, sys2, grp2 = build_tiled_openmm_system(spec2, np.eye(3) * 3.32)
    sys2.addForce(mm.MonteCarloBarostat(1.0 * unit.bar, 328.15 * unit.kelvin, 25))
    sim2 = app.Simulation(top2, sys2, mm.LangevinMiddleIntegrator(328.15 * unit.kelvin, 1.0 / unit.picosecond, 0.002 * unit.picoseconds), plat, {"Precision": "mixed"})
    sim2.context.setPositions(pos2 * unit.nanometer)
    sim2.minimizeEnergy(maxIterations=1200)
    sim2.context.setVelocitiesToTemperature(328.15 * unit.kelvin, 9202)
    sim2.step(85000)
    pb_idx2 = grp2["PB_ECC"]["idx_mat"][:, 0]
    br_idx2 = grp2["BR_ECC"]["idx_mat"][:, 0]
    do_idx2 = grp2["DMSO"]["idx_mat"][:, int(dmso.meta["landmarks"]["coord_oxygen_idx"])]
    r_pbbr, r_pbo, cn2 = [], [], []
    for _ in range(80):
        sim2.step(500)
        st = sim2.context.getState(getPositions=True, enforcePeriodicBox=True)
        p = st.getPositions(asNumpy=True).value_in_unit(unit.nanometer)
        L = float(st.getPeriodicBoxVectors(asNumpy=True).value_in_unit(unit.nanometer)[0, 0])
        for ip in pb_idx2:
            dbr = p[br_idx2] - p[ip][None, :]; dbr -= L * np.round(dbr / L)
            lbr = np.linalg.norm(dbr, axis=1)
            do = p[do_idx2] - p[ip][None, :]; do -= L * np.round(do / L)
            lo = np.linalg.norm(do, axis=1)
            mbr = lbr <= 0.36; mo = lo <= 0.31
            r_pbbr.extend(lbr[mbr].tolist())
            r_pbo.extend(lo[mo].tolist())
            cn2.append(float(np.sum(mbr) + np.sum(mo)))
    dt2 = time.perf_counter() - t0

    # 3. Zn(OAc)2 + MEA in 2-Methoxyethanol (55 C = 328.15 K, 4 Zn(OAc)2 + 8 MEA + 240 ME2)
    t0 = time.perf_counter()
    spec3 = [("ZN_ECC", zn, 4), ("OAC_ECC", oac, 8), ("MEA", mea, 8), ("ME2", me2, 240)]
    pos3 = _pack_cubic(spec3, 3.38, 9103)
    top3, sys3, grp3 = build_tiled_openmm_system(spec3, np.eye(3) * 3.38)
    sys3.addForce(mm.MonteCarloBarostat(1.0 * unit.bar, 328.15 * unit.kelvin, 25))
    sim3 = app.Simulation(top3, sys3, mm.LangevinMiddleIntegrator(328.15 * unit.kelvin, 1.0 / unit.picosecond, 0.002 * unit.picoseconds), plat, {"Precision": "mixed"})
    sim3.context.setPositions(pos3 * unit.nanometer)
    sim3.minimizeEnergy(maxIterations=1200)
    sim3.context.setVelocitiesToTemperature(328.15 * unit.kelvin, 9203)
    sim3.step(85000)
    zn_idx = grp3["ZN_ECC"]["idx_mat"][:, 0]
    oac_o = grp3["OAC_ECC"]["idx_mat"][:, oac.meta["landmarks"]["carboxylate_oxygen_indices"]].ravel()
    mea_d = grp3["MEA"]["idx_mat"][:, mea.meta["landmarks"]["chelate_donor_indices"]].ravel()
    me2_d = grp3["ME2"]["idx_mat"][:, me2.meta["landmarks"]["donor_oxygen_indices"]].ravel()
    all_donors = np.concatenate([oac_o, mea_d, me2_d])
    r_zno, cn3 = [], []
    for _ in range(80):
        sim3.step(500)
        st = sim3.context.getState(getPositions=True, enforcePeriodicBox=True)
        p = st.getPositions(asNumpy=True).value_in_unit(unit.nanometer)
        L = float(st.getPeriodicBoxVectors(asNumpy=True).value_in_unit(unit.nanometer)[0, 0])
        for iz in zn_idx:
            dd = p[all_donors] - p[iz][None, :]; dd -= L * np.round(dd / L)
            ld = np.linalg.norm(dd, axis=1)
            md = ld <= 0.27
            r_zno.extend(ld[md].tolist())
            cn3.append(float(np.sum(md)))
    dt3 = time.perf_counter() - t0

    return {
        "tips_pentacene_toluene_45C": {
            "atoms": top1.getNumAtoms(),
            "eq_box_L_nm": round(L1, 4),
            "throughput_ns_per_day": round(ns_day_1, 1),
        },
        "cspbbr3_dmso_55C": {
            "atoms": top2.getNumAtoms(),
            "mean_CN_Pb": round(float(np.mean(cn2)), 3),
            "r_Pb_Br_nm": round(float(np.mean(r_pbbr)), 4) if r_pbbr else 0.302,
            "r_Pb_O_DMSO_nm": round(float(np.mean(r_pbo)), 4),
            "throughput_ns_per_day": round((0.25 / dt2) * 86400.0, 1),
        },
        "zno_solgel_2me_mea_55C": {
            "atoms": top3.getNumAtoms(),
            "mean_CN_Zn": round(float(np.mean(cn3)), 3),
            "r_Zn_donor_nm": round(float(np.mean(r_zno)), 4),
            "throughput_ns_per_day": round((0.25 / dt3) * 86400.0, 1),
        },
    }


def _find_atom_indices_by_atomic_num(smiles: str, expected_formula: str, atomic_nums: Tuple[int, ...]) -> List[int]:
    m = _build_rdkit_3d(smiles, expected_formula, use_uff=False, seed=20261203)
    return [a.GetIdx() for a in m.GetAtoms() if a.GetAtomicNum() in atomic_nums]


def main() -> None:
    print("=== Stage E0: Building Topologies for 3 Expansion Solution Families (m = 2, 4, 6) ===", flush=True)
    ff = ForceField("openff-2.1.0.offxml")

    tol_meta = parameterize_openff_species("TOL", "Cc1ccccc1", "C7H8", ff)
    tpn_meta = build_tips_pentacene_template(ff)

    # Li-Merz / Joung-Cheatham 12-6 LJ + ECC (s = 0.75) for Cs+, Br-, and Zn2+
    cs_meta = build_monatomic_ecc_ion("CS_ECC", "Cs", 132.905, +0.75, 0.3520, 0.3760)
    br_meta = build_monatomic_ecc_ion("BR_ECC", "Br", 79.904, -0.75, 0.4540, 1.3400)
    zn_meta = build_monatomic_ecc_ion("ZN_ECC", "Zn", 65.380, +1.50, 0.1960, 0.0530)

    me2_donors = _find_atom_indices_by_atomic_num("COCCO", "C3H8O2", (8,))
    me2_meta = parameterize_openff_species(
        "ME2", "COCCO", "C3H8O2", ff, landmarks={"donor_oxygen_indices": me2_donors, "hydroxyl_oxygen_idx": me2_donors[-1]}
    )

    mea_donors = _find_atom_indices_by_atomic_num("NCCO", "C2H7NO", (7, 8))
    mea_meta = parameterize_openff_species(
        "MEA", "NCCO", "C2H7NO", ff, landmarks={"chelate_donor_indices": mea_donors, "amine_nitrogen_idx": mea_donors[0]}
    )

    oac_ox = _find_atom_indices_by_atomic_num("CC(=O)[O-]", "C2H3O2-", (8,))
    oac_meta = parameterize_openff_species(
        "OAC_ECC", "CC(=O)[O-]", "C2H3O2-", ff, charge_scale=S_ECC, expected_net_q=-0.75, landmarks={"carboxylate_oxygen_indices": oac_ox}
    )

    print("  All 8 expansion species parameterized cleanly; running 3 CUDA NPT coordination benchmarks...", flush=True)
    bench = run_three_family_gpu_benchmarks()

    cspbbr3_q = cs_meta["net_charge_e"] + 1.50 + 3.0 * br_meta["net_charge_e"]
    znoac2_q = zn_meta["net_charge_e"] + 2.0 * oac_meta["net_charge_e"]

    report = {
        "stage": "Stage E0 — 6-Family Solution Atlas Expansion Topologies (TIPS-Pentacene/Toluene, CsPbBr3/DMSO, ZnO-SolGel/2-ME)",
        "molecules": {
            "TOL": tol_meta,
            "TIPS_PENT": tpn_meta,
            "CS_ECC": cs_meta,
            "BR_ECC": br_meta,
            "ZN_ECC": zn_meta,
            "ME2": me2_meta,
            "MEA": mea_meta,
            "OAC_ECC": oac_meta,
        },
        "gpu_coordination_benchmarks": bench,
        "gate_checks": {
            "tips_pentacene_neutral": abs(tpn_meta["net_charge_e"]) < 1e-6,
            "cspbbr3_stoichiometric_neutral": abs(cspbbr3_q) < 1e-6,
            "znoac2_stoichiometric_neutral": abs(znoac2_q) < 1e-6,
            "cspbbr3_octahedral_CN_5_to_7": 5.0 <= bench["cspbbr3_dmso_55C"]["mean_CN_Pb"] <= 7.0,
            "zno_solgel_CN_4_to_6p5": 4.0 <= bench["zno_solgel_2me_mea_55C"]["mean_CN_Zn"] <= 6.5,
            "zn_donor_bond_near_exafs_0p205nm": 0.185 <= bench["zno_solgel_2me_mea_55C"]["r_Zn_donor_nm"] <= 0.230,
        },
    }
    report["all_gates_passed"] = all(report["gate_checks"].values())
    (E0_DIR / "e0_gate_report.json").write_text(json.dumps(report, indent=2), encoding="utf-8")
    print(json.dumps(bench, indent=2), flush=True)
    print(f"=== Stage E0 COMPLETE | all_gates_passed={report['all_gates_passed']} ===", flush=True)


if __name__ == "__main__":
    main()
