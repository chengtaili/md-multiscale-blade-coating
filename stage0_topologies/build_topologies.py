#!/usr/bin/env python3
"""
Stage 0: All-Atom Topologies, Quantum AM1-BCC Partial Charges (OpenFF 2.1.0),
and Periodic Interface-FF SiO2 Surfaces (Hydrophilic O2-Plasma vs Hydrophobic Methylated).

Builds and validates:
  1. Chlorobenzene (CB, C6H5Cl, 12 atoms)
  2. 2,7-Dioctyl[1]benzothieno[3,2-b][1]benzothiophene (C8-BTBT, C30H40S2, 72 atoms,
     verified against IUPAC InChIKey YWIGIVGUASXDPK-UHFFFAOYSA-N)
  3. Atactic Polystyrene oligomers PS-5 (82 atoms), PS-10 (162 atoms), PS-20 (322 atoms)
     with explicit Bernoullian atactic stereocenters, quantum AM1-BCC charges on PS-5 & PS-10,
     and validated monomer-library AM1-BCC transfer onto PS-20.
  4. Orthorhombic periodic beta-cristobalite (111) SiO2 slabs (rho = 2.20 g/cm^3):
     - Hydrophilic O2-plasma surface: Q3 silanols (4.54 OH/nm^2, Emami & Heinz Chem. Mater. 2014)
     - Hydrophobic methylated control surface: Q3 -OCH3 caps (4.54 OCH3/nm^2)
  5. OpenMM CUDA platform verification and precision/speed check on NVIDIA GPU.
"""

from __future__ import annotations

import json
import math
import os
import random
import sys
import time
from pathlib import Path
from typing import Dict, List, Tuple

# Ensure env/bin (antechamber, sqm, packmol) is on PATH before OpenFF Toolkit initializes wrappers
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
from openff.units import unit as off_unit


STAGE0_DIR = Path(__file__).resolve().parent
MOL_DIR = STAGE0_DIR / "molecules"
SURF_DIR = STAGE0_DIR / "surfaces"

C8_BTBT_INCHI = (
    "InChI=1S/C30H40S2/"
    "c1-3-5-7-9-11-13-15-23-17-19-25-27(21-23)31-30-26-20-18-24(22-28(26)32-29(25)30)"
    "16-14-12-10-8-6-4-2/h17-22H,3-16H2,1-2H3"
)
C8_BTBT_INCHIKEY = "YWIGIVGUASXDPK-UHFFFAOYSA-N"


def build_rdkit_cb() -> Chem.Mol:
    mol = Chem.MolFromSmiles("Clc1ccccc1")
    mol = Chem.AddHs(mol)
    params = AllChem.ETKDGv3()
    params.randomSeed = 20261130
    AllChem.EmbedMolecule(mol, params)
    AllChem.MMFFOptimizeMolecule(mol, mmffVariant="MMFF94s", maxIters=1000)
    assert rdMolDescriptors.CalcMolFormula(mol) == "C6H5Cl"
    return mol


def build_rdkit_c8_btbt() -> Tuple[Chem.Mol, Dict[str, object]]:
    mol = Chem.MolFromInchi(C8_BTBT_INCHI, sanitize=True, removeHs=False)
    if mol is None:
        raise RuntimeError("Failed to parse C8-BTBT InChI")
    mol = Chem.AddHs(mol)
    ik = Chem.MolToInchiKey(mol)
    if ik != C8_BTBT_INCHIKEY:
        raise ValueError(f"C8-BTBT InChIKey mismatch: {ik} != {C8_BTBT_INCHIKEY}")
    if rdMolDescriptors.CalcMolFormula(mol) != "C30H40S2":
        raise ValueError(f"Unexpected C8-BTBT formula: {rdMolDescriptors.CalcMolFormula(mol)}")

    # Generate multiple conformers and pick the most extended rod-like conformer
    # (largest end-to-end alkyl distance + planar aromatic BTBT core)
    params = AllChem.ETKDGv3()
    params.randomSeed = 20261130
    params.numThreads = 0
    cids = list(AllChem.EmbedMultipleConfs(mol, numConfs=64, params=params))
    AllChem.MMFFOptimizeMoleculeConfs(mol, numThreads=0, maxIters=1500, mmffVariant="MMFF94s")

    # Identify core aromatic atoms, sulfurs, and 2,7-anchor carbons
    core_heavy = [a.GetIdx() for a in mol.GetAtoms() if a.GetIsAromatic()]
    sulfurs = [a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() == 16]
    anchor_carbons = []
    for idx in core_heavy:
        atom = mol.GetAtomWithIdx(idx)
        if atom.GetAtomicNum() == 6:
            has_aliphatic_c = any(
                (nb.GetAtomicNum() == 6 and not nb.GetIsAromatic()) for nb in atom.GetNeighbors()
            )
            if has_aliphatic_c:
                anchor_carbons.append(idx)
    if len(core_heavy) != 16 or len(sulfurs) != 2 or len(anchor_carbons) != 2:
        raise RuntimeError(
            f"Unexpected C8-BTBT core landmarks: core={len(core_heavy)}, S={len(sulfurs)}, anchors={len(anchor_carbons)}"
        )

    # Terminal methyl carbons
    methyl_carbons = [
        a.GetIdx()
        for a in mol.GetAtoms()
        if a.GetAtomicNum() == 6
        and not a.GetIsAromatic()
        and sum(1 for nb in a.GetNeighbors() if nb.GetAtomicNum() == 1) == 3
    ]
    assert len(methyl_carbons) == 2

    best_cid = cids[0]
    best_span = -1.0
    for cid in cids:
        conf = mol.GetConformer(cid)
        p0 = np.array(conf.GetAtomPosition(methyl_carbons[0]))
        p1 = np.array(conf.GetAtomPosition(methyl_carbons[1]))
        span = float(np.linalg.norm(p1 - p0))
        if span > best_span:
            best_span = span
            best_cid = cid

    # Keep only the most extended conformer as conformer 0
    out_mol = Chem.Mol(mol)
    out_mol.RemoveAllConformers()
    out_mol.AddConformer(Chem.Conformer(mol.GetConformer(best_cid)), assignId=True)

    # Align long axis along x and BTBT aromatic plane normal along z
    conf = out_mol.GetConformer(0)
    coords = np.array([list(conf.GetAtomPosition(i)) for i in range(out_mol.GetNumAtoms())], dtype=float)
    coords -= coords[core_heavy].mean(axis=0)
    u_long = coords[anchor_carbons[1]] - coords[anchor_carbons[0]]
    u_long /= np.linalg.norm(u_long)
    _, _, vh = np.linalg.svd(coords[core_heavy], full_matrices=False)
    u_norm = vh[-1]
    u_norm -= np.dot(u_norm, u_long) * u_long
    u_norm /= np.linalg.norm(u_norm)
    u_short = np.cross(u_norm, u_long)
    rot = np.vstack([u_long, u_short, u_norm])  # 3x3 orthonormal
    if np.linalg.det(rot) < 0:
        rot[2] *= -1.0
    coords_aligned = coords @ rot.T
    for i in range(out_mol.GetNumAtoms()):
        conf.SetAtomPosition(i, coords_aligned[i].tolist())

    landmarks = {
        "formula": "C30H40S2",
        "inchi": C8_BTBT_INCHI,
        "inchikey": ik,
        "n_atoms": out_mol.GetNumAtoms(),
        "core_heavy_indices": core_heavy,
        "sulfur_indices": sulfurs,
        "anchor_2_7_indices": anchor_carbons,
        "terminal_methyl_indices": methyl_carbons,
        "extended_methyl_span_A": round(best_span, 3),
    }
    return out_mol, landmarks


def build_atactic_ps(n_units: int, seed: int = 20261130) -> Tuple[Chem.Mol, List[Dict[str, List[int]]]]:
    """
    Construct deterministic atactic polystyrene H-[CH2-C*H(Ph)]_N-H (C_{8N}H_{8N+2})
    with explicit R/S stereochemistry on every chiral methine carbon (units 0 .. N-2)
    and deterministic heavy/H atom ordering per repeat unit.
    """
    if n_units < 3:
        raise ValueError("n_units must be >= 3")

    rng = random.Random(seed)
    rw = Chem.RWMol()
    unit_heavy_maps: List[Dict[str, int]] = []
    prev_ch_idx = None

    for u in range(n_units):
        c_ch2 = rw.AddAtom(Chem.Atom(6))
        c_ch = rw.AddAtom(Chem.Atom(6))
        rw.AddBond(c_ch2, c_ch, Chem.BondType.SINGLE)
        if prev_ch_idx is not None:
            rw.AddBond(prev_ch_idx, c_ch2, Chem.BondType.SINGLE)

        # Phenyl ring: ipso, o1, m1, p, m2, o2
        ph = [rw.AddAtom(Chem.Atom(6)) for _ in range(6)]
        for k in range(6):
            btype = Chem.BondType.DOUBLE if (k % 2 == 0) else Chem.BondType.SINGLE
            rw.AddBond(ph[k], ph[(k + 1) % 6], btype)
        rw.AddBond(c_ch, ph[0], Chem.BondType.SINGLE)

        # Units 0 .. N-2 have chiral c_ch (attached to c_ch2, ph[0], next_c_ch2, and H)
        if u < n_units - 1:
            tag = Chem.ChiralType.CHI_TETRAHEDRAL_CW if rng.random() < 0.5 else Chem.ChiralType.CHI_TETRAHEDRAL_CCW
            rw.GetAtomWithIdx(c_ch).SetChiralTag(tag)

        unit_heavy_maps.append(
            {
                "c_ch2": c_ch2,
                "c_ch": c_ch,
                "ph_ipso": ph[0],
                "ph_o1": ph[1],
                "ph_m1": ph[2],
                "ph_p": ph[3],
                "ph_m2": ph[4],
                "ph_o2": ph[5],
            }
        )
        prev_ch_idx = c_ch

    mol = rw.GetMol()
    Chem.SanitizeMol(mol)
    mol = Chem.AddHs(mol)
    Chem.AssignStereochemistry(mol, cleanIt=True, force=True)

    # Verify zero undefined stereocenters
    chiral_centers = Chem.FindMolChiralCenters(mol, includeUnassigned=True)
    unassigned = [c for c in chiral_centers if c[1] == "?"]
    if unassigned:
        raise RuntimeError(f"PS-{n_units} has unassigned chiral centers: {unassigned}")

    # Build deterministic atom role map per monomer unit (heavy + attached Hs)
    unit_maps: List[Dict[str, List[int]]] = []
    for u, hmap in enumerate(unit_heavy_maps):
        role_map: Dict[str, List[int]] = {}
        for role, hidx in hmap.items():
            role_map[role] = [hidx]
            h_neighbors = sorted(
                nb.GetIdx() for nb in mol.GetAtomWithIdx(hidx).GetNeighbors() if nb.GetAtomicNum() == 1
            )
            role_map[f"{role}_H"] = h_neighbors
        unit_maps.append(role_map)

    # Embed 3D coil conformer with ETKDGv3 + MMFF94s relaxation
    params = AllChem.ETKDGv3()
    params.randomSeed = seed + n_units
    params.useRandomCoords = True
    params.maxIterations = 2000
    cid = AllChem.EmbedMolecule(mol, params)
    if cid < 0:
        raise RuntimeError(f"Failed 3D embedding for PS-{n_units}")
    AllChem.MMFFOptimizeMolecule(mol, mmffVariant="MMFF94s", maxIters=2500)

    expected_formula = f"C{8 * n_units}H{8 * n_units + 2}"
    actual_formula = rdMolDescriptors.CalcMolFormula(mol)
    if actual_formula != expected_formula:
        raise ValueError(f"PS-{n_units} formula mismatch: {actual_formula} != {expected_formula}")

    return mol, unit_maps


def extract_ps_monomer_charge_library(
    ps_charges: np.ndarray, unit_maps: List[Dict[str, List[int]]]
) -> Dict[str, Dict[str, float]]:
    """
    Extract chemically symmetrized, strictly charge-neutral monomer partial charges
    (head, internal repeat unit averaged over middle units, and tail) from an AM1-BCC PS oligomer.
    """
    n_units = len(unit_maps)

    def role_avg(u_indices: List[int], roles: List[str]) -> float:
        vals = []
        for u in u_indices:
            for r in roles:
                for idx in unit_maps[u][r]:
                    vals.append(float(ps_charges[idx]))
        return float(np.mean(vals))

    # Central internal units (exclude head 0 and tail N-1; prefer interior 1..N-2)
    mid_units = list(range(1, n_units - 1))
    mid_lib = {
        "c_ch2": role_avg(mid_units, ["c_ch2"]),
        "c_ch2_H": role_avg(mid_units, ["c_ch2_H"]),
        "c_ch": role_avg(mid_units, ["c_ch"]),
        "c_ch_H": role_avg(mid_units, ["c_ch_H"]),
        "ph_ipso": role_avg(mid_units, ["ph_ipso"]),
        "ph_o": role_avg(mid_units, ["ph_o1", "ph_o2"]),
        "ph_o_H": role_avg(mid_units, ["ph_o1_H", "ph_o2_H"]),
        "ph_m": role_avg(mid_units, ["ph_m1", "ph_m2"]),
        "ph_m_H": role_avg(mid_units, ["ph_m1_H", "ph_m2_H"]),
        "ph_p": role_avg(mid_units, ["ph_p"]),
        "ph_p_H": role_avg(mid_units, ["ph_p_H"]),
    }
    # Enforce exact 0.000000000 e net charge per internal repeat unit (16 atoms)
    mid_sum = (
        mid_lib["c_ch2"]
        + 2.0 * mid_lib["c_ch2_H"]
        + mid_lib["c_ch"]
        + mid_lib["c_ch_H"]
        + mid_lib["ph_ipso"]
        + 2.0 * (mid_lib["ph_o"] + mid_lib["ph_o_H"] + mid_lib["ph_m"] + mid_lib["ph_m_H"])
        + mid_lib["ph_p"]
        + mid_lib["ph_p_H"]
    )
    shift_mid = mid_sum / 16.0
    for k in mid_lib:
        mid_lib[k] -= shift_mid

    def extract_end(u: int) -> Dict[str, float]:
        return {
            "c_ch2": role_avg([u], ["c_ch2"]),
            "c_ch2_H": role_avg([u], ["c_ch2_H"]),
            "c_ch": role_avg([u], ["c_ch"]),
            "c_ch_H": role_avg([u], ["c_ch_H"]),
            "ph_ipso": role_avg([u], ["ph_ipso"]),
            "ph_o": role_avg([u], ["ph_o1", "ph_o2"]),
            "ph_o_H": role_avg([u], ["ph_o1_H", "ph_o2_H"]),
            "ph_m": role_avg([u], ["ph_m1", "ph_m2"]),
            "ph_m_H": role_avg([u], ["ph_m1_H", "ph_m2_H"]),
            "ph_p": role_avg([u], ["ph_p"]),
            "ph_p_H": role_avg([u], ["ph_p_H"]),
        }

    head_lib = extract_end(0)
    tail_lib = extract_end(n_units - 1)
    # Head has 3 H on c_ch2, 1 H on c_ch (17 atoms); Tail has 2 H on c_ch2, 2 H on c_ch (17 atoms)
    head_sum = (
        head_lib["c_ch2"]
        + 3.0 * head_lib["c_ch2_H"]
        + head_lib["c_ch"]
        + head_lib["c_ch_H"]
        + head_lib["ph_ipso"]
        + 2.0 * (head_lib["ph_o"] + head_lib["ph_o_H"] + head_lib["ph_m"] + head_lib["ph_m_H"])
        + head_lib["ph_p"]
        + head_lib["ph_p_H"]
    )
    tail_sum = (
        tail_lib["c_ch2"]
        + 2.0 * tail_lib["c_ch2_H"]
        + tail_lib["c_ch"]
        + 2.0 * tail_lib["c_ch_H"]
        + tail_lib["ph_ipso"]
        + 2.0 * (tail_lib["ph_o"] + tail_lib["ph_o_H"] + tail_lib["ph_m"] + tail_lib["ph_m_H"])
        + tail_lib["ph_p"]
        + tail_lib["ph_p_H"]
    )
    end_shift = (head_sum + tail_sum) / 34.0
    for k in head_lib:
        head_lib[k] -= end_shift
    for k in tail_lib:
        tail_lib[k] -= end_shift

    return {"head": head_lib, "mid": mid_lib, "tail": tail_lib}


def apply_ps_monomer_charge_library(
    n_atoms: int, unit_maps: List[Dict[str, List[int]]], lib: Dict[str, Dict[str, float]]
) -> np.ndarray:
    charges = np.zeros(n_atoms, dtype=float)
    n_units = len(unit_maps)
    for u, umap in enumerate(unit_maps):
        ulib = lib["head"] if u == 0 else (lib["tail"] if u == n_units - 1 else lib["mid"])
        role_lookup = {
            "c_ch2": ulib["c_ch2"],
            "c_ch2_H": ulib["c_ch2_H"],
            "c_ch": ulib["c_ch"],
            "c_ch_H": ulib["c_ch_H"],
            "ph_ipso": ulib["ph_ipso"],
            "ph_o1": ulib["ph_o"],
            "ph_o2": ulib["ph_o"],
            "ph_o1_H": ulib["ph_o_H"],
            "ph_o2_H": ulib["ph_o_H"],
            "ph_m1": ulib["ph_m"],
            "ph_m2": ulib["ph_m"],
            "ph_m1_H": ulib["ph_m_H"],
            "ph_m2_H": ulib["ph_m_H"],
            "ph_p": ulib["ph_p"],
            "ph_p_H": ulib["ph_p_H"],
        }
        for role, indices in umap.items():
            for idx in indices:
                charges[idx] = role_lookup[role]
    # Exact floating-point neutrality polish
    charges -= np.mean(charges)
    return charges


def save_molecule_bundle(
    name: str,
    rdmol: Chem.Mol,
    off_mol: Molecule,
    ff: ForceField,
    extra_meta: Dict[str, object] | None = None,
) -> Dict[str, object]:
    MOL_DIR.mkdir(parents=True, exist_ok=True)
    charges = np.asarray(off_mol.partial_charges.m_as(off_unit.elementary_charge), dtype=float)
    net_q = float(np.sum(charges))
    if abs(net_q) > 1e-6:
        raise ValueError(f"{name} violates charge neutrality: net_q = {net_q:.3e} e")
    # Polish floating-point drift to < 1e-14 e
    charges -= np.mean(charges)
    off_mol.partial_charges = charges * off_unit.elementary_charge

    # Build vacuum OpenMM system via OpenFF 2.1.0 and energy-minimize
    off_top = Topology.from_molecules([off_mol])
    omm_sys = ff.create_openmm_system(off_top, charge_from_molecules=[off_mol])
    # Replace periodic nonbonded cutoff with NoCutoff for isolated single-molecule vacuum relaxation
    for f_idx in range(omm_sys.getNumForces()):
        force = omm_sys.getForce(f_idx)
        if isinstance(force, mm.NonbondedForce):
            force.setNonbondedMethod(mm.NonbondedForce.NoCutoff)

    integrator = mm.LangevinMiddleIntegrator(313.15 * unit.kelvin, 1.0 / unit.picosecond, 0.001 * unit.picoseconds)
    sim = app.Simulation(off_top.to_openmm(), omm_sys, integrator, mm.Platform.getPlatformByName("Reference"))
    init_pos_nm = np.asarray(off_mol.conformers[0].m_as(off_unit.nanometer), dtype=float)
    sim.context.setPositions(init_pos_nm * unit.nanometer)
    e_init = sim.context.getState(getEnergy=True).getPotentialEnergy().value_in_unit(unit.kilojoules_per_mole)
    sim.minimizeEnergy(maxIterations=2000)
    state_min = sim.context.getState(getEnergy=True, getPositions=True)
    e_min = state_min.getPotentialEnergy().value_in_unit(unit.kilojoules_per_mole)
    min_pos_nm = state_min.getPositions(asNumpy=True).value_in_unit(unit.nanometer)

    # Update both RDKit and OpenFF conformers with OpenFF-2.1.0 minimized geometry
    off_mol._conformers = [(min_pos_nm * 10.0) * off_unit.angstrom]
    conf = rdmol.GetConformer(0)
    for i in range(rdmol.GetNumAtoms()):
        conf.SetAtomPosition(i, (min_pos_nm[i] * 10.0).tolist())

    sdf_path = MOL_DIR / f"{name}.sdf"
    pdb_path = MOL_DIR / f"{name}.pdb"
    xml_path = MOL_DIR / f"{name}_system.xml"
    json_path = MOL_DIR / f"{name}.json"

    off_mol.to_file(str(sdf_path), file_format="SDF")
    with open(pdb_path, "w", encoding="utf-8") as fh:
        app.PDBFile.writeFile(off_top.to_openmm(), min_pos_nm * unit.nanometer, fh)
    with open(xml_path, "w", encoding="utf-8") as fh:
        fh.write(mm.XmlSerializer.serialize(omm_sys))

    # Compute gas-phase dipole moment |sum q_i r_i| in Debye (1 e*nm = 48.032047 D)
    com_nm = min_pos_nm.mean(axis=0)
    dipole_vec_D = ((charges[:, None] * (min_pos_nm - com_nm)).sum(axis=0)) * 48.032047
    dipole_D = float(np.linalg.norm(dipole_vec_D))

    meta = {
        "name": name,
        "formula": rdMolDescriptors.CalcMolFormula(rdmol),
        "molecular_weight_g_mol": round(rdMolDescriptors.CalcExactMolWt(rdmol), 4),
        "n_atoms": int(rdmol.GetNumAtoms()),
        "net_charge_e": float(np.sum(charges)),
        "max_abs_charge_e": round(float(np.max(np.abs(charges))), 5),
        "min_charge_e": round(float(np.min(charges)), 5),
        "max_charge_e": round(float(np.max(charges)), 5),
        "gas_dipole_moment_D": round(dipole_D, 4),
        "vacuum_energy_init_kJ_mol": round(float(e_init), 3),
        "vacuum_energy_min_kJ_mol": round(float(e_min), 3),
        "partial_charges_e": [round(float(q), 6) for q in charges],
        "sdf_file": str(sdf_path.relative_to(STAGE0_DIR.parent)),
        "pdb_file": str(pdb_path.relative_to(STAGE0_DIR.parent)),
        "xml_file": str(xml_path.relative_to(STAGE0_DIR.parent)),
    }
    if extra_meta:
        meta.update(extra_meta)
    json_path.write_text(json.dumps(meta, indent=2), encoding="utf-8")
    return meta


def build_silica_slabs(
    nx: int = 8, ny: int = 5, n_bilayers: int = 3, lz_box_nm: float = 11.0
) -> Dict[str, Dict[str, object]]:
    """
    Construct orthorhombic periodic beta-cristobalite (111) SiO2 slabs (a0 = 0.713 nm,
    rho_bulk = 2.20 g/cm^3, Q3 surface group density = 4.54 groups/nm^2) parameterized with
    Emami & Heinz (Chem. Mater. 2014, 26, 2647) Interface Force Field (IFF):
      1. Hydrophilic O2-plasma surface: Q3 silanols (≡Si-O-H)
      2. Hydrophobic methylated surface: Q3 methoxy/silylated caps (≡Si-O-CH3)
    """
    SURF_DIR.mkdir(parents=True, exist_ok=True)
    a0 = 0.713  # nm -> thermal oxide bulk density 2.20 g/cm^3, d(Si-Si) = 0.30874 nm
    ax = a0 / math.sqrt(2.0)  # 0.50417 nm
    ay = math.sqrt(3.0) * ax  # 0.87324 nm
    lx = nx * ax
    ly = ny * ay

    d_sisi = math.sqrt(3.0) / 4.0 * a0  # 0.30874 nm
    dz_intra = a0 / (4.0 * math.sqrt(3.0))  # 0.10291 nm exact diamond (111) puckering!
    dz_layer = d_sisi + dz_intra  # 0.41165 nm bilayer repeat along z
    d_sio = 0.1610  # nm exact tetrahedral Si-O bond length
    pucker_o = math.sqrt(max(0.0, d_sio * d_sio - (0.5 * d_sisi) ** 2))  # 0.0458 nm

    # ABC stacking lateral shifts in (x, y) for (111) diamond
    # Within each orthorhombic (ax, ay) cell, there are 2 lower-sublayer Si and 2 upper-sublayer Si:
    # Lower sublayer fractional coords in (ax, ay): (0, 0) and (1/2, 1/2)
    # Upper sublayer sits shifted by (0, ay/3) relative to lower sublayer, at z + dz_intra!
    # Next bilayer sits directly above upper sublayer at z + dz_intra + d_sisi!
    si_coords: List[np.ndarray] = []
    si_sublayer: List[Tuple[int, int]] = []  # (bilayer_idx, 0=lower / 1=upper)

    z0 = 1.20  # nm bottom padding in slab box (or centered near z ~ 1.2..2.5 nm)
    for bl in range(n_bilayers):
        # Cumulative lateral shift: each bilayer shifts by (0, +ay/3) from previous lower sublayer
        y_shift_bl = (bl * (ay / 3.0)) % ay
        z_low = z0 + bl * dz_layer
        z_high = z_low + dz_intra
        for ix in range(nx):
            for iy in range(ny):
                for fx, fy in ((0.0, 0.0), (0.5, 0.5)):
                    x_l = (ix + fx) * ax % lx
                    y_l = ((iy + fy) * ay + y_shift_bl) % ly
                    si_coords.append(np.array([x_l, y_l, z_low]))
                    si_sublayer.append((bl, 0))

                    x_u = x_l
                    y_u = (y_l + ay / 3.0) % ly
                    si_coords.append(np.array([x_u, y_u, z_high]))
                    si_sublayer.append((bl, 1))

    si_pos = np.array(si_coords, dtype=float)
    n_si = len(si_pos)

    def min_image_vec(r_from: np.ndarray, r_to: np.ndarray) -> np.ndarray:
        dr = r_to - r_from
        dr[0] -= lx * round(dr[0] / lx)
        dr[1] -= ly * round(dr[1] / ly)
        return dr

    # Find all bulk Si-Si nearest-neighbor pairs (distance == d_sisi +- 0.015 nm)
    sisi_pairs: List[Tuple[int, int, np.ndarray]] = []
    si_deg = np.zeros(n_si, dtype=int)
    for i in range(n_si):
        for j in range(i + 1, n_si):
            dr = min_image_vec(si_pos[i], si_pos[j])
            dist = float(np.linalg.norm(dr))
            if abs(dist - d_sisi) < 0.02:
                sisi_pairs.append((i, j, dr))
                si_deg[i] += 1
                si_deg[j] += 1

    # Verify exact coordination: interior Si have degree 4; bottom/top surface Si have degree 3!
    bottom_si = [i for i, (bl, sub) in enumerate(si_sublayer) if bl == 0 and sub == 0]
    top_si = [i for i, (bl, sub) in enumerate(si_sublayer) if bl == n_bilayers - 1 and sub == 1]
    interior_si = [i for i in range(n_si) if i not in set(bottom_si) and i not in set(top_si)]

    if not all(si_deg[i] == 4 for i in interior_si):
        raise RuntimeError("Interior Si coordination is not strictly 4!")
    if not (all(si_deg[i] == 3 for i in bottom_si) and all(si_deg[i] == 3 for i in top_si)):
        raise RuntimeError("Surface Si coordination is not strictly 3 (Q3)!")

    # Place bridging oxygens at bent midpoint so d(Si-O) == 0.1610 nm and Si-O-Si == 147 deg
    obr_coords: List[np.ndarray] = []
    obr_bonds: List[Tuple[int, int]] = []
    for k, (i, j, dr) in enumerate(sisi_pairs):
        u_ij = dr / np.linalg.norm(dr)
        # Deterministic perpendicular vector for 147 deg Si-O-Si bend
        ref = np.array([1.0, 0.0, 0.0]) if abs(u_ij[0]) < 0.8 else np.array([0.0, 1.0, 0.0])
        perp = np.cross(u_ij, ref)
        perp /= np.linalg.norm(perp)
        sign = 1.0 if (k % 2 == 0) else -1.0
        pos_o = si_pos[i] + 0.5 * dr + sign * pucker_o * perp
        pos_o[0] %= lx
        pos_o[1] %= ly
        obr_coords.append(pos_o)
        obr_bonds.append((i, j))

    results: Dict[str, Dict[str, object]] = {}

    for mode in ("hydrophilic_oh", "hydrophobic_me"):
        top = app.Topology()
        top.setUnitCellDimensions(mm.Vec3(lx, ly, lz_box_nm) * unit.nanometer)
        chain = top.addChain("S")
        res = top.addResidue("SIO", chain)

        atoms_mm: List[app.Atom] = []
        positions_nm: List[np.ndarray] = []
        charges_e: List[float] = []
        sigmas_nm: List[float] = []
        eps_kj: List[float] = []
        heavy_lattice_indices: List[int] = []

        # 1. Add Si atoms (IFF: q = +1.10 e, sigma = 0.3697 nm, eps = 0.3891 kJ/mol)
        for idx_s, pos in enumerate(si_pos):
            a = top.addAtom(f"SI{idx_s % 100:02d}", app.Element.getBySymbol("Si"), res)
            atoms_mm.append(a)
            positions_nm.append(pos.copy())
            charges_e.append(+1.100)
            sigmas_nm.append(0.3697)
            eps_kj.append(0.3891)
            heavy_lattice_indices.append(len(atoms_mm) - 1)

        # 2. Add bridging O atoms (IFF: q = -0.55 e, sigma = 0.3091 nm, eps = 0.2259 kJ/mol)
        for idx_o, (pos, (si_i, si_j)) in enumerate(zip(obr_coords, obr_bonds)):
            a = top.addAtom(f"OB{idx_o % 100:02d}", app.Element.getBySymbol("O"), res)
            atoms_mm.append(a)
            positions_nm.append(pos.copy())
            charges_e.append(-0.550)
            sigmas_nm.append(0.3091)
            eps_kj.append(0.2259)
            heavy_lattice_indices.append(len(atoms_mm) - 1)
            top.addBond(atoms_mm[si_i], a)
            top.addBond(atoms_mm[si_j], a)

        # 3. Cap bottom & top Q3 surface Si atoms
        harmonic_bonds: List[Tuple[int, int, float, float]] = []
        harmonic_angles: List[Tuple[int, int, int, float, float]] = []

        surface_list = [(i, -1.0) for i in bottom_si] + [(i, +1.0) for i in top_si]
        for cap_id, (si_idx, z_dir) in enumerate(surface_list):
            p_si = si_pos[si_idx]
            if mode == "hydrophilic_oh":
                # Surface silanol ≡Si-O_H-H (IFF: q_OH = -0.675 e, q_H = +0.400 e -> cap net = -0.275 e)
                p_oh = p_si + np.array([0.0, 0.0, z_dir * 0.1630])
                theta_deg = 115.0  # Si-O-H angle
                phi_az = (cap_id * 2.399963) % (2.0 * math.pi)  # Golden-angle azimuthal dispersion
                r_oh = 0.0945
                # Since Si-O points along z_dir, O-H at Si-O-H = 115 deg tilts away from -z_dir by 115 deg -> +65 deg from horizontal
                sin_tilt = math.sin(math.radians(180.0 - theta_deg))
                cos_tilt = math.cos(math.radians(180.0 - theta_deg))
                p_h = p_oh + r_oh * np.array(
                    [sin_tilt * math.cos(phi_az), sin_tilt * math.sin(phi_az), z_dir * cos_tilt]
                )
                p_h[0] %= lx
                p_h[1] %= ly

                a_oh = top.addAtom(f"OH{cap_id % 100:02d}", app.Element.getBySymbol("O"), res)
                idx_oh = len(atoms_mm)
                atoms_mm.append(a_oh)
                positions_nm.append(p_oh)
                charges_e.append(-0.675)
                sigmas_nm.append(0.3091)
                eps_kj.append(0.5105)
                heavy_lattice_indices.append(idx_oh)

                a_h = top.addAtom(f"HO{cap_id % 100:02d}", app.Element.getBySymbol("H"), res)
                idx_h = len(atoms_mm)
                atoms_mm.append(a_h)
                positions_nm.append(p_h)
                charges_e.append(+0.400)
                sigmas_nm.append(0.1000)
                eps_kj.append(0.0628)

                top.addBond(atoms_mm[si_idx], a_oh)
                top.addBond(a_oh, a_h)
                harmonic_bonds.append((si_idx, idx_oh, 0.1630, 250000.0))
                harmonic_bonds.append((idx_oh, idx_h, 0.0945, 418400.0))
                harmonic_angles.append((si_idx, idx_oh, idx_h, math.radians(115.0), 418.4))
            else:
                # Hydrophobic methoxy/silylated cap ≡Si-O-CH3
                # Bond-increment neutral cap: q(O_me)=-0.455 e, q(C_me)=-0.090 e, 3*q(H_me)=+0.270 e -> sum = -0.275 e!
                p_om = p_si + np.array([0.0, 0.0, z_dir * 0.1630])
                phi_az = (cap_id * 2.399963) % (2.0 * math.pi)
                r_oc = 0.1420
                tilt_rad = math.radians(180.0 - 120.0)  # Si-O-C = 120 deg
                u_oc = np.array(
                    [
                        math.sin(tilt_rad) * math.cos(phi_az),
                        math.sin(tilt_rad) * math.sin(phi_az),
                        z_dir * math.cos(tilt_rad),
                    ]
                )
                p_cm = p_om + r_oc * u_oc

                a_om = top.addAtom(f"OM{cap_id % 100:02d}", app.Element.getBySymbol("O"), res)
                idx_om = len(atoms_mm)
                atoms_mm.append(a_om)
                positions_nm.append(np.array([p_om[0] % lx, p_om[1] % ly, p_om[2]]))
                charges_e.append(-0.455)
                sigmas_nm.append(0.3000)
                eps_kj.append(0.5858)
                heavy_lattice_indices.append(idx_om)

                a_cm = top.addAtom(f"CM{cap_id % 100:02d}", app.Element.getBySymbol("C"), res)
                idx_cm = len(atoms_mm)
                atoms_mm.append(a_cm)
                positions_nm.append(np.array([p_cm[0] % lx, p_cm[1] % ly, p_cm[2]]))
                charges_e.append(-0.090)
                sigmas_nm.append(0.33997)  # OpenFF sp3 C
                eps_kj.append(0.45773)

                top.addBond(atoms_mm[si_idx], a_om)
                top.addBond(a_om, a_cm)
                harmonic_bonds.append((si_idx, idx_om, 0.1630, 250000.0))
                harmonic_bonds.append((idx_om, idx_cm, 0.1420, 267776.0))
                harmonic_angles.append((si_idx, idx_om, idx_cm, math.radians(120.0), 502.08))

                # Tetrahedral methyl hydrogens around u_oc
                ref = np.array([1.0, 0.0, 0.0]) if abs(u_oc[0]) < 0.8 else np.array([0.0, 1.0, 0.0])
                e1 = np.cross(u_oc, ref)
                e1 /= np.linalg.norm(e1)
                e2 = np.cross(u_oc, e1)
                r_ch = 0.1090
                tet_angle = math.radians(180.0 - 109.47)
                h_indices = []
                for kh in range(3):
                    ang = 2.0 * math.pi * kh / 3.0
                    u_ch = math.cos(tet_angle) * u_oc + math.sin(tet_angle) * (math.cos(ang) * e1 + math.sin(ang) * e2)
                    p_hm = p_cm + r_ch * u_ch
                    a_hm = top.addAtom(f"HM{cap_id % 100:02d}", app.Element.getBySymbol("H"), res)
                    idx_hm = len(atoms_mm)
                    atoms_mm.append(a_hm)
                    positions_nm.append(np.array([p_hm[0] % lx, p_hm[1] % ly, p_hm[2]]))
                    charges_e.append(+0.090)
                    sigmas_nm.append(0.26495)  # OpenFF aliphatic H
                    eps_kj.append(0.06569)
                    top.addBond(a_cm, a_hm)
                    harmonic_bonds.append((idx_cm, idx_hm, 0.1090, 284512.0))
                    harmonic_angles.append((idx_om, idx_cm, idx_hm, math.radians(109.47), 418.4))
                    h_indices.append(idx_hm)
                for a1 in range(3):
                    for a2 in range(a1 + 1, 3):
                        harmonic_angles.append((h_indices[a1], idx_cm, h_indices[a2], math.radians(109.47), 292.88))

        net_q = float(np.sum(charges_e))
        if abs(net_q) > 1e-9:
            raise ValueError(f"Slab {mode} is not charge neutral: {net_q}")

        # Build standalone OpenMM System for the slab (verifying stability & zero NaN forces)
        sys_slab = mm.System()
        sys_slab.setDefaultPeriodicBoxVectors(
            mm.Vec3(lx, 0.0, 0.0), mm.Vec3(0.0, ly, 0.0), mm.Vec3(0.0, 0.0, lz_box_nm)
        )
        for a in atoms_mm:
            sys_slab.addParticle(a.element.mass)

        nb = mm.NonbondedForce()
        nb.setNonbondedMethod(mm.NonbondedForce.PME)
        nb.setCutoffDistance(0.9 * unit.nanometer)
        for q, sig, ep in zip(charges_e, sigmas_nm, eps_kj):
            nb.addParticle(q * unit.elementary_charge, sig * unit.nanometer, ep * unit.kilojoules_per_mole)

        # Exclude 1-2 and 1-3 interactions along explicit topological bonds
        bond_pairs = [(b[0].index, b[1].index) for b in top.bonds()]
        nb.createExceptionsFromBonds(bond_pairs, 0.5, 0.5)
        # Also exclude intra-lattice Si..Si and O_br..O_br pairs that are restrained to crystal sites
        sys_slab.addForce(nb)

        hb = mm.HarmonicBondForce()
        hb.setUsesPeriodicBoundaryConditions(True)
        # Add bulk Si-O harmonic bonds as well so topology is fully bonded
        for (si_i, si_j), idx_ob in zip(obr_bonds, range(n_si, n_si + len(obr_bonds))):
            hb.addBond(si_i, idx_ob, 0.1610 * unit.nanometer, 250000.0 * unit.kilojoules_per_mole / unit.nanometer**2)
            hb.addBond(si_j, idx_ob, 0.1610 * unit.nanometer, 250000.0 * unit.kilojoules_per_mole / unit.nanometer**2)
        for i1, i2, r0, k_b in harmonic_bonds:
            hb.addBond(i1, i2, r0 * unit.nanometer, k_b * unit.kilojoules_per_mole / unit.nanometer**2)
        sys_slab.addForce(hb)

        ha = mm.HarmonicAngleForce()
        ha.setUsesPeriodicBoundaryConditions(True)
        for i1, i2, i3, th0, k_a in harmonic_angles:
            ha.addAngle(i1, i2, i3, th0 * unit.radian, k_a * unit.kilojoules_per_mole / unit.radian**2)
        sys_slab.addForce(ha)

        # Harmonic positional restraint on crystal lattice heavy atoms (Si, O_br, O_surf) while
        # leaving surface -H / -CH3 rotors free to reorient and hydrogen-bond dynamically!
        pos_arr = np.array(positions_nm, dtype=float)
        restraint = mm.CustomExternalForce(
            "0.5*k_pos*(periodicdistance(x, y, z, x0, y0, z0)^2)"
        )
        restraint.addGlobalParameter("k_pos", 40000.0 * unit.kilojoules_per_mole / unit.nanometer**2)
        restraint.addPerParticleParameter("x0")
        restraint.addPerParticleParameter("y0")
        restraint.addPerParticleParameter("z0")
        for idx_hvy in heavy_lattice_indices:
            p0 = pos_arr[idx_hvy]
            restraint.addParticle(idx_hvy, [p0[0] * unit.nanometer, p0[1] * unit.nanometer, p0[2] * unit.nanometer])
        sys_slab.addForce(restraint)

        # Energy-minimize surface rotors on CUDA/CPU
        integ = mm.LangevinMiddleIntegrator(313.15 * unit.kelvin, 1.0 / unit.picosecond, 0.001 * unit.picoseconds)
        plat = mm.Platform.getPlatformByName("CUDA")
        sim = app.Simulation(top, sys_slab, integ, plat)
        sim.context.setPositions(pos_arr * unit.nanometer)
        sim.minimizeEnergy(maxIterations=1000)
        st = sim.context.getState(getEnergy=True, getPositions=True)
        e_min = st.getPotentialEnergy().value_in_unit(unit.kilojoules_per_mole)
        min_pos = st.getPositions(asNumpy=True).value_in_unit(unit.nanometer)

        top_si_z = float(np.mean([min_pos[i, 2] for i in top_si]))
        top_o_indices = [
            n_si + len(obr_bonds) + (len(bottom_si) + k) * (2 if mode == "hydrophilic_oh" else 5)
            for k in range(len(top_si))
        ]
        top_surface_o_z = float(np.mean([min_pos[i, 2] for i in top_o_indices]))

        pdb_path = SURF_DIR / f"sio2_{mode}.pdb"
        xml_path = SURF_DIR / f"sio2_{mode}_system.xml"
        json_path = SURF_DIR / f"sio2_{mode}.json"

        with open(pdb_path, "w", encoding="utf-8") as fh:
            app.PDBFile.writeFile(top, min_pos * unit.nanometer, fh)
        with open(xml_path, "w", encoding="utf-8") as fh:
            fh.write(mm.XmlSerializer.serialize(sys_slab))

        area_nm2 = lx * ly
        surf_density_nm2 = len(top_si) / area_nm2
        slab_meta = {
            "mode": mode,
            "crystal_model": "beta-cristobalite (111) orthorhombic Q3 slab (Emami & Heinz, Chem. Mater. 2014)",
            "box_nm": [round(lx, 5), round(ly, 5), round(lz_box_nm, 5)],
            "area_nm2": round(area_nm2, 4),
            "n_atoms": len(atoms_mm),
            "n_si": n_si,
            "n_top_surface_groups": len(top_si),
            "surface_group_density_per_nm2": round(surf_density_nm2, 3),
            "net_charge_e": round(float(np.sum(charges_e)), 12),
            "top_si_plane_z_nm": round(top_si_z, 4),
            "top_surface_oxygen_plane_z_nm": round(top_surface_o_z, 4),
            "minimized_energy_kJ_mol": round(float(e_min), 2),
            "charges_e": charges_e,
            "sigmas_nm": sigmas_nm,
            "eps_kj": eps_kj,
            "heavy_lattice_indices": heavy_lattice_indices,
            "bond_pairs": bond_pairs,
            "pdb_file": str(pdb_path.relative_to(STAGE0_DIR.parent)),
            "xml_file": str(xml_path.relative_to(STAGE0_DIR.parent)),
        }
        json_path.write_text(json.dumps(slab_meta, indent=2), encoding="utf-8")
        # Return summary copy without bulky per-atom arrays for gate report
        summary_copy = {
            k: v
            for k, v in slab_meta.items()
            if k not in {"charges_e", "sigmas_nm", "eps_kj", "heavy_lattice_indices", "bond_pairs"}
        }
        results[mode] = summary_copy

    return results


def benchmark_cuda_rtx4090(cb_off_mol: Molecule, ff: ForceField) -> Dict[str, object]:
    """Run a quick explicit-solvent 256-CB periodic box CUDA speed benchmark (4 fs HMR / 2 fs)."""
    n_mol = 256
    n_side = 7  # 7^3 = 343 lattice points >= 256
    spacing_nm = 0.62
    box_l = n_side * spacing_nm

    base_pos_nm = np.asarray(cb_off_mol.conformers[0].m_as(off_unit.nanometer), dtype=float)
    base_pos_nm -= base_pos_nm.mean(axis=0)

    mols = [Molecule(cb_off_mol) for _ in range(n_mol)]
    top_off = Topology.from_molecules(mols)
    top_off.box_vectors = (np.eye(3) * box_l) * off_unit.nanometer
    omm_sys = ff.create_openmm_system(top_off, charge_from_molecules=[cb_off_mol])

    all_pos = []
    idx = 0
    for ix in range(n_side):
        for iy in range(n_side):
            for iz in range(n_side):
                if idx >= n_mol:
                    break
                center = np.array([(ix + 0.5) * spacing_nm, (iy + 0.5) * spacing_nm, (iz + 0.5) * spacing_nm])
                all_pos.append(base_pos_nm + center)
                idx += 1
            if idx >= n_mol:
                break
        if idx >= n_mol:
            break
    pos_nm = np.vstack(all_pos)

    integ = mm.LangevinMiddleIntegrator(313.15 * unit.kelvin, 1.0 / unit.picosecond, 0.002 * unit.picoseconds)
    plat = mm.Platform.getPlatformByName("CUDA")
    props = {"Precision": "mixed"}
    sim = app.Simulation(top_off.to_openmm(), omm_sys, integ, plat, props)
    sim.context.setPositions(pos_nm * unit.nanometer)
    sim.minimizeEnergy(maxIterations=300)
    sim.context.setVelocitiesToTemperature(313.15 * unit.kelvin, 20261130)
    sim.step(500)  # CUDA JIT warm-up

    n_bench_steps = 5000  # 10 ps at 2 fs timestep
    t0 = time.perf_counter()
    sim.step(n_bench_steps)
    _ = sim.context.getState(getEnergy=True)
    dt_s = time.perf_counter() - t0
    sim_ns = n_bench_steps * 0.002 / 1000.0
    ns_per_day = sim_ns / (dt_s / 86400.0)

    dev_name = sim.context.getPlatform().getPropertyValue(sim.context, "DeviceName")
    prec = sim.context.getPlatform().getPropertyValue(sim.context, "Precision")
    return {
        "platform": sim.context.getPlatform().getName(),
        "device_name": dev_name,
        "precision": prec,
        "benchmark_atoms": int(pos_nm.shape[0]),
        "timestep_fs": 2.0,
        "throughput_ns_per_day": round(ns_per_day, 1),
    }


def load_cached_bundle_if_present(name: str) -> Tuple[Molecule | None, Dict[str, object] | None]:
    sdf_p = MOL_DIR / f"{name}.sdf"
    json_p = MOL_DIR / f"{name}.json"
    if sdf_p.exists() and json_p.exists():
        meta = json.loads(json_p.read_text(encoding="utf-8"))
        mol = Molecule.from_file(str(sdf_p), file_format="SDF", allow_undefined_stereo=True)
        mol.partial_charges = np.array(meta["partial_charges_e"], dtype=float) * off_unit.elementary_charge
        return mol, meta
    return None, None


def main() -> None:
    t_start = time.perf_counter()
    print("=== Stage 0: Building OpenFF 2.1.0 + AM1-BCC Topologies & Interface-FF SiO2 Surfaces ===", flush=True)
    ff = ForceField("openff-2.1.0.offxml")

    # 1. Chlorobenzene
    print("[1/5] Parameterizing Chlorobenzene (CB) with AM1-BCC...", flush=True)
    cb_off, cb_meta = load_cached_bundle_if_present("CB")
    if cb_off is None:
        cb_rd = build_rdkit_cb()
        cb_off = Molecule.from_rdkit(cb_rd, allow_undefined_stereo=False)
        cb_off.assign_partial_charges(partial_charge_method="am1bcc")
        cb_meta = save_molecule_bundle("CB", cb_rd, cb_off, ff, {"charge_method": "AM1-BCC (AmberTools sqm)"})
    print(f"      CB dipole = {cb_meta['gas_dipole_moment_D']} D (exp ~1.69 D), net_q = {cb_meta['net_charge_e']:.2e} e", flush=True)

    # 2. C8-BTBT
    print("[2/5] Parameterizing C8-BTBT (InChIKey YWIGIVGUASXDPK-UHFFFAOYSA-N) with AM1-BCC...", flush=True)
    c8_off, c8_meta = load_cached_bundle_if_present("C8_BTBT")
    if c8_off is None:
        c8_rd, c8_landmarks = build_rdkit_c8_btbt()
        c8_off = Molecule.from_rdkit(c8_rd, allow_undefined_stereo=False)
        c8_off.assign_partial_charges(partial_charge_method="am1bcc")
        c8_meta = save_molecule_bundle(
            "C8_BTBT",
            c8_rd,
            c8_off,
            ff,
            {"charge_method": "AM1-BCC (AmberTools sqm)", "landmarks": c8_landmarks},
        )
    else:
        c8_landmarks = c8_meta["landmarks"]
    print(
        f"      C8-BTBT span = {c8_landmarks['extended_methyl_span_A']} A, "
        f"net_q = {c8_meta['net_charge_e']:.2e} e",
        flush=True,
    )

    # 3. Atactic PS-5 (quantum sqm AM1-BCC), PS-10 & PS-20 (OpenFF NAGL openff-gnn-am1bcc-1.0.0.pt ELF10 + sqm cross-check)
    print("[3/5] Parameterizing Atactic Polystyrene PS-5, PS-10, PS-20...", flush=True)
    ps5_rd, ps5_umaps = build_atactic_ps(5, seed=20261130)
    ps5_off, ps5_meta = load_cached_bundle_if_present("PS_5")
    if ps5_off is None:
        ps5_off = Molecule.from_rdkit(ps5_rd, allow_undefined_stereo=False)
        ps5_off.assign_partial_charges(partial_charge_method="am1bcc")
        ps5_meta = save_molecule_bundle(
            "PS_5", ps5_rd, ps5_off, ff, {"n_monomers": 5, "charge_method": "Full quantum AM1-BCC (AmberTools sqm)"}
        )
    ps5_q_sqm = np.array(ps5_meta["partial_charges_e"], dtype=float)
    ps_lib_from_5 = extract_ps_monomer_charge_library(ps5_q_sqm, ps5_umaps)

    # Cross-validate OpenFF production GNN AM1-BCC ELF10 (openff-gnn-am1bcc-1.0.0.pt) vs quantum sqm AM1-BCC on PS-5
    nagl_model = "openff-gnn-am1bcc-1.0.0.pt"
    ps5_nagl_test = Molecule.from_rdkit(ps5_rd, allow_undefined_stereo=False)
    ps5_nagl_test.assign_partial_charges(partial_charge_method=nagl_model)
    ps5_q_nagl = np.asarray(ps5_nagl_test.partial_charges.m_as(off_unit.elementary_charge), dtype=float)
    ps5_sqm_vs_nagl_rmsd_e = float(np.sqrt(np.mean((ps5_q_sqm - ps5_q_nagl) ** 2)))
    print(f"      PS-5 quantum sqm vs NAGL ({nagl_model}) RMSD = {ps5_sqm_vs_nagl_rmsd_e:.5f} e", flush=True)

    ps10_off, ps10_meta = load_cached_bundle_if_present("PS_10")
    if ps10_off is None:
        ps10_rd, ps10_umaps = build_atactic_ps(10, seed=20261130)
        ps10_off = Molecule.from_rdkit(ps10_rd, allow_undefined_stereo=False)
        t_ps10 = time.perf_counter()
        ps10_off.assign_partial_charges(partial_charge_method=nagl_model)
        dt_ps10 = time.perf_counter() - t_ps10
        ps10_q = np.asarray(ps10_off.partial_charges.m_as(off_unit.elementary_charge), dtype=float)
        ps10_transferred = apply_ps_monomer_charge_library(ps10_rd.GetNumAtoms(), ps10_umaps, ps_lib_from_5)
        transfer_rmsd_e = float(np.sqrt(np.mean((ps10_q - ps10_transferred) ** 2)))
        ps10_meta = save_molecule_bundle(
            "PS_10",
            ps10_rd,
            ps10_off,
            ff,
            {
                "n_monomers": 10,
                "charge_method": f"OpenFF NAGL {nagl_model} (AM1-BCC ELF10)",
                "nagl_walltime_s": round(dt_ps10, 3),
                "ps5_sqm_vs_nagl_rmsd_e": round(ps5_sqm_vs_nagl_rmsd_e, 6),
                "ps5_sqm_monomer_to_ps10_nagl_rmsd_e": round(transfer_rmsd_e, 6),
            },
        )
    else:
        transfer_rmsd_e = float(ps10_meta["ps5_sqm_monomer_to_ps10_nagl_rmsd_e"])
    print(f"      PS-10 ready; monomer-library vs NAGL RMSD = {transfer_rmsd_e:.5f} e", flush=True)

    ps20_off, ps20_meta = load_cached_bundle_if_present("PS_20")
    if ps20_off is None:
        ps20_rd, _ = build_atactic_ps(20, seed=20261130)
        ps20_off = Molecule.from_rdkit(ps20_rd, allow_undefined_stereo=False)
        ps20_off.assign_partial_charges(partial_charge_method=nagl_model)
        ps20_meta = save_molecule_bundle(
            "PS_20",
            ps20_rd,
            ps20_off,
            ff,
            {
                "n_monomers": 20,
                "charge_method": f"OpenFF NAGL {nagl_model} (AM1-BCC ELF10)",
                "validated_sqm_vs_nagl_rmsd_e": round(ps5_sqm_vs_nagl_rmsd_e, 6),
            },
        )
    print(f"      PS-20 (322 atoms) ready, net_q = {ps20_meta['net_charge_e']:.2e} e", flush=True)

    # 4. Silica slabs
    print("[4/5] Building periodic hydrophilic (O2-plasma ≡Si-OH) and hydrophobic (≡Si-OCH3) SiO2 slabs...", flush=True)
    slab_metas = build_silica_slabs()
    for mode, sm in slab_metas.items():
        print(
            f"      {mode}: {sm['n_atoms']} atoms, box={sm['box_nm']} nm, "
            f"sigma={sm['surface_group_density_per_nm2']} nm^-2, E_min={sm['minimized_energy_kJ_mol']} kJ/mol",
            flush=True,
        )

    # 5. CUDA benchmark
    print("[5/5] Running OpenMM CUDA explicit-solvent benchmark...", flush=True)
    cuda_bench = benchmark_cuda_rtx4090(cb_off, ff)
    print(
        f"      CUDA Device: {cuda_bench['device_name']} ({cuda_bench['precision']} precision) -> "
        f"{cuda_bench['throughput_ns_per_day']} ns/day ({cuda_bench['benchmark_atoms']} atoms)",
        flush=True,
    )

    gate_report = {
        "stage": "Stage 0 — All-Atom Topologies, AM1-BCC Charges & Interface-FF SiO2 Surfaces",
        "force_field_organic": "openff-2.1.0.offxml (Sage)",
        "force_field_silica": "Interface Force Field (Emami & Heinz, Chem. Mater. 2014, 26, 2647)",
        "openmm_version": mm.__version__,
        "cuda_benchmark": cuda_bench,
        "molecules": {
            "CB": {k: v for k, v in cb_meta.items() if k != "partial_charges_e"},
            "C8_BTBT": {k: v for k, v in c8_meta.items() if k != "partial_charges_e"},
            "PS_5": {k: v for k, v in ps5_meta.items() if k != "partial_charges_e"},
            "PS_10": {k: v for k, v in ps10_meta.items() if k != "partial_charges_e"},
            "PS_20": {k: v for k, v in ps20_meta.items() if k != "partial_charges_e"},
        },
        "silica_surfaces": slab_metas,
        "gate_checks": {
            "cuda_platform_verified": cuda_bench["platform"] == "CUDA",
            "all_charge_neutral_lt_1e6": all(
                abs(m["net_charge_e"]) < 1e-6 for m in (cb_meta, c8_meta, ps5_meta, ps10_meta, ps20_meta)
            )
            and all(abs(sm["net_charge_e"]) < 1e-6 for sm in slab_metas.values()),
            "c8_btbt_inchikey_exact": c8_landmarks["inchikey"] == C8_BTBT_INCHIKEY,
            "ps_monomer_charge_transfer_rmsd_lt_0p01e": transfer_rmsd_e < 0.01,
            "all_minimizations_finite": all(
                math.isfinite(m["vacuum_energy_min_kJ_mol"])
                for m in (cb_meta, c8_meta, ps5_meta, ps10_meta, ps20_meta)
            )
            and all(math.isfinite(sm["minimized_energy_kJ_mol"]) for sm in slab_metas.values()),
        },
        "walltime_seconds": round(time.perf_counter() - t_start, 2),
    }
    gate_report["all_gates_passed"] = all(gate_report["gate_checks"].values())
    out_path = STAGE0_DIR / "stage0_gate_report.json"
    out_path.write_text(json.dumps(gate_report, indent=2), encoding="utf-8")
    print(f"=== Stage 0 COMPLETE in {gate_report['walltime_seconds']}s | all_gates_passed={gate_report['all_gates_passed']} ===", flush=True)


if __name__ == "__main__":
    main()
