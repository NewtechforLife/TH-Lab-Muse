#!/usr/bin/env python3
"""Single-trajectory MM-GBSA rescoring of saved docking poses (no redocking).

Method (documented limits in the report):
  - Protein: Amber ff14SB (OpenMM amber14-all.xml).
  - Ligand: OpenFF SMIRNOFF (Sage / openff-2.2.0); charges AM1-BCC if
    AmberTools is present, else MMFF94 (recorded per run).
  - Systems are built separately (protein via OpenMM ForceField, ligand via
    OpenFF) and merged by copying forces with index offsets (openmmforcefields
    is not installable here: no PyPI version, GitHub clone fails).
  - Implicit solvent: GBSA-OBC2 added manually as a single GBSAOBCForce
    (igb=5 equivalent; NOT Amber GB-Neck2/igb=8, which OpenMM does not
    implement). Salt screening is NOT included (Amber igb=5 default is 0).
    Surface-area coefficient 0.005 kcal/mol/A^2 (2.092 kJ/mol/nm^2).
    GBSA per-particle (radius, scale) use Amber mbondi2 ELEMENT-based values
    (see GBSA_PARAMS); the amber10_obc.xml table could not be used because
    its numeric type numbering does not match amber10.xml (verified:
    H and C distributions identical). Absolute dG depends on this choice;
    ranking is the focus.
  - Single trajectory: minimise the complex (LBFGS, maxIterations as set),
    then E(complex) - E(receptor) - E(ligand) from the SAME minimised
    coordinates (internal energies cancel; no entropy term).
  - Receptor HETATM (NAM, waters) stripped; implicit solvent replaces them.

Inputs: saved multi-MODEL poses.pdbqt from the screens (top pose = MODEL 1),
crystal poses for validation, isomeric SMILES from the PDBQT REMARK SMILES
(fallback: library CSVs).

Usage (run from ~/workspace/longevity-screening/):
  python scripts/mm_gbsa.py validate        # reference complexes (checkpointed)
  python scripts/mm_gbsa.py nampt           # top 10 + references, top pose
  python scripts/mm_gbsa.py mtor
  python scripts/mm_gbsa.py bclxl --min-steps 20
  python scripts/mm_gbsa.py sirt1 --min-steps 20
  python scripts/mm_gbsa.py ampk --min-steps 20
  python scripts/mm_gbsa.py nampt --extra-poses 3   # top 3 also poses 2-3
Writes results/mm_gbsa/<target>.json (checkpointed per compound) and
results/mm_gbsa/<target>_extra.json for extra poses.
"""
import argparse
import json
import os
import sys
import time

ROOT = os.path.expanduser("~/workspace/longevity-screening")
sys.path.insert(0, ROOT)

import numpy as np

TARGETS = {
    "nampt": {
        "receptor_pdb": "phase3/data/8DSC/receptor_v3.pdb",
        "summary": "phase3/results/screen_8DSC/summary_full.json",
        "poses_root": "phase3/results/screen_8DSC",
        "top_n": 10,
        "extra_refs": ["nat", "sbi-797812"],
        "box_center": (14.404, 1.381, -6.071),
    },
    "mtor": {
        "receptor_pdb": "mtor/data/4JT5/receptor.pdb",
        "summary": "mtor/results/screen_4JT5/summary_full.json",
        "poses_root": "mtor/results/screen_4JT5",
        "top_n": 10,
        "extra_refs": ["pp242", "genistein"],  # genistein: Vina 15th but top-3 new candidate (ADMET)
        "box_center": None,
    },
    # BCL-xL top 10 already contains all reference/control inhibitors except
    # ABT-737 (13th); SIRT1 top 10 already contains 4TQ/SRT1720/SRT2183/
    # SRT2104. Hence no extra_refs for either (top-10 + refs rule).
    "bclxl": {
        "receptor_pdb": "bcl2/data/4QVX/receptor.pdb",
        "summary": "bcl2/results/screen_4QVX/summary.json",
        "poses_root": "bcl2/results/screen_4QVX",
        "top_n": 10,
        "extra_refs": [],
        "box_center": (-19.186, 3.783, 5.752),
    },
    "sirt1": {
        "receptor_pdb": "sirt1/data/4ZZJ/receptor.pdb",
        "summary": "sirt1/results/screen_4ZZJ/summary.json",
        "poses_root": "sirt1/results/screen_4ZZJ",
        "top_n": 10,
        "extra_refs": [],
        "box_center": (-0.558, 44.823, -0.327),
    },
    # AMPK top 10 already contains all four reference activators
    # (991/MK-8722/PF-739/A-769662, ranks 1-4). Hence no extra_refs.
    "ampk": {
        "receptor_pdb": "ampk/data/4CFE/receptor.pdb",
        "summary": "ampk/results/screen_4CFE/summary.json",
        "poses_root": "ampk/results/screen_4CFE",
        "top_n": 10,
        "extra_refs": [],
        "box_center": (476.900, 42.270, 987.993),
    },
}

VALIDATE = [
    # (name, receptor pdb, crystal ligand pdb, box center or None,
    #  poses.pdbqt supplying the SMILES template, or None for legacy prep)
    ("NP-A1-R", "phase3/data/8DSC/receptor_v3.pdb", "phase3/data/NP_A1_R_crystal.pdb", None, None),
    ("NAT", "phase3/data/7ENQ/receptor_v2.pdb", "phase3/data/NAT_crystal.pdb", None, None),
    ("PP242", "mtor/data/4JT5/receptor.pdb", "mtor/data/PP242_crystal.pdb", None, None),
    ("A-1155463", "bcl2/data/4QVX/receptor.pdb", "bcl2/data/A1155463_crystal.pdb",
     (-19.186, 3.783, 5.752), "bcl2/results/screen_4QVX/a-1155463/poses.pdbqt"),
    ("4TQ", "sirt1/data/4ZZJ/receptor.pdb", "sirt1/data/4TQ_crystal.pdb",
     (-0.558, 44.823, -0.327), "sirt1/results/screen_4ZZJ/4tq/poses.pdbqt"),
    ("compound 991", "ampk/data/4CFE/receptor.pdb", "ampk/data/C991_crystal.pdb",
     (476.900, 42.270, 987.993), "ampk/results/screen_4CFE/compound_991/poses.pdbqt"),
]

KJ_TO_KCAL = 1.0 / 4.184

# Amber mbondi2 element-based OBC parameters (radius nm, scale).
# Source: Onufriev-Bashford-Case / Amber mbondi2 set (igb=5).
GBSA_PARAMS = {
    "H": (0.120, 0.85),
    "C": (0.170, 0.72),
    "N": (0.155, 0.79),
    "O": (0.150, 0.85),
    "S": (0.180, 0.72),
    "P": (0.185, 0.86),
    "F": (0.147, 0.72),
    "Cl": (0.175, 0.72),
    "Br": (0.185, 0.72),
    "I": (0.198, 0.72),
}
GBSA_FALLBACK = (0.170, 0.72)  # Bondi-like radius, scale 0.72
GBSA_SA_KJ_PER_NM2 = 2.092  # = 0.005 kcal/mol/A^2


# ----------------------------------------------------------------- ligand prep
def parse_pdbqt_models(path):
    """Split a multi-MODEL poses.pdbqt into (smiles, [models]).

    Each model: list of (element, x, y, z) atom tuples in file order.
    SMILES taken from the REMARK SMILES line (isomeric SMILES used for docking).
    """
    models, cur, smiles = [], None, None
    with open(path) as fh:
        for line in fh:
            if line.startswith("REMARK SMILES ") and smiles is None:
                smiles = line.split("REMARK SMILES", 1)[1].strip()
            elif line.startswith("MODEL"):
                cur = []
                models.append(cur)
            elif line.startswith("ENDMDL"):
                cur = None
            elif line.startswith("ATOM") and cur is not None:
                # PDBQT ATOM columns: x 31-38, y 39-46, z 47-54.
                # Element is the atom NAME field (cols 13-16); the trailing
                # token is the AutoDock type (A/C/HD/NA/OA...), not the element.
                try:
                    el = line[12:16].strip().capitalize()
                    x, y, z = float(line[30:38]), float(line[38:46]), float(line[46:54])
                except ValueError:
                    continue
                cur.append((el, x, y, z))
    return smiles, models


def mol_from_pose(smiles, atoms):
    """Build an RDKit mol with the pose coordinates, bond orders from SMILES."""
    from rdkit import Chem
    from rdkit.Chem import AllChem

    template = Chem.MolFromSmiles(smiles)
    if template is None:
        raise ValueError(f"bad SMILES: {smiles}")
    # Build a PDB block from the pose atoms (order = file order).
    # Element at cols 77-78 (10 spaces after tempFactor, cols 61-66).
    lines = []
    for i, (el, x, y, z) in enumerate(atoms, start=1):
        lines.append(
            f"HETATM{i:5d} {el:>2s}   UNL     1    {x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00          {el:>2s}"
        )
    pdbblock = "\n".join(lines) + "\n"
    mol = Chem.MolFromPDBBlock(pdbblock, sanitize=False, removeHs=False)
    if mol is None:
        raise ValueError("MolFromPDBBlock failed")
    try:
        mol = AllChem.AssignBondOrdersFromTemplate(template, mol)
        Chem.SanitizeMol(mol)
    except Exception:
        # Distance-based bond perception in the PDB mol can create wrong
        # bonds (e.g. valence-5 N; venetoclax nitro group). Fallbacks:
        # (1) distance-graph query match (element + connectivity only,
        #     charges/aromaticity stripped), heavy atoms fixed at pose
        #     coordinates, Hs embedded;
        # (2) substructure match against the PDB-perceived mol.
        try:
            mol = _mol_from_pose_distance_graph(template, atoms)
        except Exception:
            mol = _mol_from_pose_embed(template, mol)
    # Pose PDBQT carries polar H only; compare heavy atoms, not total atoms.
    if mol.GetNumHeavyAtoms() != template.GetNumHeavyAtoms():
        raise ValueError(
            f"heavy atom count mismatch: pose {mol.GetNumHeavyAtoms()} vs template {template.GetNumHeavyAtoms()}"
        )
    return mol


def _distance_graph_match(template, atoms):
    """Match SMILES template to heavy atoms by element + connectivity.

    Builds a graph with bonds between heavy atoms closer than 1.95 A
    (longest common heavy-heavy bond here is C-Cl ~1.72 / S-C ~1.77 A;
    nearest non-bonded heavy pair in venetoclax pose is 2.20 A), then
    matches a generic-bond, charge/aromaticity-stripped template query.
    Returns (match, heavy_atoms); match[t_idx] = index into heavy_atoms.
    """
    import itertools
    import math

    from rdkit import Chem
    from rdkit.Chem import AllChem
    from rdkit.Geometry import Point3D

    heavy = [a for a in atoms if a[0] != "H"]
    if len(heavy) != template.GetNumHeavyAtoms():
        raise ValueError(
            f"heavy atom count mismatch: pose {len(heavy)} vs template {template.GetNumHeavyAtoms()}"
        )
    em = Chem.RWMol()
    for el, x, y, z in heavy:
        em.AddAtom(Chem.Atom(el))
    for i, j in itertools.combinations(range(len(heavy)), 2):
        if math.dist(heavy[i][1:], heavy[j][1:]) < 1.95:
            em.AddBond(i, j, Chem.BondType.SINGLE)
    pose = em.GetMol()
    qt = Chem.RWMol(template)
    for a in qt.GetAtoms():
        a.SetFormalCharge(0)
        a.SetIsAromatic(False)
        a.SetNumExplicitHs(0)
    for b in qt.GetBonds():
        b.SetBondType(Chem.BondType.SINGLE)
        b.SetIsAromatic(False)
    params = AllChem.AdjustQueryParameters()
    params.makeBondsGeneric = True
    query = AllChem.AdjustQueryProperties(qt.GetMol(), params)
    match = pose.GetSubstructMatch(query)
    if len(match) != template.GetNumHeavyAtoms():
        raise ValueError(
            f"distance-graph match failed: {len(match)} of {template.GetNumHeavyAtoms()}"
        )
    return match, heavy


def _mol_from_pose_distance_graph(template, atoms):
    """Fallback: template mol, heavy atoms at pose coords, Hs embedded."""
    from rdkit import Chem
    from rdkit.Chem import AllChem
    from rdkit.Geometry import Point3D

    match, heavy = _distance_graph_match(template, atoms)
    # Heavy atoms fixed at pose coords; Hs placed geometrically.
    # (EmbedMolecule with a full coordMap failed for the AMPK activators,
    # whose [nH] ring N breaks AssignBondOrdersFromTemplate; addCoords is
    # the same H placement used for crystal ligands in
    # mol_from_pdb_with_smiles. Only this fallback path changes.)
    mol = Chem.RWMol(template)
    conf = Chem.Conformer(template.GetNumAtoms())
    for t_idx, p_idx in enumerate(match):
        _, x, y, z = heavy[p_idx]
        conf.SetAtomPosition(t_idx, Point3D(x, y, z))
    mol.AddConformer(conf, assignId=True)
    return Chem.AddHs(mol.GetMol(), addCoords=True)


def _mol_from_pose_embed(template, pose_mol):
    """Fallback: SMILES mol with heavy atoms fixed at pose coordinates.

    Heavy atoms are matched to the pose by substructure match with
    unspecified bond types; hydrogens are placed by distance geometry.
    """
    from rdkit import Chem
    from rdkit.Chem import AllChem
    from rdkit.Geometry import Point3D

    query = Chem.Mol(template)
    for b in query.GetBonds():
        b.SetBondType(Chem.BondType.UNSPECIFIED)
    match = pose_mol.GetSubstructMatch(query)
    if len(match) != template.GetNumHeavyAtoms():
        raise ValueError(
            f"substructure match failed: {len(match)} of {template.GetNumHeavyAtoms()} heavy atoms"
        )
    mol = Chem.AddHs(template)
    coord_map = {}
    conf = pose_mol.GetConformer()
    for t_idx, p_idx in enumerate(match):
        p = conf.GetAtomPosition(p_idx)
        coord_map[t_idx] = Point3D(p.x, p.y, p.z)
    res = AllChem.EmbedMolecule(mol, coordMap=coord_map, useRandomCoords=True, randomSeed=42)
    if res != 0:
        raise ValueError("EmbedMolecule failed in fallback")
    return mol


def mol_from_pdb_file(path):
    """RDKit mol (with coordinates) from a crystal ligand PDB file.

    Legacy prep: bond orders are perceived from distances. For heavy-atom-
    only crystal files this over-protonates (e.g. A-1155463: 111 atoms
    after OpenFF H addition vs 79 for the correct formula), so prefer
    mol_from_pdb_with_smiles when a SMILES template is available.
    """
    from rdkit import Chem

    mol = Chem.MolFromPDBFile(path, sanitize=False, removeHs=False)
    if mol is None:
        raise ValueError(f"MolFromPDBFile failed: {path}")
    Chem.SanitizeMol(mol)
    return mol


def mol_from_pdb_with_smiles(crystal_pdb, poses_pdbqt):
    """Crystal ligand mol: SMILES bond orders, crystal heavy-atom coords.

    SMILES taken from the docking poses.pdbqt REMARK (same library input);
    heavy atoms matched to crystal coordinates by connectivity; Hs placed
    geometrically (AddHs addCoords), not embedded.
    """
    from rdkit import Chem
    from rdkit.Geometry import Point3D

    smiles, _ = parse_pdbqt_models(poses_pdbqt)
    template = Chem.MolFromSmiles(smiles)
    if template is None:
        raise ValueError(f"bad SMILES in {poses_pdbqt}: {smiles}")
    atoms = []
    with open(crystal_pdb) as fh:
        for line in fh:
            if line.startswith("HETATM"):
                atoms.append((
                    line[76:78].strip().capitalize(),
                    float(line[30:38]), float(line[38:46]), float(line[46:54]),
                ))
    match, heavy = _distance_graph_match(template, atoms)
    mol = Chem.RWMol(template)
    conf = Chem.Conformer(template.GetNumAtoms())
    for t_idx, p_idx in enumerate(match):
        _, x, y, z = heavy[p_idx]
        conf.SetAtomPosition(t_idx, Point3D(x, y, z))
    mol.AddConformer(conf, assignId=True)
    return Chem.AddHs(mol.GetMol(), addCoords=True)


# ----------------------------------------------------------------- receptor prep
_AA = {
    "ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE",
    "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL",
    "HID", "HIE", "HIP", "ASH", "GLH", "CYX", "MSE",
}


def _plain_vec3_nm(p):
    """Position element -> plain (unitless) Vec3 in nm.

    Modeller wraps a plain list of Vec3 as a Quantity in nm; a list of
    Quantity Vec3s double-wraps and breaks addHydrogens' cell list, so
    positions returned here are always plain Vec3 (nm).
    """
    from openmm import Vec3, unit as _unit

    if hasattr(p, "value_in_unit"):
        v = p.value_in_unit(_unit.nanometer)
        return Vec3(float(v[0]), float(v[1]), float(v[2]))
    return Vec3(float(p[0]), float(p[1]), float(p[2]))


def _oxt_position_nm(positions, res_atoms):
    """Position (nm) for a missing C-terminal OXT, trigonal-planar geometry.

    OXT lies ~1.25 A from C, in the CA-C-O plane, opposite the C->CA and
    C->O directions (their sum negated, normalised).
    """
    from openmm import unit as _unit

    C = np.array(positions[res_atoms["C"].index].value_in_unit(_unit.nanometer))
    CA = np.array(positions[res_atoms["CA"].index].value_in_unit(_unit.nanometer))
    O = np.array(positions[res_atoms["O"].index].value_in_unit(_unit.nanometer))
    u = CA - C
    u = u / np.linalg.norm(u)
    v = O - C
    v = v / np.linalg.norm(v)
    d = -(u + v)
    d = d / np.linalg.norm(d)
    return C + 0.125 * d


def split_chains_at_gaps(topology, positions):
    """Split topology chains where the peptide bond is missing (chain break).

    Crystal constructs have missing loops / trimmed regions: consecutive
    residues whose C-N distance is far above a peptide bond (~1.33 A) are
    not bonded, so the standard residue template fails ("missing 1 C atom").
    Splitting makes each fragment a chain, so its ends get N-/C-terminal
    templates. Missing C-terminal OXT atoms are added (trigonal-planar
    placement; relaxed by minimisation; far from the pocket, and the
    contribution cancels between complex and receptor-only).
    Atom order is preserved (OXT appended right after its residue's atoms).
    Returns (new_topology, new_positions) with positions in nm Vec3.
    """
    from openmm.app import Topology
    from openmm.app import element as _elem
    from openmm import Vec3, unit as _unit

    new_topo = Topology()
    new_pos = []
    for chain in topology.chains():
        residues = list(chain.residues())
        fragments, start = [], 0
        for i in range(len(residues) - 1):
            r1, r2 = residues[i], residues[i + 1]
            c_atom = next((a for a in r1.atoms() if a.name == "C"), None)
            n_atom = next((a for a in r2.atoms() if a.name == "N"), None)
            bonded = False
            if c_atom is not None and n_atom is not None:
                p1 = positions[c_atom.index].value_in_unit(_unit.nanometer)
                p2 = positions[n_atom.index].value_in_unit(_unit.nanometer)
                d = float(np.linalg.norm(np.array(p1) - np.array(p2)))
                if d < 0.18:  # nm; peptide bond ~0.133 nm
                    bonded = True
            if not bonded:
                fragments.append(residues[start : i + 1])
                start = i + 1
        fragments.append(residues[start:])
        for frag in fragments:
            new_chain = new_topo.addChain()
            atom_map = {}
            for ri, res in enumerate(frag):
                new_res = new_topo.addResidue(res.name, new_chain, res.id, res.insertionCode)
                res_atoms = {a.name: a for a in res.atoms()}
                for a in res.atoms():
                    atom_map[a.index] = new_topo.addAtom(a.name, a.element, new_res, a.id)
                    new_pos.append(_plain_vec3_nm(positions[a.index]))
                if ri == len(frag) - 1 and "OXT" not in res_atoms and "C" in res_atoms \
                        and "CA" in res_atoms and "O" in res_atoms:
                    oxt = _oxt_position_nm(positions, res_atoms)
                    oxt_atom = new_topo.addAtom("OXT", _elem.oxygen, new_res, None)
                    new_topo.addBond(atom_map[res_atoms["C"].index], oxt_atom)
                    new_pos.append(Vec3(float(oxt[0]), float(oxt[1]), float(oxt[2])))
            for bond in topology.bonds():
                a1, a2 = bond.atom1, bond.atom2
                if a1.index in atom_map and a2.index in atom_map:
                    new_topo.addBond(atom_map[a1.index], atom_map[a2.index], bond.order)
    return new_topo, new_pos


def prep_receptor(pdb_path, box_center, cache):
    """Return (topology, positions, removed) for the receptor, H added.

    Strips all HETATM (NAM, waters, ions). Incomplete residues far from the
    pocket are deleted (recorded); failure near the pocket aborts.
    """
    from openmm.app import Modeller, PDBFile

    if pdb_path in cache:
        return cache[pdb_path]
    pdb = PDBFile(pdb_path)
    modeller = Modeller(pdb.topology, pdb.positions)
    to_delete = [r for r in modeller.topology.residues() if r.name not in _AA]
    if to_delete:
        modeller.delete(to_delete)
    topo, pos = modeller.topology, modeller.positions
    removed = []
    for _ in range(25):  # AMPK 4CFE has 14 truncated side chains (all >=34.5 A from pocket)
        # Split chains at peptide-bond gaps (+ add missing OXT) BEFORE
        # addHydrogens, so fragment ends get correct terminal hydrogens.
        # A fresh Modeller each attempt: a failed addHydrogens may leave
        # partial state, and a deletion creates a new gap to re-split.
        topo, pos = split_chains_at_gaps(topo, pos)
        m = Modeller(topo, pos)
        try:
            m.addHydrogens()
            # Dry-run system build: createSystem is stricter than
            # addHydrogens (e.g. incomplete side chains that addHydrogens
            # tolerates). Catch the failure here so the residue can be
            # deleted (if far from the pocket) and prep retried.
            from openmm.app import ForceField as _FF, NoCutoff as _NC

            _FF("amber14-all.xml").createSystem(
                m.topology, nonbondedMethod=_NC, constraints=None, removeCMMotion=False
            )
            break
        except ValueError as e:
            import re

            mm = re.search(r"residue (\d+)", str(e))
            if not mm:
                raise
            rid = int(mm.group(1))
            target = None
            for res in m.topology.residues():
                if res.index == rid:
                    target = res
                    break
            if target is None:
                for res in m.topology.residues():
                    if res.id == str(rid):
                        target = res
                        break
            if target is None:
                raise
            apos = [m.positions[a.index] for a in target.atoms()]
            c = np.mean([[p.x, p.y, p.z] for p in apos], axis=0) * 10.0 if apos else np.array([0.0, 0.0, 0.0])
            d = float(np.linalg.norm(c - np.array(box_center))) if box_center else 999.0
            if d < 20.0:
                raise RuntimeError(
                    f"incomplete residue {target.name}{target.id} only {d:.1f} A from pocket; aborting"
                )
            m.delete([target])
            removed.append(f"{target.name}{target.id} ({d:.0f} A from pocket)")
            topo, pos = m.topology, m.positions
    else:
        raise RuntimeError("addHydrogens failed repeatedly")
    out = (m.topology, m.positions, removed)
    cache[pdb_path] = out
    return out


# ----------------------------------------------------------------- system build
def _copy_force(force, offset, out_sys):
    """Copy one OpenMM force into out_sys with particle indices shifted."""
    from openmm import (
        HarmonicBondForce, HarmonicAngleForce, PeriodicTorsionForce,
        NonbondedForce, CMMotionRemover,
    )

    if isinstance(force, CMMotionRemover):
        return
    if isinstance(force, HarmonicBondForce):
        nf = HarmonicBondForce()
        for i in range(force.getNumBonds()):
            a1, a2, length, k = force.getBondParameters(i)
            nf.addBond(a1 + offset, a2 + offset, length, k)
        out_sys.addForce(nf)
    elif isinstance(force, HarmonicAngleForce):
        nf = HarmonicAngleForce()
        for i in range(force.getNumAngles()):
            a1, a2, a3, angle, k = force.getAngleParameters(i)
            nf.addAngle(a1 + offset, a2 + offset, a3 + offset, angle, k)
        out_sys.addForce(nf)
    elif isinstance(force, PeriodicTorsionForce):
        nf = PeriodicTorsionForce()
        for i in range(force.getNumTorsions()):
            a1, a2, a3, a4, per, phase, k = force.getTorsionParameters(i)
            nf.addTorsion(a1 + offset, a2 + offset, a3 + offset, a4 + offset, per, phase, k)
        out_sys.addForce(nf)
    elif isinstance(force, NonbondedForce):
        nf = NonbondedForce()
        nf.setNonbondedMethod(force.getNonbondedMethod())
        try:
            nf.setCutoffDistance(force.getCutoffDistance())
        except Exception:
            pass
        for i in range(force.getNumParticles()):
            q, sig, eps = force.getParticleParameters(i)
            nf.addParticle(q, sig, eps)
        for i in range(force.getNumExceptions()):
            p1, p2, qp, sig, eps = force.getExceptionParameters(i)
            nf.addException(p1 + offset, p2 + offset, qp, sig, eps)
        out_sys.addForce(nf)
    else:
        raise TypeError(f"unsupported force type in merge: {type(force).__name__}")


def merge_systems(sys_a, sys_b):
    """New System = sys_a particles/forces + sys_b particles/forces (offset).

    NonbondedForces are merged into ONE force spanning all particles:
    OpenMM requires each NonbondedForce to have exactly as many particles
    as its System, so two partial NonbondedForces are invalid.
    """
    from openmm import System, NonbondedForce

    out = System()
    for s in (sys_a, sys_b):
        for i in range(s.getNumParticles()):
            out.addParticle(s.getParticleMass(i))
    n_a = sys_a.getNumParticles()
    nb_forces = []
    for f in sys_a.getForces():
        if isinstance(f, NonbondedForce):
            nb_forces.append((f, 0))
        else:
            _copy_force(f, 0, out)
    for f in sys_b.getForces():
        if isinstance(f, NonbondedForce):
            nb_forces.append((f, n_a))
        else:
            _copy_force(f, n_a, out)
    if nb_forces:
        nf = NonbondedForce()
        first = nb_forces[0][0]
        nf.setNonbondedMethod(first.getNonbondedMethod())
        try:
            nf.setCutoffDistance(first.getCutoffDistance())
        except Exception:
            pass
        for f, off in nb_forces:
            for i in range(f.getNumParticles()):
                q, sig, eps = f.getParticleParameters(i)
                nf.addParticle(q, sig, eps)
        for f, off in nb_forces:
            for i in range(f.getNumExceptions()):
                p1, p2, qp, sig, eps = f.getExceptionParameters(i)
                nf.addException(p1 + off, p2 + off, qp, sig, eps)
        out.addForce(nf)
    return out


def add_gbsa(system, topology, charges):
    """Add one GBSAOBCForce (OBC2) with element-based mbondi2 radii/scales."""
    from openmm import GBSAOBCForce

    f = GBSAOBCForce()
    f.setNonbondedMethod(GBSAOBCForce.NoCutoff)
    f.setSolventDielectric(78.5)
    f.setSoluteDielectric(1.0)
    f.setSurfaceAreaEnergy(GBSA_SA_KJ_PER_NM2)
    for atom, q in zip(topology.atoms(), charges):
        el = atom.element
        sym = el.symbol if hasattr(el, "symbol") else el
        r, s = GBSA_PARAMS.get(sym, GBSA_FALLBACK)
        f.addParticle(q, r, s)
    system.addForce(f)
    return f


def _nb_charges(system):
    from openmm import NonbondedForce

    charges = []
    for f in system.getForces():
        if isinstance(f, NonbondedForce):
            for i in range(f.getNumParticles()):
                charges.append(f.getParticleParameters(i)[0])
            return charges
    raise RuntimeError("no NonbondedForce in system")


def _positions_to_nm_vec3(pos):
    """Positions -> list of plain Vec3 in nm.

    Accepts an OpenMM Quantity (nm), a pint Quantity (OpenFF conformer,
    angstrom), or a plain array (assumed nm).
    """
    import numpy as np
    from openmm import Vec3

    if hasattr(pos, "value_in_unit"):  # OpenMM Quantity
        from openmm import unit as _unit

        arr = np.asarray(pos.value_in_unit(_unit.nanometer))
    elif hasattr(pos, "to"):  # pint Quantity (OpenFF conformer)
        arr = np.asarray(pos.to("nanometer").magnitude)
    else:
        arr = np.asarray(pos)
    return [Vec3(float(r[0]), float(r[1]), float(r[2])) for r in arr]


class Mmgbsa:
    def __init__(self, charge_method="mmff94", max_min_steps=200):
        self.charge_method = charge_method
        self.max_min_steps = max_min_steps
        self._prot_sys_cache = {}
        self._lig_sys_cache = {}

    def protein_system(self, receptor_topo):
        from openmm.app import ForceField, NoCutoff

        key = id(receptor_topo)
        if key in self._prot_sys_cache:
            return self._prot_sys_cache[key]
        ff = ForceField("amber14-all.xml")
        sys = ff.createSystem(
            receptor_topo, nonbondedMethod=NoCutoff,
            constraints=None, removeCMMotion=False,
        )
        self._prot_sys_cache[key] = sys
        return sys

    def ligand_system(self, off_mol):
        key = off_mol.to_smiles()
        if key in self._lig_sys_cache:
            return self._lig_sys_cache[key]
        from openff.toolkit import ForceField as OFFForceField

        off_ff = OFFForceField("openff-2.2.0.offxml")
        lig_topo = off_mol.to_topology()
        sys = off_ff.create_openmm_system(
            lig_topo, charge_from_molecules=[off_mol]
        )
        self._lig_sys_cache[key] = (sys, lig_topo)
        return sys, lig_topo

    @staticmethod
    def _energy(system, positions):
        from openmm import Context, VerletIntegrator, Platform, unit

        integ = VerletIntegrator(0.001)
        ctx = Context(system, integ, Platform.getPlatformByName("CPU"))
        ctx.setPositions(positions)
        e = ctx.getState(getEnergy=True).getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
        del ctx, integ
        return e

    def dG(self, receptor_topo, receptor_pos, off_mol, lig_pos):
        """Single-trajectory MM-GBSA. Returns (dG_kcal, info)."""
        from openmm import LocalEnergyMinimizer, Context, VerletIntegrator, Platform, unit
        from openmm import Vec3

        prot_sys = self.protein_system(receptor_topo)
        lig_sys, lig_topo = self.ligand_system(off_mol)
        n_rec = receptor_topo.getNumAtoms()

        # Ligand conformer is an OpenFF pint Quantity (angstrom); convert.
        lig_pos_nm = _positions_to_nm_vec3(lig_pos)

        # complex = merged systems; positions = receptor + ligand
        c_sys = merge_systems(prot_sys, lig_sys)
        charges = _nb_charges(prot_sys) + _nb_charges(lig_sys)
        elements = _element_symbols(receptor_topo) + _element_symbols(lig_topo)
        add_gbsa(c_sys, _ElementTopology(elements), charges)

        c_pos = _positions_to_nm_vec3(receptor_pos) + lig_pos_nm
        integ = VerletIntegrator(0.001)
        ctx = Context(c_sys, integ, Platform.getPlatformByName("CPU"))
        ctx.setPositions(c_pos)
        t0 = time.time()
        if self.max_min_steps > 0:
            # Note: maxIterations=0 in OpenMM means "until convergence"
            # (unlimited), NOT "skip". So only call minimise when > 0.
            LocalEnergyMinimizer.minimize(ctx, maxIterations=self.max_min_steps)
        min_time = time.time() - t0
        state = ctx.getState(getPositions=True, getEnergy=True)
        min_pos = _positions_to_nm_vec3(state.getPositions())
        e_c = state.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
        del ctx, integ

        rec_pos = min_pos[:n_rec]
        lig_pos_min = min_pos[n_rec:]
        # receptor-only
        r_sys = self.protein_system(receptor_topo)
        r_sys2 = _clone_system(r_sys)
        add_gbsa(r_sys2, _ElementTopology(_element_symbols(receptor_topo)),
                 _nb_charges(r_sys))
        e_r = self._energy(r_sys2, rec_pos)
        # ligand-only
        l_sys, _ = self.ligand_system(off_mol)
        l_sys2 = _clone_system(l_sys)
        add_gbsa(l_sys2, _ElementTopology(_element_symbols(lig_topo)),
                 _nb_charges(l_sys))
        e_l = self._energy(l_sys2, lig_pos_min)

        dg_kcal = (e_c - e_r - e_l) * KJ_TO_KCAL
        info = {
            "min_time_s": round(min_time, 1),
            "E_complex_kcal": round(e_c * KJ_TO_KCAL, 2),
            "E_receptor_kcal": round(e_r * KJ_TO_KCAL, 2),
            "E_ligand_kcal": round(e_l * KJ_TO_KCAL, 2),
        }
        return dg_kcal, info


_Z2SYM = {1: "H", 6: "C", 7: "N", 8: "O", 9: "F", 15: "P", 16: "S", 17: "Cl", 35: "Br", 53: "I"}


def _element_symbols(topo):
    """Element symbols for a topology.

    OpenMM Topology.atoms is a method; OpenFF Topology.atoms is a property
    returning a generator. OpenMM atoms expose .element.symbol; OpenFF atoms
    expose .atomic_number (no .element in this toolkit version).
    """
    a = topo.atoms
    atoms = a() if callable(a) else a
    syms = []
    for at in atoms:
        el = getattr(at, "element", None)
        if el is not None and hasattr(el, "symbol"):
            syms.append(el.symbol)
        elif hasattr(at, "atomic_number"):
            syms.append(_Z2SYM.get(at.atomic_number, "?"))
        else:
            syms.append(str(el))
    return syms


class _ElementTopology:
    """Minimal topology-like object exposing .atoms() with .element."""

    def __init__(self, elements):
        self._elements = elements

    def atoms(self):
        for el in self._elements:
            yield _ElementAtom(el)


class _ElementAtom:
    def __init__(self, element):
        self.element = element


def _clone_system(system):
    """Deep-copy an OpenMM System (forces only; particles kept in order)."""
    from openmm import System

    out = System()
    for i in range(system.getNumParticles()):
        out.addParticle(system.getParticleMass(i))
    for f in system.getForces():
        _copy_force(f, 0, out)
    return out


def off_molecule(rdkit_mol, charge_method):
    """RDKit mol -> OpenFF Molecule with partial charges assigned."""
    from openff.toolkit import Molecule

    off = Molecule.from_rdkit(rdkit_mol, allow_undefined_stereo=True)
    try:
        off.assign_partial_charges(partial_charge_method=charge_method)
        used = charge_method
    except Exception as e:
        if charge_method != "mmff94":
            off.assign_partial_charges(partial_charge_method="mmff94")
            used = "mmff94 (fallback; am1bcc failed: %s)" % str(e)[:120]
        else:
            raise
    return off, used


# ----------------------------------------------------------------- drivers
def ligand_positions_from_pose(pdbqt_path, pose_idx=1):
    smiles, models = parse_pdbqt_models(pdbqt_path)
    if pose_idx > len(models):
        raise ValueError(f"pose {pose_idx} not in {pdbqt_path} ({len(models)} models)")
    mol = mol_from_pose(smiles, models[pose_idx - 1])
    return mol, smiles


def run_target(target, extra_poses=0, max_min_steps=200, charge_method="mmff94"):
    cfg = TARGETS[target]
    outdir = os.path.join(ROOT, "results", "mm_gbsa")
    os.makedirs(outdir, exist_ok=True)
    out_path = os.path.join(outdir, f"{target}.json")
    done = {}
    if os.path.exists(out_path):
        done = {d["slug"]: d for d in json.load(open(out_path))}

    summary = json.load(open(os.path.join(ROOT, cfg["summary"])))
    items = summary if isinstance(summary, list) else summary.get("results") or []
    ok = [i for i in items if i.get("status") == "ok"]
    ok.sort(key=lambda x: x.get("top_affinity", 0))
    slugs = [i["slug"] for i in ok[: cfg["top_n"]]]
    for ref in cfg["extra_refs"]:
        if ref not in slugs:
            slugs.append(ref)
    name_by_slug = {i["slug"]: i.get("name", i["slug"]) for i in ok}
    role_by_slug = {i["slug"]: i.get("role") for i in ok}
    vina_by_slug = {i["slug"]: i.get("top_affinity") for i in ok}

    receptor_cache = {}
    mm = Mmgbsa(charge_method=charge_method, max_min_steps=max_min_steps)
    rec_topo, rec_pos, removed = prep_receptor(
        os.path.join(ROOT, cfg["receptor_pdb"]), cfg["box_center"], receptor_cache
    )
    print(f"[{target}] receptor ready, removed residues: {removed or 'none'}", flush=True)
    results = [done[s] for s in slugs if s in done]
    for slug in slugs:
        if slug in done:
            print(f"[{target}] {slug}: cached, skip", flush=True)
            continue
        pose_path = os.path.join(ROOT, cfg["poses_root"], slug, "poses.pdbqt")
        try:
            mol, smiles = ligand_positions_from_pose(pose_path, 1)
            off, used = off_molecule(mol, charge_method)
            lig_pos = off.conformers[0]
            dg, info = mm.dG(rec_topo, rec_pos, off, lig_pos)
            rec = {
                "slug": slug,
                "name": name_by_slug.get(slug, slug),
                "role": role_by_slug.get(slug),
                "vina_top": vina_by_slug.get(slug),
                "dG_kcal": round(dg, 2),
                "charge_method": used,
                "min_steps": max_min_steps,
                "poses": {1: round(dg, 2)},
                **info,
            }
            if extra_poses > 1 and slug in [i["slug"] for i in ok[:3]]:
                for p in range(2, extra_poses + 1):
                    try:
                        mol_p, _ = ligand_positions_from_pose(pose_path, p)
                        off_p, _ = off_molecule(mol_p, charge_method)
                        dg_p, _ = mm.dG(rec_topo, rec_pos, off_p, off_p.conformers[0])
                        rec["poses"][p] = round(dg_p, 2)
                    except Exception as e:
                        rec.setdefault("pose_errors", {})[p] = str(e)[:200]
            results.append(rec)
            print(f"[{target}] {slug}: dG={dg:.2f} kcal/mol (vina {vina_by_slug.get(slug)})", flush=True)
        except Exception as e:
            print(f"[{target}] {slug}: FAILED: {e}", flush=True)
            results.append({"slug": slug, "name": name_by_slug.get(slug, slug),
                            "vina_top": vina_by_slug.get(slug), "error": str(e)[:300]})
        with open(out_path, "w") as fh:
            json.dump(results, fh, indent=1, ensure_ascii=False)
    return results


def run_validate(max_min_steps=200, charge_method="mmff94"):
    outdir = os.path.join(ROOT, "results", "mm_gbsa")
    os.makedirs(outdir, exist_ok=True)
    out_path = os.path.join(outdir, "validate.json")
    done = {}
    if os.path.exists(out_path):
        done = {d["name"]: d for d in json.load(open(out_path)) if "dG_kcal" in d}
    results = [done[name] for name, *_ in VALIDATE if name in done]
    receptor_cache = {}
    mm = Mmgbsa(charge_method=charge_method, max_min_steps=max_min_steps)
    for name, rec_pdb, lig_pdb, box_center, smiles_pose in VALIDATE:
        if name in done:
            print(f"[validate] {name}: cached, skip", flush=True)
            continue
        try:
            rec_topo, rec_pos, removed = prep_receptor(
                os.path.join(ROOT, rec_pdb), box_center, receptor_cache
            )
            if smiles_pose:
                mol = mol_from_pdb_with_smiles(
                    os.path.join(ROOT, lig_pdb), os.path.join(ROOT, smiles_pose)
                )
                ligand_prep = "smiles_template_crystal_coords"
            else:
                mol = mol_from_pdb_file(os.path.join(ROOT, lig_pdb))
                ligand_prep = "legacy_pdb_perception"
            off, used = off_molecule(mol, charge_method)
            dg, info = mm.dG(rec_topo, rec_pos, off, off.conformers[0])
            print(f"[validate] {name}: dG={dg:.2f} kcal/mol (removed: {removed or 'none'})", flush=True)
            results.append({"name": name, "dG_kcal": round(dg, 2),
                            "charge_method": used, "min_steps": max_min_steps,
                            "ligand_prep": ligand_prep,
                            "removed_residues": removed, **info})
        except Exception as e:
            print(f"[validate] {name}: FAILED: {e}", flush=True)
            results.append({"name": name, "error": str(e)[:300]})
        with open(out_path, "w") as fh:
            json.dump(results, fh, indent=1, ensure_ascii=False)
    return results


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("mode", choices=["validate", "nampt", "mtor", "bclxl", "sirt1", "ampk"])
    ap.add_argument("--extra-poses", type=int, default=0)
    ap.add_argument("--min-steps", type=int, default=200)
    ap.add_argument("--charge", default="mmff94")
    args = ap.parse_args()
    t0 = time.time()
    if args.mode == "validate":
        run_validate(args.min_steps, args.charge)
    else:
        run_target(args.mode, args.extra_poses, args.min_steps, args.charge)
    print(f"done in {time.time() - t0:.0f}s")


if __name__ == "__main__":
    main()
