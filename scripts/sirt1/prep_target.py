#!/usr/bin/env python3
"""Prepare SIRT1 4ZZJ gate inputs.

Structure choice: 4ZZJ (2.74 A, SIRT1 + STAC activator 4TQ + carba-NAD+
+ Ac-p53 peptide) over 4ZZH (3.10 A, activator 4TO only). Both ligands
sit in the N-terminal allosteric activator site (contacts only residues
206-230 in both structures; in 4ZZJ the ligand is >20 A from carba-NAD+,
the Ac-p53 peptide and the catalytic Zn), so the receptor is chain A
ATOM records only and the peptide/cofactor/waters/Zn are excluded.
Reference ligand: 4TQ chain A resseq 703, bond orders from PubChem
template (CID 137348285, C26H22F3N5O2), crystal coordinates kept.
Box center: 4TQ heavy-atom centroid.

Outputs (run from sirt1/): data/4ZZJ/receptor.pdb(.pdbqt/.json),
data/4ZZJ/box_center.txt, data/4TQ_crystal.pdb, data/4TQ.sdf/.pdbqt,
data/references.json
"""
import json
import os
import subprocess

from rdkit import Chem
from rdkit.Chem import AllChem, Descriptors

VENV_BIN = os.path.expanduser("~/workspace/longevity-screening/venv/bin")
SRC = "data/4ZZJ.pdb"
CHAIN, RESNAME, RESSEQ = "A", "4TQ", 703
FORMULA, N_HEAVY, CID = "C26H22F3N5O2", 36, 137348285
SMILES = ("C[C@H]1CN(C2=C(N1C(=O)NC3=CC=CC(=C3)C4=CN=CO4)"
          "N=C(C=C2)C5=CC(=CC=C5)C(F)(F)F)C")


def main():
    os.makedirs("data/4ZZJ", exist_ok=True)
    rec, lig = [], []
    with open(SRC) as fh:
        for line in fh:
            if line.startswith("ATOM") and line[21] == CHAIN:
                rec.append(line)
            if (line.startswith("HETATM") and line[17:20].strip() == RESNAME
                    and line[21] == CHAIN
                    and int(line[22:26]) == RESSEQ):
                lig.append(line)
    assert len(lig) == N_HEAVY, f"ligand atoms {len(lig)} != {N_HEAVY}"
    with open("data/4ZZJ/receptor.pdb", "w") as fh:
        fh.writelines(rec)
    with open("data/4TQ_crystal.pdb", "w") as fh:
        fh.writelines(lig)
    coords = [(float(l[30:38]), float(l[38:46]), float(l[46:54]))
              for l in lig]
    center = [sum(c[i] for c in coords) / len(coords) for i in range(3)]
    span = [max(c[i] for c in coords) - min(c[i] for c in coords)
            for i in range(3)]
    with open("data/4ZZJ/box_center.txt", "w") as fh:
        fh.write(f"{center[0]:.3f} {center[1]:.3f} {center[2]:.3f}\n")
    print(f"receptor atoms: {len(rec)}")
    print(f"box center: {center[0]:.3f} {center[1]:.3f} {center[2]:.3f}")
    print(f"ligand span (A): {span[0]:.2f} x {span[1]:.2f} x {span[2]:.2f}")

    # Build ligand from CCD bond orders (data/4TQ.cif) in crystal atom
    # order. AssignBondOrdersFromTemplate picks a wrong match here
    # ("more than one matching pattern", formula C26H20...), so it is
    # not used; PubChem SMILES/formula serve as cross-check instead.
    names = [l[12:16].strip() for l in lig]
    idx = {n: i for i, n in enumerate(names)}
    em = Chem.RWMol()
    for l in lig:
        em.AddAtom(Chem.Atom(l[76:78].strip()))
    order = {"SING": Chem.BondType.SINGLE, "DOUB": Chem.BondType.DOUBLE,
             "TRIP": Chem.BondType.TRIPLE}
    in_bonds = False
    with open("data/4TQ.cif") as fh:
        for line in fh:
            if line.startswith("_chem_comp_bond."):
                in_bonds = True
                continue
            if in_bonds:
                parts = line.split()
                if len(parts) < 4 or parts[0] != RESNAME:
                    if parts and not line.startswith("_"):
                        break
                    continue
                a1, a2, bo = parts[1], parts[2], parts[3]
                if a1 in idx and a2 in idx:
                    em.AddBond(idx[a1], idx[a2], order[bo])
    mol = em.GetMol()
    Chem.SanitizeMol(mol)
    conf = Chem.Conformer(N_HEAVY)
    for i, (x, y, z) in enumerate(coords):
        conf.SetAtomPosition(i, Chem.rdGeometry.Point3D(x, y, z))
    mol.AddConformer(conf, assignId=True)
    assert Descriptors.rdMolDescriptors.CalcMolFormula(mol) == FORMULA
    template = Chem.MolFromSmiles(SMILES)
    assert Chem.MolToSmiles(mol, isomericSmiles=False) == \
        Chem.MolToSmiles(template, isomericSmiles=False), \
        (Chem.MolToSmiles(mol), Chem.MolToSmiles(template))
    mol = Chem.AddHs(mol, addCoords=True)
    assert Descriptors.rdMolDescriptors.CalcMolFormula(mol) == FORMULA
    assert mol.GetNumHeavyAtoms() == N_HEAVY
    w = Chem.SDWriter("data/4TQ.sdf")
    w.write(mol)
    w.close()
    for cmd in (
        [os.path.join(VENV_BIN, "mk_prepare_ligand.py"),
         "-i", "data/4TQ.sdf", "-o", "data/4TQ.pdbqt"],
        [os.path.join(VENV_BIN, "mk_prepare_receptor.py"),
         "-i", "data/4ZZJ/receptor.pdb", "-o", "data/4ZZJ/receptor",
         "-p", "data/4ZZJ/receptor.pdbqt", "-j", "data/4ZZJ/receptor.json",
         "--allow_bad_res", "--default_altloc", "A"],
    ):
        proc = subprocess.run(cmd, capture_output=True, text=True)
        print(cmd[0].split("/")[-1], "rc=", proc.returncode)
        print(proc.stdout[-3000:])
        if proc.returncode != 0:
            print(proc.stderr[-3000:])
            raise SystemExit(1)
    refs = [{"name": "4TQ (STAC activator)", "resname": RESNAME,
             "pdb": "4ZZJ", "chain": CHAIN, "resseq": RESSEQ,
             "formula": FORMULA, "heavy_atoms": N_HEAVY,
             "pubchem_cid": CID, "smiles_template": SMILES,
             "box_center": [round(c, 3) for c in center],
             "ligand_span_A": [round(s, 2) for s in span],
             "note": "allosteric activator site (NTD residues 206-230); "
                     "receptor chain A ATOM only, Ac-p53 peptide / "
                     "carba-NAD+ / Zn / waters excluded (>20 A away)"}]
    with open("data/references.json", "w") as fh:
        json.dump(refs, fh, indent=2)
    print("done: gate inputs ready")


if __name__ == "__main__":
    main()
