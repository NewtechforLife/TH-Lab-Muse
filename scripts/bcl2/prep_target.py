#!/usr/bin/env python3
"""Prepare BCL-xL 4QVX gate inputs (structure prep only, NO docking).

Prepared 2026-12-12 in parallel while SRT1720 conformer docking runs,
so the BCL-2/BCL-xL gate can start immediately once the user picks it.
Target choice follows results/target_survey_20261211.md: 4QVX
(BCL-xL + A-1155463, resname 3CQ, 2.1 A) is the recommended gate
structure; A-1155463 (47 heavy atoms) is smaller than venetoclax
(6O0K) / navitoclax (4LVT).

- Receptor: chain A ATOM records only (chain B is a second copy).
- Reference ligand: 3CQ chain A resseq 301, bond orders from PubChem
  template (CID 59447577, C35H32FN5O4S2), crystal coordinates kept.
- Box center: 3CQ heavy-atom centroid.

Caveats for whoever runs the gate:
- Ligand protonation is the neutral PubChem form (carboxylic acid +
  tertiary amine); the bound form may be zwitterionic. Decide before
  interpreting a gate failure.
- BCL-xL inhibition has known platelet toxicity; keep "inhibitor
  candidate" wording, never "therapeutic candidate" (survey note).
- Gate rule (same as other targets): top-pose symmetry-corrected
  RMSD <= 2.0 A; on failure, do not start screening, report instead.

Outputs (run from bcl2/): data/4QVX/receptor.pdb(.pdbqt/.json),
data/4QVX/box_center.txt, data/A1155463_crystal.pdb/.sdf/.pdbqt,
data/references.json
"""
import json
import os
import subprocess

from rdkit import Chem
from rdkit.Chem import AllChem, Descriptors

VENV_BIN = os.path.expanduser("~/workspace/longevity-screening/venv/bin")
SRC = "data/4QVX.pdb"
CHAIN, RESNAME, RESSEQ = "A", "3CQ", 301
FORMULA, N_HEAVY, CID = "C35H32FN5O4S2", 47, 59447577
SMILES = ("CN(C)CC#CC1=CC(=C(C=C1)OCCCC2=C(N=C(S2)N3CCC4=C(C3)"
          "C(=CC=C4)C(=O)NC5=NC6=CC=CC=C6S5)C(=O)O)F")


def main():
    os.makedirs("data/4QVX", exist_ok=True)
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
    with open("data/4QVX/receptor.pdb", "w") as fh:
        fh.writelines(rec)
    with open("data/A1155463_crystal.pdb", "w") as fh:
        fh.writelines(lig)
    coords = [(float(l[30:38]), float(l[38:46]), float(l[46:54]))
              for l in lig]
    center = [sum(c[i] for c in coords) / len(coords) for i in range(3)]
    span = [max(c[i] for c in coords) - min(c[i] for c in coords)
            for i in range(3)]
    with open("data/4QVX/box_center.txt", "w") as fh:
        fh.write(f"{center[0]:.3f} {center[1]:.3f} {center[2]:.3f}\n")
    print(f"receptor atoms: {len(rec)}")
    print(f"box center: {center[0]:.3f} {center[1]:.3f} {center[2]:.3f}")
    print(f"ligand span (A): {span[0]:.1f} x {span[1]:.1f} x {span[2]:.1f}")

    template = Chem.MolFromSmiles(SMILES)
    assert Descriptors.rdMolDescriptors.CalcMolFormula(template) == FORMULA
    pdb_mol = Chem.MolFromPDBFile("data/A1155463_crystal.pdb",
                                  removeHs=False, sanitize=False)
    mol = AllChem.AssignBondOrdersFromTemplate(template, pdb_mol)
    Chem.SanitizeMol(mol)
    mol = Chem.AddHs(mol)
    assert Descriptors.rdMolDescriptors.CalcMolFormula(mol) == FORMULA
    assert mol.GetNumHeavyAtoms() == N_HEAVY
    w = Chem.SDWriter("data/A1155463.sdf")
    w.write(mol)
    w.close()
    for cmd in (
        [os.path.join(VENV_BIN, "mk_prepare_ligand.py"),
         "-i", "data/A1155463.sdf", "-o", "data/A1155463.pdbqt"],
        [os.path.join(VENV_BIN, "mk_prepare_receptor.py"),
         "-i", "data/4QVX/receptor.pdb", "-o", "data/4QVX/receptor",
         "-p", "data/4QVX/receptor.pdbqt", "-j", "data/4QVX/receptor.json",
         "--allow_bad_res"],
    ):
        proc = subprocess.run(cmd, capture_output=True, text=True)
        print(cmd[0].split("/")[-1], "rc=", proc.returncode)
        if proc.returncode != 0:
            print(proc.stdout[-2000:], proc.stderr[-2000:])
            raise SystemExit(1)
    refs = [{"name": "A-1155463", "resname": RESNAME, "pdb": "4QVX",
             "chain": CHAIN, "resseq": RESSEQ, "formula": FORMULA,
             "heavy_atoms": N_HEAVY, "pubchem_cid": CID,
             "smiles_template": SMILES,
             "box_center": [round(c, 3) for c in center],
             "ligand_span_A": [round(s, 1) for s in span],
             "note": "structure prep only; gate docking NOT run; "
                     "neutral protonation form"}]
    with open("data/references.json", "w") as fh:
        json.dump(refs, fh, indent=2)
    print("done: gate inputs ready, no docking run")


if __name__ == "__main__":
    main()
