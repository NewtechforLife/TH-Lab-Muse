#!/usr/bin/env python3
"""Build reference ligand compound 991 (resname 992, 4CFE chain A 1553).

Same method as mtor build_reference.py:
  - Template: PubChem isomeric SMILES (CID 45256693; the 992 CIF bond
    table was not used after the P2X kekulization lesson).
  - Coordinates: crystal PDB. Formula check: C24H18ClN3O3, 31 heavy atoms.

Outputs (run from ampk/):
  data/C991_crystal.pdb, data/C991.sdf, data/C991.pdbqt (via Meeko),
  data/references.json
  (Gate redock NOT run — 2nd target: structure prep only.)
"""
import json
import os
import subprocess

from rdkit import Chem
from rdkit.Chem import AllChem, Descriptors

VENV_BIN = os.path.expanduser("~/workspace/longevity-screening/venv/bin")


def extract_crystal_pdb(src_pdb, resname, chain, resseq, out_pdb):
    lines = []
    with open(src_pdb) as fh:
        for line in fh:
            if not line.startswith("HETATM"):
                continue
            if line[17:20].strip() != resname:
                continue
            if line[21] != chain:
                continue
            if int(line[22:26]) != resseq:
                continue
            line = line[:16] + " " + line[17:]
            lines.append(line)
    with open(out_pdb, "w") as fh:
        fh.writelines(lines)
    return len(lines)


def main():
    name, src, resname, chain, resseq, formula, n_heavy = (
        "C991", "data/4CFE.pdb", "992", "A", 1553, "C24H18ClN3O3", 31)
    smi = ("CC1=C(C=C(C=C1)OC2=NC3=C(N2)C=C(C(=C3)"
           "C4=CC5=C(C=C4)N(C=C5)C)Cl)C(=O)O")
    template = Chem.MolFromSmiles(smi)
    assert template is not None
    smi_t = Chem.MolToSmiles(template, isomericSmiles=True)
    print(f"{name}: template SMILES: {smi_t}")
    print(f"{name}: template formula: "
          f"{Descriptors.rdMolDescriptors.CalcMolFormula(template)} "
          f"heavy={template.GetNumHeavyAtoms()}")
    pdb_out = "data/C991_crystal.pdb"
    n = extract_crystal_pdb(src, resname, chain, resseq, pdb_out)
    print(f"{name}: extracted {n} crystal atoms -> {pdb_out}")
    assert n == n_heavy, f"{name}: expected {n_heavy} atoms, got {n}"
    pdb_mol = Chem.MolFromPDBFile(pdb_out, removeHs=False, sanitize=False)
    assert pdb_mol is not None
    mol = AllChem.AssignBondOrdersFromTemplate(template, pdb_mol)
    Chem.SanitizeMol(mol)
    mol = Chem.AddHs(mol)
    f2 = Descriptors.rdMolDescriptors.CalcMolFormula(mol)
    print(f"{name}: SDF formula: {f2} heavy={mol.GetNumHeavyAtoms()}")
    assert f2 == formula, f"{name}: formula mismatch {f2} != {formula}"
    assert mol.GetNumHeavyAtoms() == n_heavy
    Chem.AssignStereochemistry(mol, force=True, cleanIt=True)
    smi3d = Chem.MolToSmiles(Chem.RemoveHs(mol), isomericSmiles=True)
    print(f"{name}: crystal-coord isomeric SMILES: {smi3d}")
    sdf_out = "data/C991.sdf"
    w = Chem.SDWriter(sdf_out)
    w.write(mol)
    w.close()
    pdbqt_out = "data/C991.pdbqt"
    proc = subprocess.run(
        [os.path.join(VENV_BIN, "mk_prepare_ligand.py"), "-i", sdf_out,
         "-o", pdbqt_out], capture_output=True, text=True)
    assert proc.returncode == 0 and os.path.exists(pdbqt_out), \
        f"{name}: Meeko failed\n{proc.stdout}\n{proc.stderr}"
    print(f"{name}: wrote {sdf_out} and {pdbqt_out}")
    refs = [{"name": "compound 991", "resname": resname, "pdb": "4CFE",
             "chain": chain, "resseq": resseq, "formula": formula,
             "heavy_atoms": n_heavy,
             "isomeric_smiles_template": smi_t,
             "isomeric_smiles_crystal": smi3d,
             "pubchem_cid": 45256693}]
    with open("data/references.json", "w") as fh:
        json.dump(refs, fh, indent=2)
    print("wrote data/references.json")


if __name__ == "__main__":
    main()
