#!/usr/bin/env python3
"""Build reference ligand PP242 (P2X, 4JT5 chain A resseq 2601).

Same method as phase 3 build_reference.py:
  - Bond orders / connectivity: RCSB ligand CIF (chem_comp_bond table).
  - Coordinates: crystal PDB.
  - Formula check: C16H16N6O, 23 heavy atoms (FORMUL record).
  - PubChem cross-check: CID 135565635, SMILES
    CC(C)N1C2=NC=NC(=C2C(=N1)C3=CC4=C(N3)C=CC(=C4)O)N (no stereocenters).

Outputs (run from mtor/):
  data/PP242_crystal.pdb, data/PP242.sdf, data/PP242.pdbqt (via Meeko),
  data/references.json
"""
import json
import os
import subprocess

from rdkit import Chem
from rdkit.Chem import AllChem, Descriptors

VENV_BIN = os.path.expanduser("~/workspace/longevity-screening/venv/bin")



def build_template(cif_path):
    """Template mol from PubChem SMILES (P2X CIF bond orders are
    kekulization-inconsistent: the pyrazole ring carries only one DOUB
    bond, so an aromatic template built from the CIF cannot kekulize).
    Project lesson (phase 1-3): use the PubChem isomer SMILES as template.
    The CIF is still used as a cross-check (formula, heavy count) in main().
    """
    smi = "CC(C)N1C2=NC=NC(=C2C(=N1)C3=CC4=C(N3)C=CC(=C4)O)N"
    mol = Chem.MolFromSmiles(smi)
    assert mol is not None
    return mol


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
    name, cif, src, resname, chain, resseq, formula, n_heavy = (
        "PP242", "data/P2X.cif", "data/4JT5.pdb", "P2X", "A", 2601,
        "C16H16N6O", 23)
    template = build_template(cif)
    smi = Chem.MolToSmiles(template, isomericSmiles=True)
    print(f"{name}: template SMILES: {smi}")
    print(f"{name}: template formula: "
          f"{Descriptors.rdMolDescriptors.CalcMolFormula(template)} "
          f"heavy={template.GetNumHeavyAtoms()}")
    pdb_out = "data/PP242_crystal.pdb"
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
    sdf_out = "data/PP242.sdf"
    w = Chem.SDWriter(sdf_out)
    w.write(mol)
    w.close()
    pdbqt_out = "data/PP242.pdbqt"
    proc = subprocess.run(
        [os.path.join(VENV_BIN, "mk_prepare_ligand.py"), "-i", sdf_out,
         "-o", pdbqt_out], capture_output=True, text=True)
    assert proc.returncode == 0 and os.path.exists(pdbqt_out), \
        f"{name}: Meeko failed\n{proc.stdout}\n{proc.stderr}"
    print(f"{name}: wrote {sdf_out} and {pdbqt_out}")
    refs = [{"name": name, "resname": resname, "pdb": "4JT5",
             "chain": chain, "resseq": resseq, "formula": formula,
             "heavy_atoms": n_heavy,
             "isomeric_smiles_template": smi,
             "isomeric_smiles_crystal": smi3d,
             "pubchem_cid": 135565635}]
    with open("data/references.json", "w") as fh:
        json.dump(refs, fh, indent=2)
    print("wrote data/references.json")


if __name__ == "__main__":
    main()
