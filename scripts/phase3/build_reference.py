#!/usr/bin/env python3
"""Build reference ligands NP-A1-R (TIE, 8DSC) and NAT (J7F, 7ENQ).

Sources of truth:
  - Bond orders / connectivity: RCSB ligand CIF (chem_comp_bond table).
  - Coordinates: crystal PDB (altLoc stripped; TIE has a single altLoc 'D').
  - Formula check: PDB FORMUL records (TIE C26H28N6OS, J7F C18H21NO3).

Steps per ligand:
  1. Parse ligand CIF with gemmi -> template mol (explicit bonds, chiral tags
     from pdbx_stereo_config).
  2. Print isomeric SMILES from the template (stereo from CIF config).
  3. Extract crystal ligand PDB -> MolFromPDBFile(sanitize=False) ->
     AssignBondOrdersFromTemplate(template) -> sanitize -> AddHs -> SDF.
  4. Verify formula + heavy-atom count vs FORMUL.
Outputs (run from phase3/):
  data/<name>_crystal.pdb, data/<name>.sdf, data/<name>.pdbqt (via Meeko),
  data/references.json (name, resname, pdb, formula, isomeric_smiles).
"""
import json
import os
import subprocess
import sys

import gemmi
from rdkit import Chem
from rdkit.Chem import AllChem, Descriptors

VENV_BIN = os.path.expanduser("~/workspace/longevity-screening/venv/bin")

ORDER = {"SING": Chem.BondType.SINGLE, "DOUB": Chem.BondType.DOUBLE,
         "TRIP": Chem.BondType.TRIPLE, "AROM": Chem.BondType.AROMATIC}
ELEMENT_Z = {"H": 1, "C": 6, "N": 7, "O": 8, "F": 9, "P": 15, "S": 16,
             "CL": 17, "BR": 35, "I": 53}


def build_template(cif_path):
    """Template mol from RCSB ligand CIF bond table."""
    doc = gemmi.cif.read_file(cif_path)
    block = doc.sole_block()
    atoms = block.find_values("_chem_comp_atom.atom_id")
    elems = block.find_values("_chem_comp_atom.type_symbol")
    stereo = block.find_values("_chem_comp_atom.pdbx_stereo_config")
    b1 = block.find_values("_chem_comp_bond.atom_id_1")
    b2 = block.find_values("_chem_comp_bond.atom_id_2")
    bord = block.find_values("_chem_comp_bond.value_order")
    barom = block.find_values("_chem_comp_bond.pdbx_aromatic_flag")
    idx = {}
    mol = Chem.RWMol()
    for a, el in zip(atoms, elems):
        if el.upper() == "H":
            continue  # heavy atoms only; PDB target has no Hs
        idx[a] = mol.AddAtom(Chem.Atom(ELEMENT_Z[el.upper()]))
    for a1, a2, order, arom in zip(b1, b2, bord, barom):
        if a1 not in idx or a2 not in idx:
            continue
        bt = ORDER[order]
        if arom == "Y":
            bt = Chem.BondType.AROMATIC
        mol.AddBond(idx[a1], idx[a2], bt)
    # chiral tags from CIF stereo config (heavy atoms only)
    for a, cfg in zip(atoms, stereo):
        if a not in idx:
            continue
        if cfg == "R":
            mol.GetAtomWithIdx(idx[a]).SetChiralTag(Chem.ChiralType.CHI_TETRAHEDRAL_CW)
        elif cfg == "S":
            mol.GetAtomWithIdx(idx[a]).SetChiralTag(Chem.ChiralType.CHI_TETRAHEDRAL_CCW)
    mol = mol.GetMol()
    Chem.SanitizeMol(mol)
    return mol


def extract_crystal_pdb(src_pdb, resname, chain, resseq, out_pdb):
    """Extract one ligand residue; blank out altLoc (col 17)."""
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
            line = line[:16] + " " + line[17:]  # blank altLoc
            lines.append(line)
    with open(out_pdb, "w") as fh:
        fh.writelines(lines)
    return len(lines)


def main():
    jobs = [
        # name, cif, src pdb, resname, chain, resseq, formula, n_heavy
        ("NP-A1-R", "data/TIE.cif", "data/8DSC.pdb", "TIE", "A", 1003,
         "C26H28N6OS", 34),
        ("NAT", "data/J7F.cif", "data/7ENQ.pdb", "J7F", "A", 501,
         "C18H21NO3", 22),
    ]
    refs = []
    for name, cif, src, resname, chain, resseq, formula, n_heavy in jobs:
        template = build_template(cif)
        smi = Chem.MolToSmiles(template, isomericSmiles=True)
        print(f"{name}: template SMILES: {smi}")
        print(f"{name}: template formula: "
              f"{Descriptors.rdMolDescriptors.CalcMolFormula(template)} "
              f"heavy={template.GetNumHeavyAtoms()}")
        pdb_out = f"data/{name.replace('-', '_')}_crystal.pdb"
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
        # isomeric SMILES from crystal coordinates (stereo from 3D)
        Chem.AssignStereochemistry(mol, force=True, cleanIt=True)
        smi3d = Chem.MolToSmiles(Chem.RemoveHs(mol), isomericSmiles=True)
        print(f"{name}: crystal-coord isomeric SMILES: {smi3d}")
        sdf_out = f"data/{name.replace('-', '_')}.sdf"
        w = Chem.SDWriter(sdf_out)
        w.write(mol)
        w.close()
        pdbqt_out = f"data/{name.replace('-', '_')}.pdbqt"
        proc = subprocess.run(
            [os.path.join(VENV_BIN, "mk_prepare_ligand.py"), "-i", sdf_out,
             "-o", pdbqt_out], capture_output=True, text=True)
        assert proc.returncode == 0 and os.path.exists(pdbqt_out), \
            f"{name}: Meeko failed\n{proc.stdout}\n{proc.stderr}"
        print(f"{name}: wrote {sdf_out} and {pdbqt_out}")
        refs.append({"name": name, "resname": resname, "pdb": "8DSC" if "8DSC" in src else "7ENQ",
                     "chain": chain, "resseq": resseq, "formula": formula,
                     "heavy_atoms": n_heavy,
                     "isomeric_smiles_template": smi,
                     "isomeric_smiles_crystal": smi3d})
    with open("data/references.json", "w") as fh:
        json.dump(refs, fh, indent=2)
    print("wrote data/references.json")


if __name__ == "__main__":
    main()
