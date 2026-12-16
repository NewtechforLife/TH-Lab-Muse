#!/usr/bin/env python3
"""Convert crystal ligand PDB -> SDF with correct bond orders.

PDB files carry no bond orders; RDKit's coordinate-based perception misassigns
aromatic bonds in XK263 (gave C41H72N2O3). Fix: take connectivity + bond orders
from the PubChem isomeric SMILES (CID 446153, verified 2026-12-11) and assign
them onto the crystal-coordinate mol via AssignBondOrdersFromTemplate.
Then add hydrogens and write SDF for Meeko.
"""
from rdkit import Chem
from rdkit.Chem import AllChem, Descriptors

SMILES = (
    "C1=CC=C(C=C1)C[C@@H]2[C@@H]([C@H]([C@H](N(C(=O)N2CC3=CC4=CC=CC=C4C=C3)"
    "CC5=CC6=CC=CC=C6C=C5)CC7=CC=CC=C7)O)O"
)

pdb_mol = Chem.MolFromPDBFile("data/ligand.pdb", removeHs=False, sanitize=False)
assert pdb_mol is not None, "RDKit failed to parse ligand PDB"
template = Chem.MolFromSmiles(SMILES)
assert template is not None, "bad SMILES"

mol = AllChem.AssignBondOrdersFromTemplate(template, pdb_mol)
Chem.SanitizeMol(mol)
mol = Chem.AddHs(mol)
formula = Descriptors.rdMolDescriptors.CalcMolFormula(mol)
print("heavy atoms:", mol.GetNumHeavyAtoms())
print("formula:", formula)
assert mol.GetNumHeavyAtoms() == 46, "unexpected heavy atom count"
assert formula == "C41H38N2O3", f"formula mismatch: {formula}"

writer = Chem.SDWriter("data/ligand.sdf")
writer.write(mol)
writer.close()
print("wrote data/ligand.sdf")
