#!/usr/bin/env python3
"""Convert crystal ligand PDB (DGB = FK866, chain A 502) -> SDF with correct
bond orders.

PDB files carry no bond orders; RDKit's coordinate-based perception can
misassign them. Fix: take connectivity + bond orders from the PubChem
isomeric SMILES (CID 6914657, verified 2026-12-11) and assign them onto the
crystal-coordinate mol via AssignBondOrdersFromTemplate. Then add hydrogens
and write SDF for Meeko.
"""
from rdkit import Chem
from rdkit.Chem import AllChem, Descriptors

# PubChem CID 6914657, isomeric SMILES (E-alkene specified)
SMILES = "C1CN(CCC1CCCCNC(=O)/C=C/C2=CN=CC=C2)C(=O)C3=CC=CC=C3"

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
assert mol.GetNumHeavyAtoms() == 29, "unexpected heavy atom count"
assert formula == "C24H29N3O2", f"formula mismatch: {formula}"

writer = Chem.SDWriter("data/ligand.sdf")
writer.write(mol)
writer.close()
print("wrote data/ligand.sdf")
