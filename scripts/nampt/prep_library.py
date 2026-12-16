#!/usr/bin/env python3
"""Prepare the 12-compound pilot library for docking.

For each compound in data/library.json (PubChem isomeric SMILES):
  1. Build mol from SMILES, add Hs, embed one 3D conformer (ETKDGv3, fixed
     seed, retries with other seeds), MMFF-minimize (UFF fallback).
  2. Write lib/<name>.sdf (3D, with Hs).
  3. Run Meeko mk_prepare_ligand.py -> lib/<name>.pdbqt.
Also writes lib/prep_report.json with heavy-atom counts, rotatable bonds,
and any failures.
"""
import json
import os
import subprocess
import sys

from rdkit import Chem
from rdkit.Chem import AllChem, Descriptors, rdMolDescriptors

VENV_BIN = os.path.expanduser("~/workspace/longevity-screening/venv/bin")
LIBDIR = "lib"
os.makedirs(LIBDIR, exist_ok=True)

with open("data/library.json") as fh:
    library = json.load(fh)

report = []
for entry in library:
    name = entry["name"]
    smi = entry["isomeric_smiles"]
    mol = Chem.MolFromSmiles(smi)
    assert mol is not None, f"{name}: bad SMILES"
    mol = Chem.AddHs(mol)
    ok = False
    for seed in (42, 1, 7, 123):
        params = AllChem.ETKDGv3()
        params.randomSeed = seed
        params.numThreads = 1
        params.useRandomCoords = True
        if AllChem.EmbedMolecule(mol, params) == 0:
            ok = True
            break
    if not ok:
        print(f"{name}: EMBEDDING FAILED after 4 seeds")
        report.append({"name": name, "status": "embed_failed"})
        continue
    # minimize: MMFF if parameters exist, else UFF
    try:
        props = AllChem.MMFFGetMoleculeProperties(mol)
        if props is not None:
            AllChem.MMFFOptimizeMolecule(mol, maxIters=500)
            ff = "MMFF"
        else:
            raise ValueError("no MMFF params")
    except Exception:
        AllChem.UFFOptimizeMolecule(mol, maxIters=500)
        ff = "UFF"
    sdf_path = os.path.join(LIBDIR, f"{name}.sdf")
    writer = Chem.SDWriter(sdf_path)
    writer.write(mol)
    writer.close()
    n_rot = rdMolDescriptors.CalcNumRotatableBonds(Chem.RemoveHs(mol))
    n_heavy = mol.GetNumHeavyAtoms()
    print(f"{name}: {entry['formula']} heavy={n_heavy} rotbonds={n_rot} ff={ff}")
    # Meeko prepare
    pdbqt_path = os.path.join(LIBDIR, f"{name}.pdbqt")
    proc = subprocess.run(
        [os.path.join(VENV_BIN, "mk_prepare_ligand.py"), "-i", sdf_path,
         "-o", pdbqt_path],
        capture_output=True, text=True)
    if proc.returncode != 0 or not os.path.exists(pdbqt_path):
        print(f"{name}: MEEKO FAILED\n{proc.stdout}\n{proc.stderr}")
        report.append({"name": name, "status": "meeko_failed"})
        continue
    report.append({
        "name": name, "cid": entry["cid"], "role": entry["role"],
        "formula": entry["formula"], "heavy_atoms": n_heavy,
        "rotatable_bonds": n_rot, "forcefield": ff, "status": "ok",
    })

with open(os.path.join(LIBDIR, "prep_report.json"), "w") as fh:
    json.dump(report, fh, indent=2)
n_ok = sum(1 for r in report if r["status"] == "ok")
print(f"prepared {n_ok}/{len(library)} ligands")
