#!/usr/bin/env python3
"""Prepare the Phase 3 library for docking into the NAMPT rear channel.

Inputs:
  - ../data/phase3_library.csv (50 compounds: name, smiles, pubchem_cid,
    source, reason)
  - ../phase3/data/references.json (NP-A1-R, NAT as reference activators)
For each compound:
  1. Build mol from isomeric SMILES, add Hs, embed one 3D conformer
     (ETKDGv3, seeds 42/1/7/123), MMFF-minimize (UFF fallback).
     (Same protocol as phase 2.)
  2. Write lib/<slug>.sdf (3D, with Hs).
  3. Run Meeko mk_prepare_ligand.py -> lib/<slug>.pdbqt.
Also writes lib/prep_report.json and lib/library.json (name, slug, cid,
role, source, formula, isomeric_smiles).

Roles:
  - reference_activator: NP-A1-R, NAT (gate references; also screened)
  - test: P7C3 (activation claim contested; NOT a reference)
  - nampt_modulator / nad_pathway / drugage: as in the CSV
Run from phase3/.
"""
import csv
import json
import os
import re
import subprocess

from rdkit import Chem
from rdkit.Chem import AllChem, Descriptors, rdMolDescriptors

VENV_BIN = os.path.expanduser("~/workspace/longevity-screening/venv/bin")
os.makedirs("lib", exist_ok=True)


def slug(name):
    s = name.strip().lower().replace(" ", "_")
    s = re.sub(r"[^a-z0-9_\-\.]", "", s)
    return s


def prep_one(name, smi, out_sdf):
    mol = Chem.MolFromSmiles(smi)
    if mol is None:
        return None, "bad SMILES"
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
        return None, "embed_failed"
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
    w = Chem.SDWriter(out_sdf)
    w.write(mol)
    w.close()
    return (mol, ff), ""


def main():
    entries = []
    with open("../data/phase3_library.csv", newline="") as fh:
        for r in csv.DictReader(fh):
            role = "nampt_modulator" if r["source"].startswith("ChEMBL") else (
                "nad_pathway" if "NAD+" in r["source"] else "drugage")
            if r["name"] == "P7C3":
                role = "test_contested"
            entries.append({"name": r["name"], "cid": int(r["pubchem_cid"]),
                            "role": role, "source": r["source"],
                            "reason": r["reason"],
                            "isomeric_smiles": r["smiles"]})
    with open("data/references.json") as fh:
        refs = json.load(fh)
    for ref in refs:
        entries.append({"name": ref["name"], "cid": None, "role": "reference_activator",
                        "source": f"PubChem; PDB {ref['pdb']} ligand {ref['resname']}",
                        "reason": "N-PAM reference activator (gate + screen)",
                        "isomeric_smiles": ref["isomeric_smiles_crystal"]})
    # fill PubChem CIDs for references
    cid_map = {"NP-A1-R": 92895287, "NAT": 2975850}
    for e in entries:
        if e["name"] in cid_map:
            e["cid"] = cid_map[e["name"]]

    report, library = [], []
    for e in entries:
        name, smi = e["name"], e["isomeric_smiles"]
        s = slug(name)
        sdf_path = os.path.join("lib", f"{s}.sdf")
        res, err = prep_one(name, smi, sdf_path)
        if res is None:
            print(f"{name}: {err}")
            report.append({"name": name, "slug": s, "status": err})
            continue
        mol, ff = res
        pdbqt_path = os.path.join("lib", f"{s}.pdbqt")
        proc = subprocess.run(
            [os.path.join(VENV_BIN, "mk_prepare_ligand.py"), "-i", sdf_path,
             "-o", pdbqt_path], capture_output=True, text=True)
        if proc.returncode != 0 or not os.path.exists(pdbqt_path):
            print(f"{name}: MEEKO FAILED\n{proc.stdout}\n{proc.stderr}")
            report.append({"name": name, "slug": s, "status": "meeko_failed"})
            continue
        heavy = Chem.RemoveHs(mol).GetNumHeavyAtoms()
        n_rot = rdMolDescriptors.CalcNumRotatableBonds(Chem.RemoveHs(mol))
        formula = Descriptors.rdMolDescriptors.CalcMolFormula(mol)
        print(f"{name}: heavy={heavy} rotbonds={n_rot} ff={ff}")
        report.append({"name": name, "slug": s, "cid": e["cid"],
                       "role": e["role"], "formula": formula,
                       "heavy_atoms": heavy, "rotatable_bonds": n_rot,
                       "forcefield": ff, "status": "ok"})
        library.append({"name": name, "slug": s, "cid": e["cid"],
                        "role": e["role"], "source": e["source"],
                        "reason": e["reason"], "formula": formula,
                        "isomeric_smiles": smi})
    with open("lib/prep_report.json", "w") as fh:
        json.dump(report, fh, indent=2)
    with open("lib/library.json", "w") as fh:
        json.dump(library, fh, indent=2)
    n_ok = sum(1 for r in report if r["status"] == "ok")
    print(f"prepared {n_ok}/{len(entries)} ligands")


if __name__ == "__main__":
    main()
