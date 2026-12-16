#!/usr/bin/env python3
"""Prepare decoy ligands for docking (same protocol as phase 2/3 prep).

For each decoy in decoy/<target>_decoys.json:
  1. Build mol from SMILES, add Hs, embed one 3D conformer (ETKDGv3,
     seeds 42/1/7/123), MMFF-minimize (UFF fallback).
  2. Write decoy/lib_<target>/<slug>.sdf (3D, with Hs).
  3. Run Meeko mk_prepare_ligand.py -> decoy/lib_<target>/<slug>.pdbqt.
Also writes decoy/lib_<target>/library.json (name, slug, chembl_id,
parent_active, smiles) and decoy/lib_<target>/prep_report.json.

Usage (run from longevity-screening/):
  python decoy/prep_decoys_bclxl_sirt1.py [bclxl|sirt1|all]

Difference from prep_decoys.py: ETKDG timeout 60 s per seed (added
2026-12-13 after bclxl_d041, a polycyclic peroxide, hung in embedding
for >5 min; such compounds are recorded as embed_failed and excluded),
and resume: compounds whose .sdf/.pdbqt already exist are re-registered
without re-embedding.
"""
import json
import os
import re
import subprocess
import sys

from rdkit import Chem
from rdkit.Chem import AllChem, Descriptors, rdMolDescriptors

VENV_BIN = os.path.expanduser("~/workspace/longevity-screening/venv/bin")


def slug(name):
    s = name.strip().lower().replace(" ", "_")
    return re.sub(r"[^a-z0-9_\-\.]", "", s)


def prep_one(smi, out_sdf):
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
        params.timeout = 60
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


def prep_target(target):
    with open(f"decoy/{target}_decoys.json") as fh:
        decoys = json.load(fh)
    libdir = f"decoy/lib_{target}"
    os.makedirs(libdir, exist_ok=True)
    report, library = [], []
    for d in decoys:
        s = d["slug"]
        sdf_path = os.path.join(libdir, f"{s}.sdf")
        pdbqt_path = os.path.join(libdir, f"{s}.pdbqt")
        if os.path.exists(sdf_path) and os.path.exists(pdbqt_path):
            suppl = Chem.SDMolSupplier(sdf_path, removeHs=False)
            mol = suppl[0]
            heavy = Chem.RemoveHs(mol).GetNumHeavyAtoms()
            formula = Descriptors.rdMolDescriptors.CalcMolFormula(mol)
            report.append({"slug": s, "chembl_id": d["chembl_id"],
                           "parent_active": d["parent_active"],
                           "formula": formula, "heavy_atoms": heavy,
                           "forcefield": "resumed", "status": "ok"})
            library.append({"name": s, "slug": s, "chembl_id": d["chembl_id"],
                            "role": "decoy", "parent_active": d["parent_active"],
                            "smiles": d["smiles"], "formula": formula})
            print(f"{s}: resumed", flush=True)
            continue
        res, err = prep_one(d["smiles"], sdf_path)
        if res is None:
            print(f"{s}: {err}", flush=True)
            report.append({"slug": s, "status": err})
            continue
        mol, ff = res
        pdbqt_path = os.path.join(libdir, f"{s}.pdbqt")
        proc = subprocess.run(
            [os.path.join(VENV_BIN, "mk_prepare_ligand.py"), "-i", sdf_path,
             "-o", pdbqt_path], capture_output=True, text=True)
        if proc.returncode != 0 or not os.path.exists(pdbqt_path):
            print(f"{s}: MEEKO FAILED", flush=True)
            report.append({"slug": s, "status": "meeko_failed"})
            continue
        heavy = Chem.RemoveHs(mol).GetNumHeavyAtoms()
        formula = Descriptors.rdMolDescriptors.CalcMolFormula(mol)
        report.append({"slug": s, "chembl_id": d["chembl_id"],
                       "parent_active": d["parent_active"], "formula": formula,
                       "heavy_atoms": heavy, "forcefield": ff, "status": "ok"})
        library.append({"name": s, "slug": s, "chembl_id": d["chembl_id"],
                        "role": "decoy", "parent_active": d["parent_active"],
                        "smiles": d["smiles"], "formula": formula})
    with open(os.path.join(libdir, "prep_report.json"), "w") as fh:
        json.dump(report, fh, indent=2)
    with open(os.path.join(libdir, "library.json"), "w") as fh:
        json.dump(library, fh, indent=2)
    n_ok = sum(1 for r in report if r["status"] == "ok")
    print(f"{target}: prepared {n_ok}/{len(decoys)} decoys", flush=True)


if __name__ == "__main__":
    targets = sys.argv[1:] or ["all"]
    if "all" in targets:
        targets = ["bclxl", "sirt1"]
    for t in targets:
        prep_target(t)
