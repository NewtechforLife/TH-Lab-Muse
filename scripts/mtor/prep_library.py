#!/usr/bin/env python3
"""Prepare the mTOR screening library (55 compounds).

Composition (task spec: known mTOR modulators + NAD+/aging pathway +
DrugAge compounds, PubChem-verified isomeric SMILES, no duplicates):
  - 14 mTOR modulators from data/mtor_library.csv (roles:
    reference_inhibitor PP242, mtor_inhibitor x11, reference_allosteric
    rapamycin/everolimus). Prepped here with the phase-2/3 protocol:
    ETKDGv3 conformer (seeds 42/1/7/123), MMFF (UFF fallback), Meeko.
    Rapamycin is reused from nampt/lib (already prepped the same way);
    everolimus is prepped here (same protocol).
  - 10 NAD+ pathway + 31 DrugAge compounds reused verbatim from
    phase3/lib (same prep protocol; SRT1720 already the free base).
    Their .sdf/.pdbqt are copied; library.json entries carry the
    phase-3 isomeric SMILES, CID, source and reason.

Outputs (run from mtor/):
  lib/<slug>.sdf, lib/<slug>.pdbqt, lib/prep_report.json, lib/library.json
"""
import csv
import json
import os
import re
import shutil
import subprocess

from rdkit import Chem
from rdkit.Chem import AllChem, Descriptors, rdMolDescriptors

VENV_BIN = os.path.expanduser("~/workspace/longevity-screening/venv/bin")
PHASE3_LIB = os.path.expanduser("~/workspace/longevity-screening/phase3/lib")
NAMPT_LIB = os.path.expanduser("~/workspace/longevity-screening/nampt/lib")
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


def meeko(sdf_path, pdbqt_path):
    proc = subprocess.run(
        [os.path.join(VENV_BIN, "mk_prepare_ligand.py"), "-i", sdf_path,
         "-o", pdbqt_path], capture_output=True, text=True)
    return proc.returncode == 0 and os.path.exists(pdbqt_path), proc


def main():
    report, library = [], []

    # --- Part 1: mTOR modulators (prep fresh, except rapamycin reuse) ---
    with open("data/mtor_library.csv", newline="") as fh:
        for r in csv.DictReader(fh):
            e = {"name": r["name"], "cid": int(r["pubchem_cid"]),
                 "role": r["role"], "source": r["source"],
                 "reason": r["reason"], "isomeric_smiles": r["smiles"]}
            s = slug(r["name"])
            sdf_path = os.path.join("lib", f"{s}.sdf")
            pdbqt_path = os.path.join("lib", f"{s}.pdbqt")
            if r["name"] == "Rapamycin":
                # reuse phase-2 prep (same protocol); rapamycin timed out
                # in docking there, but the ligand files are valid
                shutil.copy(os.path.join(NAMPT_LIB, "rapamycin.sdf"), sdf_path)
                shutil.copy(os.path.join(NAMPT_LIB, "rapamycin.pdbqt"), pdbqt_path)
                mol = Chem.MolFromMolFile(sdf_path, removeHs=True)
                heavy = mol.GetNumHeavyAtoms()
                n_rot = rdMolDescriptors.CalcNumRotatableBonds(mol)
                formula = Descriptors.rdMolDescriptors.CalcMolFormula(mol)
                print(f"Rapamycin: reused nampt/lib (heavy={heavy} rotbonds={n_rot})")
                report.append({"name": r["name"], "slug": s, "cid": e["cid"],
                               "role": e["role"], "formula": formula,
                               "heavy_atoms": heavy, "rotatable_bonds": n_rot,
                               "forcefield": "MMFF(reused)", "status": "ok"})
                library.append({**e, "slug": s, "formula": formula})
                continue
            res, err = prep_one(r["name"], r["smiles"], sdf_path)
            if res is None:
                print(f"{r['name']}: {err}")
                report.append({"name": r["name"], "slug": s, "status": err})
                continue
            mol, ff = res
            ok, proc = meeko(sdf_path, pdbqt_path)
            if not ok:
                print(f"{r['name']}: MEEKO FAILED\n{proc.stdout}\n{proc.stderr}")
                report.append({"name": r["name"], "slug": s, "status": "meeko_failed"})
                continue
            heavy = Chem.RemoveHs(mol).GetNumHeavyAtoms()
            n_rot = rdMolDescriptors.CalcNumRotatableBonds(Chem.RemoveHs(mol))
            formula = Descriptors.rdMolDescriptors.CalcMolFormula(mol)
            print(f"{r['name']}: heavy={heavy} rotbonds={n_rot} ff={ff}")
            report.append({"name": r["name"], "slug": s, "cid": e["cid"],
                           "role": e["role"], "formula": formula,
                           "heavy_atoms": heavy, "rotatable_bonds": n_rot,
                           "forcefield": ff, "status": "ok"})
            library.append({**e, "slug": s, "formula": formula})

    # --- Part 2: NAD+ pathway + DrugAge reuse from phase 3 ---
    with open(os.path.join(PHASE3_LIB, "library.json")) as fh:
        p3 = json.load(fh)
    with open(os.path.join(PHASE3_LIB, "prep_report.json")) as fh:
        p3rep = {r["slug"]: r for r in json.load(fh)}
    n_reuse = 0
    for e in p3:
        if e["role"] not in ("nad_pathway", "drugage"):
            continue
        s = e["slug"]
        for ext in ("sdf", "pdbqt"):
            src = os.path.join(PHASE3_LIB, f"{s}.{ext}")
            assert os.path.exists(src), f"missing phase3 file {src}"
            shutil.copy(src, os.path.join("lib", f"{s}.{ext}"))
        pr = p3rep[s]
        assert pr["status"] == "ok"
        report.append({"name": e["name"], "slug": s, "cid": e["cid"],
                       "role": e["role"], "formula": pr["formula"],
                       "heavy_atoms": pr["heavy_atoms"],
                       "rotatable_bonds": pr["rotatable_bonds"],
                       "forcefield": pr["forcefield"] + "(reused phase3)",
                       "status": "ok"})
        library.append({"name": e["name"], "slug": s, "cid": e["cid"],
                        "role": e["role"], "source": e["source"],
                        "reason": e["reason"], "formula": pr["formula"],
                        "isomeric_smiles": e["isomeric_smiles"]})
        n_reuse += 1
    print(f"reused {n_reuse} phase-3 compounds")

    # duplicate check (by canonical SMILES)
    seen = {}
    for e in library:
        can = Chem.MolToSmiles(Chem.MolFromSmiles(e["isomeric_smiles"]))
        assert can not in seen, f"duplicate: {e['name']} == {seen[can]}"
        seen[can] = e["name"]
    with open("lib/prep_report.json", "w") as fh:
        json.dump(report, fh, indent=2)
    with open("lib/library.json", "w") as fh:
        json.dump(library, fh, indent=2)
    n_ok = sum(1 for r in report if r["status"] == "ok")
    print(f"prepared {n_ok}/{len(report)} ligands "
          f"(library size {len(library)})")


if __name__ == "__main__":
    main()
