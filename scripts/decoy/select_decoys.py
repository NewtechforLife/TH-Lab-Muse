#!/usr/bin/env python3
"""Select property-matched decoys for the enrichment test (DUD-E style).

For each active, pick pool molecules matching physicochemical properties
(MW, logP, HBD, HBA, rotatable bonds, formal charge) while keeping
structural similarity low (Morgan FP Tanimoto < 0.3 to the parent active,
< 0.4 to any active of either target). Each decoy is used once.

Actives (sources recorded in decoy/actives.json):
  NAMPT rear channel (8DSC): NP-A1-R (PDB 8DSC, Ratia et al. 2023),
    NAT (PDB 7ENQ, Yao et al. 2022), SBI-797812 (Gardell et al. 2019).
  mTOR kinase (4JT5): PP242 (PDB 4JT5, Yang et al. 2013) + 11
    ATP-competitive inhibitors from mtor/data/mtor_library.csv.

Matching tolerances: dMW<=25, dlogP<=1.0, dHBD<=1, dHBA<=2, drotb<=2,
same formal charge. If an active is short, relax to dMW<=40, dlogP<=1.5
(and record it).

Usage (run from longevity-screening/):
  python decoy/select_decoys.py [--per-active-nampt 25] [--per-active-mtor 20]
Writes decoy/nampt_decoys.json, decoy/mtor_decoys.json, decoy/actives.json.
"""
import argparse
import csv
import json
import random

from rdkit import Chem
from rdkit.Chem import AllChem, Crippen, Descriptors, rdMolDescriptors
from rdkit.DataStructs import TanimotoSimilarity

ALLOWED = {"H", "C", "N", "O", "S", "P", "F", "Cl", "Br", "I"}


def clean(smi):
    mol = Chem.MolFromSmiles(smi)
    if mol is None:
        return None
    # keep largest fragment (strip salts)
    frags = Chem.GetMolFrags(mol, asMols=True, sanitizeFrags=True)
    if len(frags) > 1:
        mol = max(frags, key=lambda m: m.GetNumHeavyAtoms())
    if any(a.GetSymbol() not in ALLOWED for a in mol.GetAtoms()):
        return None
    mw = Descriptors.MolWt(mol)
    if not (150 <= mw <= 650):
        return None
    return mol


def props(mol):
    return {
        "mw": Descriptors.MolWt(mol),
        "logp": Crippen.MolLogP(mol),
        "hbd": rdMolDescriptors.CalcNumHBD(mol),
        "hba": rdMolDescriptors.CalcNumHBA(mol),
        "rotb": rdMolDescriptors.CalcNumRotatableBonds(mol),
        "charge": Chem.GetFormalCharge(mol),
    }


def fp(mol):
    return AllChem.GetMorganFingerprintAsBitVect(mol, 2, nBits=2048)


def match(a, b, relaxed=False):
    dmw = 40 if relaxed else 25
    dlp = 1.5 if relaxed else 1.0
    return (abs(a["mw"] - b["mw"]) <= dmw and abs(a["logp"] - b["logp"]) <= dlp
            and abs(a["hbd"] - b["hbd"]) <= 1 and abs(a["hba"] - b["hba"]) <= 2
            and abs(a["rotb"] - b["rotb"]) <= 2 and a["charge"] == b["charge"])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--per-active-nampt", type=int, default=25)
    ap.add_argument("--per-active-mtor", type=int, default=20)
    args = ap.parse_args()
    rng = random.Random(20261211)

    # ---- actives ----
    nampt_actives = [
        {"name": "NP-A1-R", "smiles": "CSc1ccc(CNC(=O)[C@@H]2CCCN(c3ncnc4nn(-c5ccc(C)cc5)cc34)C2)cc1",
         "source": "N-PAM activator; PDB 8DSC ligand TIE; Ratia et al. 2023"},
        {"name": "NAT", "smiles": "CC(C)(C)c1ccccc1OCC(=O)Nc1ccc(O)cc1",
         "source": "NAMPT activator; PDB 7ENQ ligand J7F; Yao et al. 2022"},
        {"name": "SBI-797812", "smiles": "C1CC2CN(CC1O2)S(=O)(=O)C3=CC=C(C=C3)NC(=O)NCC4=CC=NC=C4",
         "source": "NAMPT activator; Gardell et al. 2019 (EC50 0.37 uM)"},
    ]
    mtor_actives = []
    with open("mtor/data/mtor_library.csv", newline="") as fh:
        for r in csv.DictReader(fh):
            if r["role"] in ("reference_inhibitor", "mtor_inhibitor"):
                mtor_actives.append({"name": r["name"], "smiles": r["smiles"],
                                     "source": r["source"]})
    actives = {"nampt": nampt_actives, "mtor": mtor_actives}
    for tgt, lst in actives.items():
        for a in lst:
            mol = clean(a["smiles"])
            assert mol is not None, f"bad active SMILES {a['name']}"
            a["props"] = props(mol)
            a["fp"] = fp(mol)
            a["canon"] = Chem.MolToSmiles(mol)
    all_active_fps = [a["fp"] for lst in actives.values() for a in lst]
    all_active_canon = {a["canon"] for lst in actives.values() for a in lst}
    with open("decoy/actives.json", "w") as fh:
        json.dump({t: [{k: v for k, v in a.items() if k != "fp"}
                       for a in lst] for t, lst in actives.items()}, fh, indent=2)
    print(f"actives: NAMPT {len(nampt_actives)}, mTOR {len(mtor_actives)}")

    # ---- pool ----
    with open("decoy/pool_raw.json") as fh:
        raw = json.load(fh)
    pool = []
    for p in raw:
        mol = clean(p["smiles"])
        if mol is None:
            continue
        canon = Chem.MolToSmiles(mol)
        if canon in all_active_canon:
            continue
        f = fp(mol)
        if any(TanimotoSimilarity(f, af) >= 0.4 for af in all_active_fps):
            continue
        pool.append({"chembl_id": p["chembl_id"], "smiles": canon,
                     "props": props(mol), "fp": f})
    print(f"pool after filters: {len(pool)} / {len(raw)}")

    # ---- match ----
    def select(lst, per_active, label):
        used = set()
        out = []
        for a in lst:
            cands = []
            for p in pool:
                if p["chembl_id"] in used:
                    continue
                if not match(a["props"], p["props"]):
                    continue
                t = TanimotoSimilarity(a["fp"], p["fp"])
                if t >= 0.3:
                    continue
                cands.append((t, p))
            relaxed = False
            if len(cands) < per_active:
                relaxed = True
                for p in pool:
                    if p["chembl_id"] in used:
                        continue
                    if not match(a["props"], p["props"], relaxed=True):
                        continue
                    t = TanimotoSimilarity(a["fp"], p["fp"])
                    if t >= 0.3:
                        continue
                    if all(c[1]["chembl_id"] != p["chembl_id"] for c in cands):
                        cands.append((t, p))
            rng.shuffle(cands)
            cands.sort(key=lambda x: x[0])
            picked = cands[:per_active]
            print(f"  {label} {a['name']}: {len(picked)}/{per_active}"
                  f"{' (relaxed)' if relaxed else ''} "
                  f"tanimoto {min(t for t, _ in picked):.2f}-{max(t for t, _ in picked):.2f}"
                  if picked else f"  {label} {a['name']}: NONE FOUND", flush=True)
            for i, (t, p) in enumerate(picked, 1):
                used.add(p["chembl_id"])
                out.append({"slug": f"{label}_d{len(out)+1:03d}",
                            "chembl_id": p["chembl_id"], "smiles": p["smiles"],
                            "parent_active": a["name"], "parent_tanimoto": round(t, 3),
                            "props": p["props"], "relaxed_match": relaxed})
        return out

    nampt_decoys = select(nampt_actives, args.per_active_nampt, "nampt")
    mtor_decoys = select(mtor_actives, args.per_active_mtor, "mtor")
    for name, data in [("nampt", nampt_decoys), ("mtor", mtor_decoys)]:
        with open(f"decoy/{name}_decoys.json", "w") as fh:
            json.dump([{k: v for k, v in d.items()} for d in data], fh, indent=2)
        print(f"{name}: {len(data)} decoys saved")
    print("DONE")


if __name__ == "__main__":
    main()
