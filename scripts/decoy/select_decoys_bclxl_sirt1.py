#!/usr/bin/env python3
"""Select property-matched decoys for BCL-xL / SIRT1 enrichment test.

Same DUD-E-style method as select_decoys.py (NAMPT/mTOR, 2026-12-11):
  strict:  dMW<=25, dlogP<=1.0, dHBD<=1, dHBA<=2, drotb<=2, same charge,
           Morgan FP Tanimoto <0.3 to parent active, <0.4 to any active.
  relaxed (only to fill up when strict candidates are short, as in the
           mTOR precedent): dMW<=40, dlogP<=1.5, other criteria unchanged.

Differences from the NAMPT/mTOR run, and why:
  - Pool: existing decoy/pool_raw.json + pool_raw2.json plus
    pool_raw3.json (30k more random ChEMBL molecules fetched 2026-12-13
    with fetch_pool.py, seed 20261213). The BCL-xL actives are large and
    very lipophilic (MW 584-670, logP 6.3-7.6); the old pool alone had
    only 1-13 strict candidates per BCL-xL active.
  - Pool MW cap raised 650 -> 750 Da: two BCL-xL actives themselves
    exceed 650 Da, so a 650 cap would force systematically smaller
    decoys (Vina size bias in favour of the actives).
  - Strict candidates are picked before relaxed ones (the earlier script
    merged both tiers and sorted by Tanimoto only); within a tier,
    lowest Tanimoto first, as before.
  - Actives are processed scarcest-candidates-first within a target so a
    scarce active is not starved by an earlier one (each decoy used once
    per target).
  - Canonical SMILES of every compound in the BCL-xL and SIRT1 screening
    libraries (bcl2/lib/*.sdf, sirt1/lib/*.sdf) are excluded from the
    pool, so no screened compound can double as a decoy.

Actives:
  BCL-xL (4QVX): A-1155463, WEHI-539, A-1331852 (BCL-xL-selective).
    Venetoclax is BCL-2-selective, so it is NOT in the active set; it is
    recorded separately and its rank reported for reference only.
  SIRT1 (4ZZJ allosteric site): 4TQ, SRT1720, SRT2104, SRT2183.
    NOTE: direct SIRT1 activation by this STAC class is contested in
    the literature; the "active" set itself is disputed.

20 decoys per active (mTOR precedent; WEHI-539 cannot reach 25 even
relaxed in the old pool). Writes decoy/actives_bclxl_sirt1.json,
decoy/bclxl_decoys.json, decoy/sirt1_decoys.json.
Existing NAMPT/mTOR files are not touched.

Usage (run from longevity-screening/):
  venv/bin/python decoy/select_decoys_bclxl_sirt1.py
"""
import csv
import glob
import json
import os
import random

from rdkit import Chem, RDLogger
RDLogger.DisableLog("rdApp.*")
from rdkit.Chem import AllChem, Crippen, Descriptors, rdMolDescriptors
from rdkit.DataStructs import BulkTanimotoSimilarity, TanimotoSimilarity

ALLOWED = {"H", "C", "N", "O", "S", "P", "F", "Cl", "Br", "I"}
PER_ACTIVE = 20
MW_MAX = 750


def clean(smi, mw_max=MW_MAX):
    mol = Chem.MolFromSmiles(smi)
    if mol is None:
        return None
    frags = Chem.GetMolFrags(mol, asMols=True, sanitizeFrags=True)
    if len(frags) > 1:
        mol = max(frags, key=lambda m: m.GetNumHeavyAtoms())
    if any(a.GetSymbol() not in ALLOWED for a in mol.GetAtoms()):
        return None
    if not (150 <= Descriptors.MolWt(mol) <= mw_max):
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


def load_actives():
    spec = {
        "bclxl": ("bcl2/data/bclxl_library.csv",
                  ["A-1155463", "WEHI-539", "A-1331852"]),
        "sirt1": ("sirt1/data/sirt1_library.csv",
                  ["4TQ", "SRT1720", "SRT2104", "SRT2183"]),
    }
    actives = {}
    for tgt, (path, names) in spec.items():
        rows = {r["name"]: r for r in csv.DictReader(open(path))}
        lst = []
        for n in names:
            r = rows[n]
            mol = clean(r["smiles"], mw_max=1000)
            assert mol is not None, f"bad active SMILES {n}"
            lst.append({"name": n, "smiles": r["smiles"], "source": r["source"],
                        "role": r["role"], "props": props(mol), "fp": fp(mol),
                        "canon": Chem.MolToSmiles(mol)})
        actives[tgt] = lst
    # venetoclax: BCL-2-selective, reference only (not an active)
    rows = {r["name"]: r for r in csv.DictReader(open("bcl2/data/bclxl_library.csv"))}
    r = rows["venetoclax"]
    mol = clean(r["smiles"], mw_max=1000)
    actives["bclxl_reference_only"] = [{
        "name": "venetoclax", "smiles": r["smiles"], "source": r["source"],
        "role": r["role"], "props": props(mol), "fp": fp(mol),
        "canon": Chem.MolToSmiles(mol),
        "note": "BCL-2-selective; excluded from active set, rank reported for reference"}]
    return actives


def library_canonicals():
    canon = set()
    for pat in ("bcl2/lib/*.sdf", "sirt1/lib/*.sdf"):
        for path in glob.glob(pat):
            suppl = Chem.SDMolSupplier(path, removeHs=True)
            for mol in suppl:
                if mol is not None:
                    canon.add(Chem.MolToSmiles(mol))
    return canon


def main():
    rng = random.Random(20261213)
    actives = load_actives()
    all_active_fps = [a["fp"] for lst in actives.values() for a in lst]
    excluded_canon = {a["canon"] for lst in actives.values() for a in lst}
    lib_canon = library_canonicals()
    excluded_canon |= lib_canon
    print(f"library canonicals excluded: {len(lib_canon)}")
    with open("decoy/actives_bclxl_sirt1.json", "w") as fh:
        json.dump({t: [{k: v for k, v in a.items() if k != "fp"} for a in lst]
                   for t, lst in actives.items()}, fh, indent=2)
    for tgt in ("bclxl", "sirt1"):
        for a in actives[tgt]:
            p = a["props"]
            print(f"active {tgt} {a['name']}: MW {p['mw']:.1f} logP {p['logp']:.2f} "
                  f"HBD {p['hbd']} HBA {p['hba']} rotb {p['rotb']} q {p['charge']}")

    raw = {}
    for pf in ("decoy/pool_raw.json", "decoy/pool_raw2.json", "decoy/pool_raw3.json"):
        if not os.path.exists(pf):
            print(f"WARNING: {pf} missing, skipping")
            continue
        n0 = len(raw)
        for p in json.load(open(pf)):
            raw.setdefault(p["chembl_id"], p)
        print(f"{pf}: +{len(raw) - n0} new (total {len(raw)})")

    pool = []
    for p in raw.values():
        mol = clean(p["smiles"])
        if mol is None:
            continue
        canon = Chem.MolToSmiles(mol)
        if canon in excluded_canon:
            continue
        f = fp(mol)
        if max(BulkTanimotoSimilarity(f, all_active_fps)) >= 0.4:
            continue
        pool.append({"chembl_id": p["chembl_id"], "smiles": canon,
                     "props": props(mol), "fp": f})
    print(f"pool after filters: {len(pool)} / {len(raw)}")

    def candidates(a, used):
        strict, relaxed_only = [], []
        for p in pool:
            if p["chembl_id"] in used:
                continue
            if match(a["props"], p["props"]):
                t = TanimotoSimilarity(a["fp"], p["fp"])
                if t < 0.3:
                    strict.append((t, p))
            elif match(a["props"], p["props"], relaxed=True):
                t = TanimotoSimilarity(a["fp"], p["fp"])
                if t < 0.3:
                    relaxed_only.append((t, p))
        return strict, relaxed_only

    for tgt in ("bclxl", "sirt1"):
        # scarcest (strict+relaxed) first
        counts = {}
        for a in actives[tgt]:
            s, r = candidates(a, set())
            counts[a["name"]] = (len(s), len(r))
            print(f"  {tgt} {a['name']}: strict {len(s)}, relaxed-only {len(r)}")
        order = sorted(actives[tgt],
                       key=lambda a: counts[a["name"]][0] + counts[a["name"]][1])
        used, out = set(), []
        for a in order:
            strict, relaxed_only = candidates(a, used)
            for tier in (strict, relaxed_only):
                rng.shuffle(tier)
                tier.sort(key=lambda x: x[0])
            picked = [(t, p, False) for t, p in strict[:PER_ACTIVE]]
            if len(picked) < PER_ACTIVE:
                need = PER_ACTIVE - len(picked)
                picked += [(t, p, True) for t, p in relaxed_only[:need]]
            n_rel = sum(1 for _, _, r in picked if r)
            print(f"  {tgt} {a['name']}: picked {len(picked)}/{PER_ACTIVE} "
                  f"({n_rel} relaxed) tanimoto "
                  f"{min(t for t, _, _ in picked):.2f}-{max(t for t, _, _ in picked):.2f}"
                  if picked else f"  {tgt} {a['name']}: NONE FOUND", flush=True)
            for t, p, relaxed in picked:
                used.add(p["chembl_id"])
                out.append({"slug": f"{tgt}_d{len(out) + 1:03d}",
                            "chembl_id": p["chembl_id"], "smiles": p["smiles"],
                            "parent_active": a["name"],
                            "parent_tanimoto": round(t, 3),
                            "props": p["props"], "relaxed_match": relaxed})
        with open(f"decoy/{tgt}_decoys.json", "w") as fh:
            json.dump(out, fh, indent=2)
        print(f"{tgt}: {len(out)} decoys saved to decoy/{tgt}_decoys.json")
        # property-bias check: decoy mean vs parent active
        for a in actives[tgt]:
            ds = [d for d in out if d["parent_active"] == a["name"]]
            if not ds:
                continue
            for k in ("mw", "logp", "hbd", "hba", "rotb"):
                mean = sum(d["props"][k] for d in ds) / len(ds)
                print(f"    bias {a['name']} {k}: active {a['props'][k]:.2f} "
                      f"decoy mean {mean:.2f} (d {mean - a['props'][k]:+.2f})")
    print("DONE")


if __name__ == "__main__":
    main()
