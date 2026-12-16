#!/usr/bin/env python3
"""Fetch a random drug-like molecule pool from ChEMBL for decoy generation.

Downloads N random molecules via the ChEMBL API (random offsets into the
full molecule table), keeps canonical SMILES + basic properties, and saves
decoy/pool_raw.json. No paid service, public API only.

Usage (run from longevity-screening/):
  python decoy/fetch_pool.py [--n 6000] [--batch 1000]
"""
import argparse
import json
import os
import random
import time
import urllib.request

BASE = "https://www.ebi.ac.uk/chembl/api/data/molecule.json"


def get_json(url, tries=3):
    for i in range(tries):
        try:
            with urllib.request.urlopen(url, timeout=60) as r:
                return json.load(r)
        except Exception as e:
            print(f"  fetch failed ({e}), retry {i+1}/{tries}")
            time.sleep(5)
    raise RuntimeError(f"failed to fetch {url}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, default=6000)
    ap.add_argument("--batch", type=int, default=1000)
    ap.add_argument("--seed", type=int, default=20261211)
    ap.add_argument("--out", default="decoy/pool_raw.json")
    args = ap.parse_args()
    os.makedirs("decoy", exist_ok=True)

    meta = get_json(BASE + "?limit=1")
    total = meta["page_meta"]["total_count"]
    print(f"ChEMBL total molecules: {total}")

    rng = random.Random(args.seed)
    offsets = sorted(rng.sample(range(0, total - args.batch), args.n // args.batch))
    pool = []
    seen = set()
    for off in offsets:
        url = f"{BASE}?limit={args.batch}&offset={off}"
        d = get_json(url)
        for m in d["molecules"]:
            smi = (m.get("molecule_structures") or {}).get("canonical_smiles")
            cid = m.get("molecule_chembl_id")
            if not smi or not cid or cid in seen:
                continue
            seen.add(cid)
            pool.append({"chembl_id": cid, "smiles": smi,
                         "max_phase": m.get("max_phase")})
        print(f"offset {off}: pool now {len(pool)}", flush=True)
        time.sleep(1)
    with open(args.out, "w") as fh:
        json.dump(pool, fh)
    print(f"saved {len(pool)} molecules to {args.out}")


if __name__ == "__main__":
    main()
