#!/usr/bin/env python3
"""Compare protonation/exhaustiveness docking poses vs neutral exh8 baseline:
centroid shift and contact-residue Jaccard (4.5 A), reusing fingerprint.py."""
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(__file__))
from fingerprint import fingerprint, jaccard, parse_receptor, parse_top_pose  # noqa: E402

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
RECEPTORS = {"ampk": "ampk/data/4CFE/receptor.pdb",
             "bclxl": "bcl2/data/4QVX/receptor.pdb"}


def main():
    path = os.path.join(ROOT, "audit_remediation", "results",
                        "protonation_exhaustiveness.json")
    records = json.load(open(path))
    receptors = {t: parse_receptor(os.path.join(ROOT, p))
                 for t, p in RECEPTORS.items()}
    fps = {}
    for r in records:
        if r.get("status") != "ok":
            continue
        ligand = parse_top_pose(os.path.join(ROOT, r["poses_path"]))
        fp = fingerprint(receptors[r["target"]], ligand, 4.5)
        r["contacts_4p5A"] = sorted(fp["contacts_4p5A"])
        r["hbond_like_3p5A"] = sorted(fp["hbond_like_3p5A"])
        r["centroid"] = fp["centroid"]
        fps[(r["key"], r["form"], r["exhaustiveness"])] = fp
    for r in records:
        if r.get("status") != "ok":
            continue
        base = fps.get((r["key"], "neutral", 8))
        if base is None:
            continue
        r["centroid_shift_vs_neutral_exh8_A"] = round(float(np.linalg.norm(
            np.array(r["centroid"]) - np.array(base["centroid"]))), 2)
        r["contact_jaccard_vs_neutral_exh8"] = round(jaccard(
            r["contacts_4p5A"], base["contacts_4p5A"].keys()), 3)
    with open(path, "w") as fh:
        json.dump(records, fh, indent=1, ensure_ascii=False)
    for r in records:
        print(r["key"], r["form"], "exh", r["exhaustiveness"],
              r.get("top_affinity"),
              "shift", r.get("centroid_shift_vs_neutral_exh8_A"),
              "jaccard", r.get("contact_jaccard_vs_neutral_exh8"),
              "hbond", r.get("hbond_like_3p5A"))


if __name__ == "__main__":
    main()
