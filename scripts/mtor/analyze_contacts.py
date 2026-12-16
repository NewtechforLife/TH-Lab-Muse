#!/usr/bin/env python3
"""Contact analysis for mTOR ATP-site poses (classification filter).

For the top-ranked pose of each screened compound, compute the minimum
heavy-atom distance to each key residue (chain A, 4JT5 numbering — the
residues within 4 A of crystal PP242 plus the hinge):
  Leu2185, Lys2187, Asp2195, Tyr2225, Ile2237, Gly2238, Trp2239,
  Val2240 (hinge), Met2345, Ile2356, Asp2357, Phe2358.
Also the distance from the pose centroid to the crystal PP242 centroid
(pocket-occupancy proxy; PP242 centroid = 51.856, -0.015, -49.146).

Classification (top pose only):
  - 'inhibitor-candidate': hinge Val2240 <= 4.5 A AND >= 3 key residues
    <= 4.5 A AND centroid distance <= 6.0 A (ATP-pocket occupancy in the
    same mode as known ATP-competitive inhibitors).
  - 'pocket-binder': >= 2 key residues <= 4.5 A AND centroid <= 6.0 A,
    but no hinge contact.
  - 'unclassified': neither (pose outside the pocket or no key contact).

The hinge H-bond (Val2240 backbone) is the defining interaction of
ATP-competitive kinase inhibitors; a pose that fills the pocket without
touching the hinge is not inhibitor-like.

Usage (run from mtor/):
  python scripts/analyze_contacts.py <receptor_pdb> <poses_root> \\
      <screen_summary.json> <out_json>
"""
import json
import os
import sys

import numpy as np

KEY_RESIDUES = {"LEU2185": "Leu2185", "LYS2187": "Lys2187",
                "ASP2195": "Asp2195", "TYR2225": "Tyr2225",
                "ILE2237": "Ile2237", "GLY2238": "Gly2238",
                "TRP2239": "Trp2239", "VAL2240": "Val2240(hinge)",
                "MET2345": "Met2345", "ILE2356": "Ile2356",
                "ASP2357": "Asp2357", "PHE2358": "Phe2358"}
PP242_CENTROID = np.array([51.856, -0.015, -49.146])


def read_poses_top(path):
    """Heavy-atom coords of pose 1 (MODEL 1) from a Vina poses.pdbqt."""
    poses = []
    cur = []
    in_model = False
    for line in open(path):
        if line.startswith("MODEL"):
            in_model = True
            cur = []
        elif line.startswith("ENDMDL"):
            if in_model:
                poses.append(cur)
            in_model = False
        elif in_model and line.startswith(("ATOM", "HETATM")):
            ad_type = line.split()[-1]
            if ad_type in ("HD", "H", "CG0", "G0"):
                continue
            cur.append([float(line[30:38]), float(line[38:46]),
                        float(line[46:54])])
    return [np.array(p) for p in poses]


def read_residue_atoms(pdb_path, chain="A"):
    res = {}
    for line in open(pdb_path):
        if not line.startswith("ATOM"):
            continue
        if line[21] != chain:
            continue
        resname = line[17:20].strip()
        resseq = int(line[22:26])
        key = f"{resname}{resseq}"
        if key not in KEY_RESIDUES:
            continue
        element = line[76:78].strip() or line[12:16].strip()[0]
        if element == "H":
            continue
        res.setdefault(key, []).append(
            [float(line[30:38]), float(line[38:46]), float(line[46:54])])
    return {k: np.array(v) for k, v in res.items()}


def min_dist(a, b):
    return float(np.sqrt(((a[:, None, :] - b[None, :, :]) ** 2).sum(-1)).min())


def main():
    receptor_pdb, poses_root, summary_path, out_path = sys.argv[1:5]
    with open(summary_path) as fh:
        summary = json.load(fh)
    res_atoms = read_residue_atoms(receptor_pdb)
    results = []
    for entry in summary:
        if entry.get("status") != "ok":
            results.append({"name": entry["name"], "slug": entry["slug"],
                            "role": entry.get("role"), "status": entry["status"],
                            "classification": "not-docked"})
            continue
        poses = read_poses_top(
            os.path.join(poses_root, entry['slug'], "poses.pdbqt"))
        top = poses[0]
        contacts = {}
        for key, label in KEY_RESIDUES.items():
            if key in res_atoms:
                contacts[label] = round(min_dist(top, res_atoms[key]), 2)
            else:
                contacts[label] = None
        centroid = top.mean(axis=0)
        cent_d = round(float(np.sqrt(((centroid - PP242_CENTROID) ** 2).sum())), 2)
        contacted = [k for k, v in contacts.items()
                     if v is not None and v <= 4.5]
        hinge = contacts.get("Val2240(hinge)")
        if (hinge is not None and hinge <= 4.5 and len(contacted) >= 3
                and cent_d <= 6.0):
            cls = "inhibitor-candidate"
        elif len(contacted) >= 2 and cent_d <= 6.0:
            cls = "pocket-binder"
        else:
            cls = "unclassified"
        results.append({"name": entry["name"], "slug": entry["slug"],
                        "role": entry.get("role"),
                        "top_affinity": entry.get("top_affinity"),
                        "status": "ok", "contacts": contacts,
                        "contacted_residues": contacted,
                        "hinge_val2240_dist": hinge,
                        "pp242_centroid_dist": cent_d,
                        "classification": cls})
    with open(out_path, "w") as fh:
        json.dump(results, fh, indent=2)
    from collections import Counter
    print(Counter(r.get("classification") for r in results))


if __name__ == "__main__":
    main()
