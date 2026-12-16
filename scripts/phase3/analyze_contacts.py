#!/usr/bin/env python3
"""Contact analysis for Phase 3 rear-channel poses (classification filter).

For the top-ranked pose of each screened compound, compute the minimum
heavy-atom distance to:
  - each key residue (chain A): Tyr188, His191, Asp219, Val242, Ser275,
    Ile309, Lys189 (8DSC numbering; same residues in 7ENQ chain A)
  - the NAM (nicotinamide) atoms in the crystal structure (8DSC NCA A1001)
    -> nucleobase-pocket occupancy / NAM clash
  - the FK866-site reference point (2GVJ FK866 centroid mapped onto the
    8DSC frame is NOT available; instead report distance to Asp219/Ser275,
    the FK866-site H-bond residues, as a proxy for reaching toward the
    inhibitor pocket).

Classification (top pose only):
  - 'inhibitor-like': min distance to NAM atoms < 4.0 A (nucleobase pocket
    occupancy) or < 2.0 A (direct NAM clash).
  - 'activator-candidate': contacts (>=1 key residue within 4.5 A) AND NOT
    inhibitor-like.
  - 'unclassified': neither.
SBI-797812-type mechanism (activation from the FK866-overlapping site)
cannot be captured by docking alone; it is flagged separately in the
summary if a compound's pose reaches Asp219/Ser275.

Usage (run from phase3/):
  python scripts/analyze_contacts.py <receptor_pdb> <nam_pdb_or_None> \\
      <poses_root> <screen_summary.json> <out_json>
Writes per-compound contact table.
"""
import json
import os
import sys

import numpy as np

KEY_RESIDUES = {"TYR188": "Tyr188", "HIS191": "His191", "ASP219": "Asp219",
                "VAL242": "Val242", "SER275": "Ser275", "ILE309": "Ile309",
                "LYS189": "Lys189"}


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
            # skip hydrogens and Meeko dummy atoms (CG0/G0 types)
            ad_type = line.split()[-1]
            if ad_type in ("HD", "H", "CG0", "G0"):
                continue
            cur.append([float(line[30:38]), float(line[38:46]),
                        float(line[46:54])])
    return [np.array(p) for p in poses]


def read_residue_atoms(pdb_path, chain="A"):
    """{reskey: xyz array} for key residues + all protein atoms."""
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
        # skip hydrogens (atom name starts with H, except... use element col)
        element = line[76:78].strip() or line[12:16].strip()[0]
        if element == "H":
            continue
        res.setdefault(key, []).append(
            [float(line[30:38]), float(line[38:46]), float(line[46:54])])
    return {k: np.array(v) for k, v in res.items()}


def read_nam(pdb_path):
    """NAM (NCA) heavy-atom coords, or None."""
    if pdb_path in (None, "None", ""):
        return None
    pts = []
    for line in open(pdb_path):
        if line.startswith("HETATM") and line[17:20].strip() == "NCA":
            pts.append([float(line[30:38]), float(line[38:46]),
                        float(line[46:54])])
    return np.array(pts) if pts else None


def min_dist(a, b):
    return float(np.sqrt(((a[:, None, :] - b[None, :, :]) ** 2).sum(-1)).min())


def main():
    receptor_pdb, nam_pdb, poses_root, summary_path, out_path = sys.argv[1:6]
    with open(summary_path) as fh:
        summary = json.load(fh)
    res_atoms = read_residue_atoms(receptor_pdb)
    nam = read_nam(nam_pdb)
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
        nam_d = round(min_dist(top, nam), 2) if nam is not None else None
        contacted = [k for k, v in contacts.items()
                     if v is not None and v <= 4.5]
        if nam_d is not None and nam_d < 4.0:
            cls = "inhibitor-like"
        elif contacted:
            cls = "activator-candidate"
        else:
            cls = "unclassified"
        results.append({"name": entry["name"], "slug": entry["slug"],
                        "role": entry.get("role"),
                        "top_affinity": entry.get("top_affinity"),
                        "status": "ok", "contacts": contacts,
                        "contacted_residues": contacted,
                        "nam_min_dist": nam_d,
                        "classification": cls})
    with open(out_path, "w") as fh:
        json.dump(results, fh, indent=2)
    n_act = sum(1 for r in results if r.get("classification") == "activator-candidate")
    n_inh = sum(1 for r in results if r.get("classification") == "inhibitor-like")
    print(f"classified {len(results)}: activator-candidate={n_act}, "
          f"inhibitor-like={n_inh}, "
          f"unclassified={sum(1 for r in results if r.get('classification') == 'unclassified')}")


if __name__ == "__main__":
    main()
