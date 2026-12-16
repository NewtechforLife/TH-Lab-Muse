#!/usr/bin/env python3
"""Analyze mTOR seed-robustness docking results.

For each compound x seed run in results/seed_robustness/, compute:
  - top-score distribution across seeds (mean, min, max, range, std)
  - hinge (Val2240) contact of the top pose per seed (count /5)
  - hinge contact across all 9 poses per seed (mean count /9)
  - for PP242: per-seed top-pose and best-in-top-3 symmetry-corrected
    RMSD vs the crystal pose (via scripts/rmsd_redock.py)

Reuses the contact definitions from scripts/analyze_contacts.py
(same key residues, same 4.5 A hinge cutoff, same PP242 centroid).

Usage (run from mtor/):
  python scripts/analyze_seed_robustness.py
Writes results/seed_robustness/analysis.json and prints a summary table.
"""
import json
import os
import re
import subprocess
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__)))
from analyze_contacts import (KEY_RESIDUES, PP242_CENTROID,
                              min_dist, read_residue_atoms)

VENV_PY = os.path.expanduser("~/workspace/longevity-screening/venv/bin/python")
COMPOUNDS = ["pp242", "srt1720", "dasatinib", "genistein",
             "bez235", "torin1", "torin2"]
SEEDS = [11, 23, 47, 101, 202]
ROOT = "results/seed_robustness"
RECEPTOR_PDB = "data/4JT5/receptor.pdb"


def read_all_poses(path):
    """Heavy-atom coords of every MODEL in a Vina poses.pdbqt."""
    poses, cur, in_model = [], [], False
    for line in open(path):
        if line.startswith("MODEL"):
            in_model, cur = True, []
        elif line.startswith("ENDMDL"):
            if in_model:
                poses.append(np.array(cur))
            in_model = False
        elif in_model and line.startswith(("ATOM", "HETATM")):
            ad_type = line.split()[-1]
            if ad_type in ("HD", "H", "CG0", "G0"):
                continue
            cur.append([float(line[30:38]), float(line[38:46]),
                        float(line[46:54])])
    return poses


def pp242_rmsd(poses_path):
    """Per-pose symmetry-corrected RMSD vs crystal PP242 (rmsd_redock.py)."""
    proc = subprocess.run(
        [VENV_PY, "scripts/rmsd_redock.py", "data/PP242.pdbqt",
         "data/PP242_crystal.pdb", "P2X", "data/PP242.sdf", poses_path],
        capture_output=True, text=True)
    if proc.returncode != 0:
        raise RuntimeError(f"rmsd_redock failed on {poses_path}:\n"
                           f"{proc.stdout[-800:]}\n{proc.stderr[-800:]}")
    rmsds = {}
    for line in proc.stdout.splitlines():
        m = re.match(r"pose (\d+): plain RMSD = ([\d.]+) A \| "
                     r"symmetry-corrected RMSD = ([\d.]+) A", line)
        if m:
            rmsds[int(m.group(1))] = float(m.group(3))
    return rmsds


def main():
    with open("lib/library.json") as fh:
        library = json.load(fh)
    names = {e["slug"]: e["name"] for e in library}
    res_atoms = read_residue_atoms(RECEPTOR_PDB)
    hinge_atoms = res_atoms["VAL2240"]

    results = {}
    for slug in COMPOUNDS:
        top_scores, hinge_top, hinge_all, centroid_top = [], [], [], []
        pp242 = {}
        for seed in SEEDS:
            d = os.path.join(ROOT, slug, f"seed_{seed}")
            with open(os.path.join(d, "energies.json")) as fh:
                energies = json.load(fh)
            top_scores.append(energies[0]["affinity"])
            poses = read_all_poses(os.path.join(d, "poses.pdbqt"))
            n_hinge = 0
            for p in poses:
                if min_dist(p, hinge_atoms) <= 4.5:
                    n_hinge += 1
            hinge_all.append(n_hinge)
            hinge_top.append(bool(min_dist(poses[0], hinge_atoms) <= 4.5))
            centroid_top.append(float(
                np.linalg.norm(poses[0].mean(axis=0) - PP242_CENTROID)))
            if slug == "pp242":
                rmsds = pp242_rmsd(os.path.join(d, "poses.pdbqt"))
                pp242[seed] = {
                    "top_pose_symm_rmsd": rmsds[1],
                    "best_in_top3_symm_rmsd": min(rmsds[i] for i in (1, 2, 3)),
                    "best_overall_symm_rmsd": min(rmsds.values()),
                    "all_symm_rmsd": [rmsds[i] for i in sorted(rmsds)],
                }
        top_scores = np.array(top_scores)
        rec = {
            "name": names[slug],
            "slug": slug,
            "top_scores_by_seed": {str(s): round(float(v), 3)
                                   for s, v in zip(SEEDS, top_scores)},
            "top_score_mean": round(float(top_scores.mean()), 3),
            "top_score_min": round(float(top_scores.min()), 3),
            "top_score_max": round(float(top_scores.max()), 3),
            "top_score_range": round(float(top_scores.max() - top_scores.min()), 3),
            "top_score_std": round(float(top_scores.std(ddof=1)), 3),
            "hinge_top_pose_count": f"{sum(hinge_top)}/5",
            "hinge_poses_per_seed": {str(s): int(n)
                                     for s, n in zip(SEEDS, hinge_all)},
            "hinge_poses_mean": round(float(np.mean(hinge_all)), 2),
            "centroid_top_by_seed": {str(s): round(float(v), 2)
                                     for s, v in zip(SEEDS, centroid_top)},
        }
        if pp242:
            rec["pp242_rmsd_by_seed"] = pp242
            rec["pp242_strict_pass_count"] = (
                f"{sum(1 for v in pp242.values() if v['top_pose_symm_rmsd'] <= 2.0)}/5")
            rec["pp242_relaxed_pass_count"] = (
                f"{sum(1 for v in pp242.values() if v['best_in_top3_symm_rmsd'] <= 2.0)}/5")
        results[slug] = rec

    out_path = os.path.join(ROOT, "analysis.json")
    with open(out_path, "w") as fh:
        json.dump(results, fh, indent=2)

    print(f"{'compound':<12} {'mean':>7} {'range':>6} {'std':>5}  "
          f"{'hinge top':>9} {'hinge/9':>7}")
    for slug in COMPOUNDS:
        r = results[slug]
        print(f"{r['name']:<12} {r['top_score_mean']:>7.2f} "
              f"{r['top_score_range']:>6.2f} {r['top_score_std']:>5.2f}  "
              f"{r['hinge_top_pose_count']:>9} {r['hinge_poses_mean']:>7.2f}")
    print("\nPP242 RMSD (symmetry-corrected, A):")
    for seed in SEEDS:
        v = results["pp242"]["pp242_rmsd_by_seed"][seed]
        print(f"  seed {seed}: top pose {v['top_pose_symm_rmsd']:.3f}, "
              f"best in top 3 {v['best_in_top3_symm_rmsd']:.3f}, "
              f"best overall {v['best_overall_symm_rmsd']:.3f}")
    print(f"PP242 strict pass (top pose <= 2.0 A): "
          f"{results['pp242']['pp242_strict_pass_count']}")
    print(f"PP242 relaxed pass (top 3 contains <= 2.0 A): "
          f"{results['pp242']['pp242_relaxed_pass_count']}")
    print(f"\nwrote {out_path}")


if __name__ == "__main__":
    main()
