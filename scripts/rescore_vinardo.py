#!/usr/bin/env python3
"""Rescore saved docking poses with the Vinardo scoring function (no redocking).

Reuses the saved multi-MODEL poses.pdbqt files from the screens and
re-evaluates each pose with Vina 1.2.7's Vinardo scoring function
(Vina(sf_name='vinardo').score()). Also records the Vina-sf score() of the
same poses as a method check (score() re-evaluates from the written PDBQT
coordinates, so it reproduces the dock energies only to ~0.3 kcal/mol;
the top pose matches to ~0.003).

Scope per target:
  - every ok compound: top pose (pose 1) rescored with Vinardo.
  - "full" set (top 10 by Vina top affinity + named references): all poses
    rescored with Vinardo (and with Vina-sf for the method check).

Usage (run from ~/workspace/longevity-screening/):
  python scripts/rescore_vinardo.py nampt
  python scripts/rescore_vinardo.py mtor
Writes results/rescoring/<target>_vinardo.json (checkpointed per compound).
"""
import argparse
import json
import os
import sys
import tempfile
import time

sys.path.insert(0, os.path.expanduser("~/workspace/longevity-screening"))
from vina import Vina  # noqa: E402

ROOT = os.path.expanduser("~/workspace/longevity-screening")

TARGETS = {
    "nampt": {
        "receptor": "phase3/data/8DSC/receptor_v3.pdbqt",
        "box": "phase3/data/8DSC/box_center.txt",
        "summary": "phase3/results/screen_8DSC/summary_full.json",
        "poses_root": "phase3/results/screen_8DSC",
        "full_extra": ["nat"],  # references not already in top 10
        "top_n": 10,
    },
    "mtor": {
        "receptor": "mtor/data/4JT5/receptor.pdbqt",
        "box": "mtor/data/4JT5/box_center.txt",
        "summary": "mtor/results/screen_4JT5/summary_full.json",
        "poses_root": "mtor/results/screen_4JT5",
        "full_extra": ["pp242"],
        "top_n": 10,
    },
    "ampk": {
        "receptor": "ampk/data/4CFE/receptor.pdbqt",
        "box": "ampk/data/4CFE/box_center.txt",
        "summary": "ampk/results/screen_4CFE/summary.json",
        "poses_root": "ampk/results/screen_4CFE",
        "full_extra": ["gsk621", "salicylic_acid"],
        "top_n": 10,
    },
    "bclxl": {
        "receptor": "bcl2/data/4QVX/receptor.pdbqt",
        "box": "bcl2/data/4QVX/box_center.txt",
        "summary": "bcl2/results/screen_4QVX/summary.json",
        "poses_root": "bcl2/results/screen_4QVX",
        "full_extra": ["abt-737"],  # 6th control, outside top 10
        "top_n": 10,
        "box_size": 26,  # user-approved 26 A box for this target
    },
    "sirt1": {
        "receptor": "sirt1/data/4ZZJ/receptor.pdbqt",
        "box": "sirt1/data/4ZZJ/box_center.txt",
        "summary": "sirt1/results/screen_4ZZJ/summary.json",
        "poses_root": "sirt1/results/screen_4ZZJ",
        "full_extra": ["resveratrol", "piceatannol"],  # controls outside top 10
        "top_n": 10,
    },
}


def split_poses(pdbqt_path, out_dir):
    """Split a multi-MODEL poses.pdbqt into single-pose files."""
    os.makedirs(out_dir, exist_ok=True)
    files, cur = [], []
    with open(pdbqt_path) as fh:
        for line in fh:
            if line.startswith("MODEL"):
                cur = [line]
            elif line.startswith("ENDMDL"):
                cur.append(line)
                n = len(files) + 1
                p = os.path.join(out_dir, f"pose_{n}.pdbqt")
                body = [ln for ln in cur if not ln.startswith(("MODEL", "ENDMDL"))]
                with open(p, "w") as out:
                    out.writelines(body)
                files.append(p)
                cur = []
            elif cur:
                cur.append(line)
    return files


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("target", choices=sorted(TARGETS))
    args = ap.parse_args()
    cfg = TARGETS[args.target]
    os.chdir(ROOT)

    with open(cfg["summary"]) as fh:
        data = json.load(fh)
    items = data if isinstance(data, list) else data.get("results") or list(data.values())
    ok = [i for i in items if i.get("status") == "ok"]
    ok.sort(key=lambda x: x.get("top_affinity", 0))
    top_slugs = [i["slug"] for i in ok[: cfg["top_n"]]]
    full_set = set(top_slugs) | set(cfg["full_extra"])
    print(f"{args.target}: {len(ok)} ok compounds; full set ({len(full_set)}): "
          f"{sorted(full_set)}", flush=True)

    out_dir = os.path.join("results", "rescoring")
    os.makedirs(out_dir, exist_ok=True)
    out_path = os.path.join(out_dir, f"{args.target}_vinardo.json")
    results = {}
    if os.path.exists(out_path):
        with open(out_path) as fh:
            results = json.load(fh).get("compounds", {})
        print(f"resuming: {len(results)} compounds already done", flush=True)

    center = [float(x) for x in open(cfg["box"]).read().split()]
    scorers = {}
    for sf in ("vina", "vinardo"):
        v = Vina(sf_name=sf, verbosity=0)
        v.set_receptor(cfg["receptor"])
        v.compute_vina_maps(center=center, box_size=[cfg.get("box_size", 20)] * 3)
        scorers[sf] = v

    with tempfile.TemporaryDirectory() as tmp:
        for entry in ok:
            slug = entry["slug"]
            if slug in results and results[slug].get("done"):
                continue
            t0 = time.time()
            poses_file = os.path.join(cfg["poses_root"], slug, "poses.pdbqt")
            pose_files = split_poses(poses_file, os.path.join(tmp, slug))
            n_poses = len(pose_files)
            vina_energies = [p["affinity"] for p in entry["poses"]]
            rec = {"name": entry["name"], "slug": slug, "role": entry.get("role"),
                   "vina_top": entry["top_affinity"],
                   "vina_energies": vina_energies,
                   "n_poses": n_poses, "full": slug in full_set}
            for sf in ("vina", "vinardo"):
                scores = []
                n_eval = n_poses if slug in full_set else 1
                for pf in pose_files[:n_eval]:
                    scorers[sf].set_ligand_from_file(pf)
                    arr = scorers[sf].score()
                    scores.append({"total": round(float(arr[0]), 3),
                                   "lig_inter": round(float(arr[1]), 3),
                                   "lig_intra": round(float(arr[5]), 3),
                                   "torsions": round(float(arr[6]), 3)})
                rec[f"{sf}_scores"] = scores
            rec["vinardo_top"] = rec["vinardo_scores"][0]["total"]
            rec["vina_score_top"] = rec["vina_scores"][0]["total"]
            rec["seconds"] = round(time.time() - t0, 1)
            rec["done"] = True
            results[slug] = rec
            with open(out_path, "w") as fh:
                json.dump({"target": args.target,
                           "receptor": cfg["receptor"],
                           "method": "Vina 1.2.7 score() on saved poses, no redocking",
                           "compounds": results}, fh, indent=2)
            print(f"{slug}: vina {rec['vina_top']:.2f} -> vinardo "
                  f"{rec['vinardo_top']:.2f} ({rec['seconds']}s)", flush=True)
    print(f"done {args.target}: {len(results)} compounds -> {out_path}", flush=True)


if __name__ == "__main__":
    main()
