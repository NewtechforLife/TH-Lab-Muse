#!/usr/bin/env python3
"""Vina docking with an explicit random seed (mTOR seed-robustness check).

Same protocol as phases 1-2 and the mTOR screen: box 20x20x20 A,
exhaustiveness 8, 9 poses. The ONLY change vs dock.py is the explicit
seed, passed to the Vina constructor (seed=0 means "randomly chosen";
any nonzero seed is used as-is).

Usage (run from mtor/):
  python scripts/dock_seed.py <receptor.pdbqt> <ligand.pdbqt> <box_center.txt> <out_dir> --seed N
Writes <out_dir>/poses.pdbqt, <out_dir>/energies.json and
<out_dir>/run.json (seed, seconds).
"""
import argparse
import json
import os
import time

from vina import Vina

ap = argparse.ArgumentParser()
ap.add_argument("receptor")
ap.add_argument("ligand")
ap.add_argument("box_file")
ap.add_argument("out_dir")
ap.add_argument("--seed", type=int, required=True)
ap.add_argument("--box-size", type=float, default=20.0)
ap.add_argument("--exhaustiveness", type=int, default=8)
args = ap.parse_args()
receptor, ligand, box_file, out_dir = args.receptor, args.ligand, args.box_file, args.out_dir
os.makedirs(out_dir, exist_ok=True)
center = [float(x) for x in open(box_file).read().split()]
print("box center:", center, "box size:", args.box_size, "seed:", args.seed)

t0 = time.time()
v = Vina(sf_name="vina", seed=args.seed, verbosity=1)
v.set_receptor(receptor)
v.set_ligand_from_file(ligand)
v.compute_vina_maps(center=center, box_size=[args.box_size] * 3)
v.dock(exhaustiveness=args.exhaustiveness, n_poses=9)

energies = v.energies(n_poses=9)
print("energies (kcal/mol):")
for i, e in enumerate(energies):
    print(f"  pose {i+1}: {e[0]:.3f}  (rmsd_lb {e[1]:.3f}, rmsd_ub {e[2]:.3f})")

v.write_poses(os.path.join(out_dir, "poses.pdbqt"), n_poses=9, overwrite=True)
with open(os.path.join(out_dir, "energies.json"), "w") as fh:
    json.dump([{"pose": i + 1, "affinity": float(e[0])} for i, e in enumerate(energies)], fh, indent=2)
dt = time.time() - t0
with open(os.path.join(out_dir, "run.json"), "w") as fh:
    json.dump({"seed": args.seed, "seconds": round(dt, 1),
               "exhaustiveness": args.exhaustiveness, "n_poses": 9,
               "box_size": args.box_size, "center": center}, fh, indent=2)
print(f"wrote {out_dir} ({dt:.0f}s, seed {args.seed})")
