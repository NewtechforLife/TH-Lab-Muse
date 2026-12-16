#!/usr/bin/env python3
"""Generic Vina docking with the phase-1 protocol.

Box: 20x20x20 A centered on the given box center (default; override with
--box-size N). Exhaustiveness 8, 9 poses.
Usage:
  python scripts/dock.py <receptor.pdbqt> <ligand.pdbqt> <box_center.txt> <out_dir> [--box-size N]
Writes <out_dir>/poses.pdbqt and <out_dir>/energies.json.
"""
import argparse
import json
import os

from vina import Vina

ap = argparse.ArgumentParser()
ap.add_argument("receptor")
ap.add_argument("ligand")
ap.add_argument("box_file")
ap.add_argument("out_dir")
ap.add_argument("--box-size", type=float, default=20.0)
ap.add_argument("--exhaustiveness", type=int, default=8)
args = ap.parse_args()
receptor, ligand, box_file, out_dir = args.receptor, args.ligand, args.box_file, args.out_dir
os.makedirs(out_dir, exist_ok=True)
center = [float(x) for x in open(box_file).read().split()]
print("box center:", center, "box size:", args.box_size)

v = Vina(sf_name="vina", verbosity=1)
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
print("wrote", out_dir)
