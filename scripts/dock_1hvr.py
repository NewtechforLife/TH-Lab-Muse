#!/usr/bin/env python3
"""Run AutoDock Vina redocking of XK263 into HIV-1 protease (PDB 1HVR).

Box: 20x20x20 A centered on the crystal ligand centroid (data/box_center.txt).
Exhaustiveness 8, 9 poses. Writes results/poses.pdbqt and results/energies.txt.
"""
import json
from vina import Vina

center = [float(x) for x in open("data/box_center.txt").read().split()]
print("box center:", center)

v = Vina(sf_name="vina", verbosity=1)
v.set_receptor("data/receptor.pdbqt")
v.set_ligand_from_file("data/ligand.pdbqt")
v.compute_vina_maps(center=center, box_size=[20, 20, 20])
v.dock(exhaustiveness=8, n_poses=9)

energies = v.energies(n_poses=9)
print("energies (kcal/mol):")
for i, e in enumerate(energies):
    print(f"  pose {i+1}: {e[0]:.3f}  (rmsd_lb {e[1]:.3f}, rmsd_ub {e[2]:.3f})")

v.write_poses("results/poses.pdbqt", n_poses=9, overwrite=True)
with open("results/energies.json", "w") as fh:
    json.dump([{"pose": i + 1, "affinity": float(e[0])} for i, e in enumerate(energies)], fh, indent=2)
print("wrote results/poses.pdbqt")
