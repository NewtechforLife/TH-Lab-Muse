#!/usr/bin/env python3
"""Recover exact-gate-input 991 seed 202 poses via coordinates_only.

Vina 1.2.7 deterministically aborts in write_poses()/poses() for this
run (internal_error), although docking and energies() complete and
poses(coordinates_only=True) returns coordinates. The coordinate-array
atom order was exact-matched against the completed seed-11 poses file:
COORD_TO_PDBQT_SERIAL[i] is the PDBQT serial of coordinate row i.
This script re-docks seed 202 once and reconstructs poses.pdbqt from
the input atom records with the recovered coordinates.
"""
import json
import os
import time

from vina import Vina

COORD_TO_PDBQT_SERIAL = [
    1, 8, 2, 3, 4, 5, 30, 6, 7, 9, 10, 20, 11, 12, 13, 14, 15, 16, 17,
    18, 19, 21, 22, 23, 24, 25, 26, 27, 28, 29, 32, 31, 33,
]
OUT_DIR = "results/seed_robustness/gate_input_991/seed_202"


def main():
    center = [float(x) for x in open("data/4CFE/box_center.txt").read().split()]
    os.makedirs(OUT_DIR, exist_ok=True)
    t0 = time.time()
    v = Vina(sf_name="vina", seed=202, verbosity=1)
    v.set_receptor("data/4CFE/receptor.pdbqt")
    v.set_ligand_from_file("data/C991.pdbqt")
    v.compute_vina_maps(center=center, box_size=[20.0, 20.0, 20.0])
    v.dock(exhaustiveness=8, n_poses=9)
    energies = v.energies(n_poses=9)
    coords = v.poses(n_poses=len(energies), coordinates_only=True)
    assert coords.shape == (len(energies), 33, 3), coords.shape

    atom_lines = {}
    for line in open("data/C991.pdbqt"):
        if line.startswith(("ATOM", "HETATM")):
            atom_lines[int(line[6:11])] = line.rstrip("\n")
    assert sorted(atom_lines) == list(range(1, 34))
    serial_to_coord_idx = {serial: i for i, serial in
                           enumerate(COORD_TO_PDBQT_SERIAL)}
    assert sorted(serial_to_coord_idx) == list(range(1, 34))

    with open(os.path.join(OUT_DIR, "poses.pdbqt"), "w") as fh:
        for pose_idx, pose_coords in enumerate(coords, start=1):
            fh.write(f"MODEL {pose_idx}\n")
            for serial in range(1, 34):
                x, y, z = pose_coords[serial_to_coord_idx[serial]]
                if serial in (19, 33):
                    # Input polar Hs sit at 0,0,0; Vina returns garbage
                    # transformed H coordinates that overflow PDBQT fields
                    # (and likely trigger the write_poses abort). Heavy-atom
                    # RMSD does not use them; restore the input placeholder.
                    x, y, z = 0.0, 0.0, 0.0
                line = atom_lines[serial]
                fh.write(f"{line[:30]}{x:8.3f}{y:8.3f}{z:8.3f}{line[54:]}\n")
            fh.write("ENDMDL\n")
    with open(os.path.join(OUT_DIR, "energies.json"), "w") as fh:
        json.dump([{"pose": i + 1, "affinity": float(e[0])}
                   for i, e in enumerate(energies)], fh, indent=2)
    with open(os.path.join(OUT_DIR, "run.json"), "w") as fh:
        json.dump({
            "seed": 202,
            "seconds": round(time.time() - t0, 1),
            "exhaustiveness": 8,
            "n_poses": 9,
            "box_size": 20.0,
            "center": center,
            "recovery": ("Vina write_poses()/poses() aborted with "
                         "internal_error; poses reconstructed from "
                         "poses(coordinates_only=True). Coordinate atom "
                         "order exact-matched on completed seed 11. Polar-H "
                         "coordinates restored to input 0,0,0 placeholder."),
        }, fh, indent=2)
    print(f"recovered {len(energies)} poses to {OUT_DIR}")


if __name__ == "__main__":
    main()
