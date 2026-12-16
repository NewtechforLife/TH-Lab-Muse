#!/usr/bin/env python3
"""Split PDB 4JT5 into receptor (chain A ATOM records only) and box center
from the crystal PP242 ligand (P2X A2601, 23 heavy atoms).

Rationale (recorded 2026-12-11):
  - 4JT5 = mTORdeltaN-mLST8 + PP242, X-ray, 3.45 A (Yang et al., Nature 2013).
    Best resolution of the three ATP-competitive inhibitor structures
    (4JSX Torin2 3.5 A, 4JT6 PI-103 3.6 A); PP242 is the smallest gate
    ligand (23 heavy atoms vs Torin2 32, PI-103 26).
  - The ATP pocket is entirely within mTOR chain A: min distance from
    P2X(A) to chain B = 20.3 A, to mLST8 chains C/D > 30 A. Chain B is the
    second complex in the asymmetric unit and is dropped, as are C/D.
  - Missing residues in chain A (111 total: 1607-1610, 1815-1866,
    2437-2491 activation loop) are all >= 10.9 A from the ligand
    (nearest modelled neighbours of the 2437-2491 gap are 21-27 A away);
    none line the ATP pocket.
  - Contact residues within 4 A of P2X(A): Leu2185, Lys2187, Asp2195,
    Tyr2225, Ile2237, Gly2238, Trp2239, Val2240 (hinge), Met2345,
    Ile2356, Asp2357, Phe2358.

Outputs (run from mtor/):
  data/4JT5/receptor.pdb, data/4JT5/box_center.txt
"""
import os
import sys

SRC = "data/4JT5.pdb"
CHAINS = ("A",)
LIG_PDB = "data/PP242_crystal.pdb"
N_HEAVY = 23


def main():
    rec_lines = []
    with open(SRC) as fh:
        for line in fh:
            if line.startswith("ATOM") and line[21] in CHAINS:
                rec_lines.append(line)
    outdir = "data/4JT5"
    os.makedirs(outdir, exist_ok=True)
    with open(f"{outdir}/receptor.pdb", "w") as fh:
        fh.writelines(rec_lines)
    coords = []
    with open(LIG_PDB) as fh:
        for line in fh:
            if line.startswith(("HETATM", "ATOM")):
                coords.append((float(line[30:38]), float(line[38:46]),
                               float(line[46:54])))
    assert len(coords) == N_HEAVY, f"expected {N_HEAVY}, got {len(coords)}"
    cx = sum(c[0] for c in coords) / len(coords)
    cy = sum(c[1] for c in coords) / len(coords)
    cz = sum(c[2] for c in coords) / len(coords)
    with open(f"{outdir}/box_center.txt", "w") as fh:
        fh.write(f"{cx:.3f} {cy:.3f} {cz:.3f}\n")
    print(f"4JT5: receptor atoms: {len(rec_lines)}")
    print(f"4JT5: box center: {cx:.3f} {cy:.3f} {cz:.3f}")


if __name__ == "__main__":
    main()
