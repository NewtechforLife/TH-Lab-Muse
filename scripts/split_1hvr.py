#!/usr/bin/env python3
"""Split PDB 1HVR into receptor (ATOM records only) and ligand (XK2 HETATM).

Also computes the centroid of the crystal ligand heavy atoms -> docking box center.
Outputs:
  data/receptor.pdb   - protein ATOM records (waters and CSO removed)
  data/ligand.pdb     - XK2 ligand HETATM records
  data/box_center.txt - centroid x y z of crystal ligand
"""
import sys

SRC = "data/1HVR.pdb"
REC = "data/receptor.pdb"
LIG = "data/ligand.pdb"
BOX = "data/box_center.txt"

rec_lines, lig_lines = [], []
coords = []
with open(SRC) as fh:
    for line in fh:
        recname = line[0:6].strip()
        if recname == "ATOM":
            rec_lines.append(line)
        elif recname == "HETATM":
            resname = line[17:20].strip()
            if resname == "XK2":
                lig_lines.append(line)
                coords.append((float(line[30:38]), float(line[38:46]), float(line[46:54])))
            # CSO (modified Cys) and waters are dropped

with open(REC, "w") as fh:
    fh.writelines(rec_lines)
with open(LIG, "w") as fh:
    fh.writelines(lig_lines)

n = len(coords)
cx = sum(c[0] for c in coords) / n
cy = sum(c[1] for c in coords) / n
cz = sum(c[2] for c in coords) / n
with open(BOX, "w") as fh:
    fh.write(f"{cx:.3f} {cy:.3f} {cz:.3f}\n")

print(f"receptor atoms: {len(rec_lines)}")
print(f"ligand heavy atoms: {n}")
print(f"box center: {cx:.3f} {cy:.3f} {cz:.3f}")
