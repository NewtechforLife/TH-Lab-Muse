#!/usr/bin/env python3
"""Split PDB 2GVJ into receptor (ATOM records, chains A+B dimer) and ligand
(DGB = FK866, chain A residue 502).

Receptor: ATOM records only (waters, MSE selenomethionines, DGB dropped).
MSE 368/372 are >=14 A from the pocket centre, outside the 20 A box, so
dropping them is safe. FK866 binds in a tunnel at the dimer interface, so
both chains are kept.
Outputs:
  data/receptor.pdb   - protein ATOM records
  data/ligand.pdb     - DGB A502 HETATM records
  data/box_center.txt - centroid x y z of DGB A502 heavy atoms
"""
SRC = "data/2GVJ.pdb"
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
            chain = line[21]
            resseq = int(line[22:26])
            if resname == "DGB" and chain == "A" and resseq == 502:
                lig_lines.append(line)
                coords.append((float(line[30:38]), float(line[38:46]), float(line[46:54])))
            # waters, MSE, DGB B501 are dropped

with open(REC, "w") as fh:
    fh.writelines(rec_lines)
with open(LIG, "w") as fh:
    fh.writelines(lig_lines)

n = len(coords)
assert n == 29, f"expected 29 heavy atoms for FK866, got {n}"
cx = sum(c[0] for c in coords) / n
cy = sum(c[1] for c in coords) / n
cz = sum(c[2] for c in coords) / n
with open(BOX, "w") as fh:
    fh.write(f"{cx:.3f} {cy:.3f} {cz:.3f}\n")

print(f"receptor atoms: {len(rec_lines)}")
print(f"ligand heavy atoms: {n}")
print(f"box center: {cx:.3f} {cy:.3f} {cz:.3f}")
