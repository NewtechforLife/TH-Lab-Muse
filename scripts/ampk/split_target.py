#!/usr/bin/env python3
"""Split PDB 4CFE into receptor (chains A+B ATOM records) and box center
from the crystal activator 991 (resname 992, chain A resseq 1553,
31 heavy atoms).

Rationale (recorded 2026-12-11):
  - 4CFE = full-length human AMPK alpha2/beta1/gamma1 + compound 991,
    X-ray, 3.02 A (Xiao et al., Nat Commun 2013). Best-resolution
    AMPK activator co-crystal (4CFF/A-769662 is 3.92 A).
  - The activator site sits at the kinase-domain/CBM interface: it
    contacts chain A (alpha2 kinase domain, min 2.45 A) and chain B
    (beta1 CBM, min 3.41 A). Chain E (gamma1) is 42 A away; chains
    C/D/F are the second heterotrimer in the ASU (>34 A away).
    Receptor = chains A+B only.
  - Staurosporine (STU, chain A, ATP site) is a HETATM 15.0 A from the
    991 centroid and is dropped by the ATOM-only split, as intended.
  - Compound 991: C24H18ClN3O3, MW 431.9, 31 heavy atoms.
    PubChem CID 45256693 (verified 2026-12-11).

Outputs (run from ampk/):
  data/4CFE/receptor.pdb, data/4CFE/box_center.txt
  (Gate redock NOT run — 2nd target: structure prep only.)
"""
import os

SRC = "data/4CFE.pdb"
CHAINS = ("A", "B")
LIG_PDB = "data/C991_crystal.pdb"
N_HEAVY = 31


def main():
    rec_lines = []
    with open(SRC) as fh:
        for line in fh:
            if line.startswith("ATOM") and line[21] in CHAINS:
                rec_lines.append(line)
    outdir = "data/4CFE"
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
    print(f"4CFE: receptor atoms: {len(rec_lines)}")
    print(f"4CFE: box center: {cx:.3f} {cy:.3f} {cz:.3f}")


if __name__ == "__main__":
    main()
