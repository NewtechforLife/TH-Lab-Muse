#!/usr/bin/env python3
"""Split PDB 8DSC / 7ENQ into receptor (ATOM records, chains A+B dimer)
and box center from the crystal activator ligand.

8DSC: NP-A1-R = TIE A1003 (34 heavy atoms). NAM (NCA) is dropped, as in
phases 1-2 (ATOM-only receptor). NCA centroid is 14.6 A from TIE centroid
(min atom-atom distance 5.6 A); the gate redocking will show whether
dropping NAM is acceptable. If the gate fails, retry with NAM kept.
7ENQ: NAT = J7F A501 (22 heavy atoms). Chains A+B form one dimer; C+D are
the second dimer in the asymmetric unit and are dropped.

Outputs (per-target subdir):
  data/<target>/receptor.pdb, data/<target>/box_center.txt
"""
import sys

JOBS = {
    "8DSC": ("data/8DSC.pdb", ("A", "B")),
    "7ENQ": ("data/7ENQ.pdb", ("A", "B")),
}
LIG = {
    "8DSC": ("data/NP_A1_R_crystal.pdb", 34),
    "7ENQ": ("data/NAT_crystal.pdb", 22),
}


def main():
    target = sys.argv[1]
    src, chains = JOBS[target]
    lig_pdb, n_heavy = LIG[target]
    rec_lines = []
    with open(src) as fh:
        for line in fh:
            if line.startswith("ATOM") and line[21] in chains:
                rec_lines.append(line)
    outdir = f"data/{target}"
    import os
    os.makedirs(outdir, exist_ok=True)
    with open(f"{outdir}/receptor.pdb", "w") as fh:
        fh.writelines(rec_lines)
    coords = []
    with open(lig_pdb) as fh:
        for line in fh:
            if line.startswith(("HETATM", "ATOM")):
                coords.append((float(line[30:38]), float(line[38:46]),
                               float(line[46:54])))
    assert len(coords) == n_heavy, f"expected {n_heavy}, got {len(coords)}"
    cx = sum(c[0] for c in coords) / len(coords)
    cy = sum(c[1] for c in coords) / len(coords)
    cz = sum(c[2] for c in coords) / len(coords)
    with open(f"{outdir}/box_center.txt", "w") as fh:
        fh.write(f"{cx:.3f} {cy:.3f} {cz:.3f}\n")
    print(f"{target}: receptor atoms: {len(rec_lines)}")
    print(f"{target}: box center: {cx:.3f} {cy:.3f} {cz:.3f}")


if __name__ == "__main__":
    main()
