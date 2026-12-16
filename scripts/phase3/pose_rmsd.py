#!/usr/bin/env python3
"""Pose-vs-pose RMSD between two docked poses of the SAME ligand.

Both poses come from the same input PDBQT, so heavy-atom order is
identical; plain Kabsch RMSD (heavy atoms, H and Meeko dummy atoms
excluded) plus centroid distance. Symmetry-corrected RMSD via spyrmsd
using the SDF adjacency when the SDF element order matches the PDBQT
order.

Usage:
  python pose_rmsd.py <posesA.pdbqt> <modelA> <posesB.pdbqt> <modelB> <ref.sdf>
Prints plain RMSD, symmetry-corrected RMSD (if available), centroid distance.
"""
import sys

import numpy as np
from rdkit import Chem
from spyrmsd import rmsd as spyrmsd_rmsd

TYPE_TO_ELEMENT = {
    "C": "C", "A": "C", "CG0": "C", "G0": "C", "OA": "O", "OS": "O",
    "N": "N", "NA": "N", "NS": "N", "HD": "H", "H": "H", "F": "F",
    "Cl": "Cl", "Br": "Br", "I": "I", "S": "S", "SA": "S", "P": "P",
    "FE": "Fe", "ZN": "Zn", "MG": "Mg", "CA": "Ca",
}


def read_model_heavy(path, model_idx):
    """Heavy-atom (element, xyz) of MODEL model_idx, dummies excluded."""
    models, cur = [], None
    for line in open(path):
        if line.startswith("MODEL"):
            cur = []
        elif line.startswith("ENDMDL"):
            models.append(cur)
            cur = None
        elif cur is not None and line.startswith(("ATOM", "HETATM")):
            cur.append(line)
    pts, els = [], []
    for line in models[model_idx - 1]:
        ad = line.split()[-1]
        if ad in ("HD", "H", "CG0", "G0"):
            continue
        els.append(TYPE_TO_ELEMENT[ad])
        pts.append([float(line[30:38]), float(line[38:46]),
                    float(line[46:54])])
    return np.array(pts), els


def main():
    path_a, model_a, path_b, model_b, ref_sdf = sys.argv[1:6]
    xyz_a, els_a = read_model_heavy(path_a, int(model_a))
    xyz_b, els_b = read_model_heavy(path_b, int(model_b))
    assert len(xyz_a) == len(xyz_b), \
        f"atom counts differ: {len(xyz_a)} vs {len(xyz_b)}"
    assert els_a == els_b, "element order differs"
    n = len(xyz_a)
    ca = xyz_a - xyz_a.mean(0)
    cb = xyz_b - xyz_b.mean(0)
    h = ca.T @ cb
    u, _, vt = np.linalg.svd(h)
    d = np.sign(np.linalg.det(vt.T @ u.T))
    rot = vt.T @ np.diag([1, 1, d]) @ u.T
    aligned = ca @ rot
    plain = float(np.sqrt(((aligned - cb) ** 2).sum(1).mean()))
    centroid = float(np.linalg.norm(xyz_a.mean(0) - xyz_b.mean(0)))
    ref = Chem.MolFromMolFile(ref_sdf, removeHs=True, sanitize=True)
    sdf_els = [a.GetSymbol() for a in ref.GetAtoms()]
    sym = None
    if sdf_els == els_a and ref.GetNumAtoms() == n:
        adj = np.zeros((n, n), dtype=int)
        for b in ref.GetBonds():
            i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
            adj[i, j] = adj[j, i] = 1
        anum = np.array([a.GetAtomicNum() for a in ref.GetAtoms()])
        sym = float(spyrmsd_rmsd.symmrmsd(xyz_a, xyz_b, anum, anum, adj, adj))
    print(f"heavy atoms: {n}")
    print(f"plain RMSD (Kabsch): {plain:.3f} A")
    if sym is not None:
        print(f"symmetry-corrected RMSD: {sym:.3f} A")
    else:
        print("symmetry-corrected RMSD: n/a (SDF order mismatch)")
    print(f"centroid distance: {centroid:.3f} A")


if __name__ == "__main__":
    main()
