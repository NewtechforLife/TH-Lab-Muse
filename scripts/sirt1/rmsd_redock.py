#!/usr/bin/env python3
"""Generic redock RMSD check (phase 3 gate verification).

Recomputes per-pose plain + symmetry-corrected RMSD of saved docked poses
vs the crystal ligand, WITHOUT re-running docking.

Method (same as phase 1 rmsd_poses.py):
  1. Input PDBQT was built from the crystal conformation, so its heavy-atom
     coordinates match crystal coordinates atom-for-atom. Recover the
     PDBQT->crystal permutation by nearest-neighbour matching (same element),
     dropping duplicate dummy atoms if any.
  2. Reference SDF gives adjacency/atomic numbers for spyrmsd symmetry
     correction. Verifies SDF conformer coordinates match crystal order
     (max dist < 0.05 A); if the SDF has no conformer, falls back to
     checking the element sequence matches crystal order.
  3. Splits docked poses, reorders to crystal order, reports RMSDs and the
     relaxed-gate check: a pose within top 3 with symm RMSD <= 2.0 A.

Usage:
  python rmsd_redock.py <input.pdbqt> <crystal.pdb> <RESNAME> <ref.sdf> <poses.pdbqt>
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


def parse_pdbqt_atoms(path):
    atoms = []
    with open(path) as fh:
        for line in fh:
            if line.startswith(("ATOM", "HETATM")):
                ad_type = line.split()[-1]
                element = TYPE_TO_ELEMENT.get(ad_type)
                assert element is not None, f"unknown AutoDock type {ad_type}"
                atoms.append((element, float(line[30:38]),
                              float(line[38:46]), float(line[46:54])))
    return atoms


def parse_pdb_heavy(path, resname):
    atoms = []
    with open(path) as fh:
        for line in fh:
            if line.startswith("HETATM") or line.startswith("ATOM"):
                if line[17:20].strip() != resname:
                    continue
                element = (line[76:78].strip() or line[12:16].strip()[0]).title()
                if element == "H":
                    continue
                atoms.append((element, float(line[30:38]),
                              float(line[38:46]), float(line[46:54])))
    return atoms


def main():
    input_pdbqt, crystal_pdb, resname, ref_sdf, poses_path = sys.argv[1:6]

    pdbqt_all = parse_pdbqt_atoms(input_pdbqt)
    pdbqt_heavy_idx = [i for i, a in enumerate(pdbqt_all) if a[0] != "H"]
    crystal_atoms = parse_pdb_heavy(crystal_pdb, resname)
    n = len(crystal_atoms)
    print(f"input PDBQT atoms: {len(pdbqt_all)} ({len(pdbqt_heavy_idx)} heavy), "
          f"crystal heavy atoms: {n}")

    crystal_xyz = np.array([[a[1], a[2], a[3]] for a in crystal_atoms])
    crystal_elems = [a[0] for a in crystal_atoms]
    kept_pdbqt_idx = []
    perm = []
    max_match_dist = 0.0
    for pdbqt_idx in pdbqt_heavy_idx:
        element, x, y, z = pdbqt_all[pdbqt_idx]
        d = np.sqrt(((crystal_xyz - np.array([x, y, z])) ** 2).sum(axis=1))
        same_elem = np.array([e == element for e in crystal_elems])
        d = np.where(same_elem, d, np.inf)
        j = int(np.argmin(d))
        max_match_dist = max(max_match_dist, float(d[j]))
        if j in perm:
            continue  # duplicate dummy atom -> drop
        kept_pdbqt_idx.append(pdbqt_idx)
        perm.append(j)
    assert len(perm) == n and len(set(perm)) == n, "permutation is not a bijection!"
    print(f"permutation recovered (kept {len(kept_pdbqt_idx)} of "
          f"{len(pdbqt_heavy_idx)} heavy PDBQT atoms); "
          f"worst match distance: {max_match_dist:.4f} A")
    assert max_match_dist < 0.05, "input PDBQT does not match crystal coordinates!"

    ref_mol = Chem.MolFromMolFile(ref_sdf, removeHs=True, sanitize=True)
    assert ref_mol.GetNumAtoms() == n, \
        f"SDF atoms {ref_mol.GetNumAtoms()} != crystal heavy {n}"
    sdf_elems = [a.GetSymbol() for a in ref_mol.GetAtoms()]
    assert sdf_elems == crystal_elems, \
        "SDF element order != crystal PDB order; adjacency would be wrong"
    conf = ref_mol.GetConformer()
    if conf.Is3D():
        sdf_xyz = np.array([list(conf.GetAtomPosition(i)) for i in range(n)])
        d = np.sqrt(((sdf_xyz - crystal_xyz) ** 2).sum(axis=1)).max()
        print(f"SDF conformer vs crystal max distance: {d:.4f} A")
        assert d < 0.05, "SDF conformer does not match crystal coordinates!"
    else:
        print("SDF has no 3D conformer; element-order check passed only")

    adj = np.zeros((n, n), dtype=int)
    for b in ref_mol.GetBonds():
        i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        adj[i, j] = adj[j, i] = 1
    atomic_nums = np.array([a.GetAtomicNum() for a in ref_mol.GetAtoms()])

    poses = []
    current = []
    with open(poses_path) as fh:
        for line in fh:
            if line.startswith("MODEL"):
                current = []
            elif line.startswith("ENDMDL"):
                poses.append(current)
            elif line.startswith(("ATOM", "HETATM")):
                current.append(line)
    print(f"found {len(poses)} poses")

    results = []
    for i, pose_lines in enumerate(poses, start=1):
        pose_all = []
        for line in pose_lines:
            ad_type = line.split()[-1]
            element = TYPE_TO_ELEMENT[ad_type]
            pose_all.append((element, float(line[30:38]),
                             float(line[38:46]), float(line[46:54])))
        assert len(pose_all) == len(pdbqt_all), \
            f"pose {i}: {len(pose_all)} atoms, expected {len(pdbqt_all)}"
        pose_atoms = [pose_all[k] for k in kept_pdbqt_idx]
        assert len(pose_atoms) == n
        docked_xyz = np.zeros((n, 3))
        for pdbqt_idx, crystal_idx in enumerate(perm):
            docked_xyz[crystal_idx] = pose_atoms[pdbqt_idx][1:]
        plain = float(np.sqrt(((docked_xyz - crystal_xyz) ** 2).sum(axis=1).mean()))
        sym = float(spyrmsd_rmsd.symmrmsd(
            crystal_xyz, docked_xyz, atomic_nums, atomic_nums, adj, adj))
        results.append((i, plain, sym))
        print(f"pose {i}: plain RMSD = {plain:.3f} A | "
              f"symmetry-corrected RMSD = {sym:.3f} A")

    top3 = [r for r in results[:3]]
    best_in_top3 = min(top3, key=lambda t: t[2])
    print(f"\nbest in top 3: pose {best_in_top3[0]} ({best_in_top3[2]:.3f} A)")
    print(f"top-ranked pose (pose 1) symmetry-corrected RMSD: {results[0][2]:.3f} A")
    relaxed_pass = best_in_top3[2] <= 2.0
    print("RELAXED GATE:", "PASS" if relaxed_pass else "FAIL",
          "(criterion: a pose in top 3 with symmetry-corrected RMSD <= 2.0 A)")
    print("STRICT GATE:", "PASS" if results[0][2] <= 2.0 else "FAIL",
          "(criterion: top pose symmetry-corrected RMSD <= 2.0 A)")


if __name__ == "__main__":
    main()
