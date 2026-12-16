#!/usr/bin/env python3
"""Compute RMSD of each docked pose vs the crystal ligand (PDB 1HVR, XK263).

Why not a naive coordinate RMSD: Meeko reorders atoms when writing PDBQT, so
the docked pose atom order differs from the crystal PDB order. Solution:
  1. The input ligand PDBQT was built from the crystal conformation, so its
     coordinates match the crystal coordinates atom-for-atom. Match input
     PDBQT heavy atoms to crystal heavy atoms by nearest neighbour (same
     element) to recover the permutation; verify the match is ~exact.
  2. Reorder each docked pose's coordinates into crystal order with it.
  3. Report plain RMSD and symmetry-corrected RMSD (spyrmsd.symmrmsd, which
     handles the symmetric phenyl/naphthyl rings).

AutoDock atom types in the PDBQT last column are NOT elements (e.g. 'A' is
aromatic carbon, 'CG0'/'G0' are carbons) -> map them to elements first.
"""
import numpy as np
from rdkit import Chem
from spyrmsd import rmsd as spyrmsd_rmsd

TYPE_TO_ELEMENT = {
    "C": "C", "A": "C", "CG0": "C", "G0": "C", "OA": "O", "OS": "O",
    "N": "N", "NA": "N", "NS": "N", "HD": "H", "H": "H", "F": "F",
    "Cl": "Cl", "Br": "Br", "I": "I", "S": "S", "SA": "S", "P": "P",
    "FE": "Fe", "ZN": "Zn", "MG": "Mg", "CA": "Ca",
}
ELEMENT_TO_Z = {"H": 1, "C": 6, "N": 7, "O": 8, "F": 9, "P": 15,
                "S": 16, "Cl": 17, "Br": 35, "I": 53, "Fe": 26,
                "Zn": 30, "Mg": 12, "Ca": 20}


def parse_pdbqt_atoms(path):
    """Return list of (element, x, y, z) for all atoms in a PDBQT file.

    Meeko breaks one ring bond in the 7-membered diazepinone ring: the two
    flanking carbons get types CG0/G0 and two dummy atoms (also CG0/G0) are
    added on top of them. Dummies are handled by callers via deduplication.
    """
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


def parse_pdb_heavy(path, resname=None):
    """Return list of (element, x, y, z) for heavy atoms in a PDB file."""
    atoms = []
    with open(path) as fh:
        for line in fh:
            if line.startswith("HETATM") or line.startswith("ATOM"):
                if resname and line[17:20].strip() != resname:
                    continue
                element = line[76:78].strip() or line[12:16].strip()[0]
                if element == "H":
                    continue
                atoms.append((element, float(line[30:38]),
                              float(line[38:46]), float(line[46:54])))
    return atoms


# --- 1. recover permutation: input PDBQT heavy atoms -> crystal heavy atoms ---
# The input PDBQT was built from the crystal conformation, so real atoms match
# crystal coordinates exactly. Two dummy atoms sit exactly on top of the two
# ring-bond carbons (crystal idx 5 and 7); keep the FIRST PDBQT atom for each
# crystal index and drop the duplicate dummies (identical coordinates anyway).
pdbqt_all = parse_pdbqt_atoms("data/ligand.pdbqt")
pdbqt_heavy_idx = [i for i, a in enumerate(pdbqt_all) if a[0] != "H"]
crystal_atoms = parse_pdb_heavy("data/ligand.pdb", resname="XK2")
print(f"input PDBQT atoms: {len(pdbqt_all)} ({len(pdbqt_heavy_idx)} heavy), "
      f"crystal heavy atoms: {len(crystal_atoms)}")
assert len(crystal_atoms) == 46

crystal_xyz = np.array([[a[1], a[2], a[3]] for a in crystal_atoms])
crystal_elems = [a[0] for a in crystal_atoms]
kept_pdbqt_idx = []   # PDBQT heavy-atom indices to keep (46), in PDBQT order
perm = []             # for each kept PDBQT atom, its crystal index
max_match_dist = 0.0
for pdbqt_idx in pdbqt_heavy_idx:
    element, x, y, z = pdbqt_all[pdbqt_idx]
    d = np.sqrt(((crystal_xyz - np.array([x, y, z])) ** 2).sum(axis=1))
    same_elem = np.array([e == element for e in crystal_elems])
    d = np.where(same_elem, d, np.inf)
    j = int(np.argmin(d))
    max_match_dist = max(max_match_dist, float(d[j]))
    if j in perm:
        continue  # duplicate dummy atom sitting on a real atom -> drop
    kept_pdbqt_idx.append(pdbqt_idx)
    perm.append(j)
assert len(perm) == 46 and len(set(perm)) == 46, "permutation is not a bijection!"
print(f"permutation recovered (kept {len(kept_pdbqt_idx)} of {len(pdbqt_heavy_idx)} "
      f"heavy PDBQT atoms); worst match distance: {max_match_dist:.4f} A")
assert max_match_dist < 0.05, "input PDBQT does not match crystal coordinates!"

# --- 2. reference mol (SDF order == crystal PDB order) for adjacency/symmetry ---
ref_mol = Chem.MolFromMolFile("data/ligand.sdf", removeHs=True, sanitize=True)
assert ref_mol.GetNumAtoms() == 46
adj = np.zeros((46, 46), dtype=int)
for b in ref_mol.GetBonds():
    i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
    adj[i, j] = adj[j, i] = 1
atomic_nums = np.array([a.GetAtomicNum() for a in ref_mol.GetAtoms()])

# --- 3. split docked poses, reorder coords to crystal order, compute RMSDs ---
poses = []
current = []
with open("results/poses.pdbqt") as fh:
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
    # Vina preserves the input PDBQT atom order, so select the same kept
    # indices as in the input file (drops the 2 polar H and 2 dummy atoms).
    pose_all = []
    for line in pose_lines:
        ad_type = line.split()[-1]
        element = TYPE_TO_ELEMENT[ad_type]
        pose_all.append((element, float(line[30:38]),
                         float(line[38:46]), float(line[46:54])))
    assert len(pose_all) == len(pdbqt_all), \
        f"pose {i}: {len(pose_all)} atoms, expected {len(pdbqt_all)}"
    pose_atoms = [pose_all[k] for k in kept_pdbqt_idx]
    assert len(pose_atoms) == 46
    # reorder PDBQT order -> crystal order
    docked_xyz = np.zeros((46, 3))
    for pdbqt_idx, crystal_idx in enumerate(perm):
        docked_xyz[crystal_idx] = pose_atoms[pdbqt_idx][1:]
    plain = float(np.sqrt(((docked_xyz - crystal_xyz) ** 2).sum(axis=1).mean()))
    sym = float(spyrmsd_rmsd.symmrmsd(
        crystal_xyz, docked_xyz, atomic_nums, atomic_nums, adj, adj))
    results.append((i, plain, sym))
    print(f"pose {i}: plain RMSD = {plain:.3f} A | symmetry-corrected RMSD = {sym:.3f} A")

best = min(results, key=lambda t: t[2])
print(f"\nbest pose by symmetry-corrected RMSD: pose {best[0]} ({best[2]:.3f} A)")
print(f"top-ranked pose (pose 1) symmetry-corrected RMSD: {results[0][2]:.3f} A")
print("PASS" if results[0][2] <= 2.0 else "FAIL",
      "(criterion: top pose symmetry-corrected RMSD <= 2.0 A)")
