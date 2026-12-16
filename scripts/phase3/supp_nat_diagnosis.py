#!/usr/bin/env python3
"""NAT false-negative diagnosis (analysis only, no docking).

Questions:
  1. Why was NAT (reference activator) classified inhibitor-like in 8DSC?
     - Per-atom NAM distances of the docked top pose: which atoms are close?
  2. Would the TRUE crystal pose also fail the classifier in the 8DSC frame?
     - Align 7ENQ chain A CA onto 8DSC chain A CA, map NAT crystal coords
       into the 8DSC frame, measure min NAT-crystal-to-NAM distance.
  3. Did Vina find the right binding mode for NAT in 8DSC at all?
     - RMSD of the docked top pose vs the crystal pose (same frame).

Run from phase3/ with the venv python.
"""
import json

import numpy as np
from rdkit import Chem
from spyrmsd import rmsd as spyrmsd_rmsd

TYPE_TO_ELEMENT = {
    "C": "C", "A": "C", "CG0": "C", "G0": "C", "OA": "O", "OS": "O",
    "N": "N", "NA": "N", "NS": "N", "HD": "H", "H": "H", "F": "F",
    "Cl": "Cl", "Br": "Br", "I": "I", "S": "S", "SA": "S", "P": "P",
    "FE": "Fe", "ZN": "Zn", "MG": "Mg", "CA": "Ca",
}


def read_ca(pdb_path, chain="A"):
    res = {}
    for line in open(pdb_path):
        if line.startswith("ATOM") and line[21] == chain and line[12:16].strip() == "CA":
            res[int(line[22:26])] = np.array(
                [float(line[30:38]), float(line[38:46]), float(line[46:54])])
    return res


def kabsch(P, Q):
    """Rotation+translation mapping P onto Q (row vectors).

    Returns (R_row, t) with mapped = P @ R_row + t, where R_row = R_col^T
    and R_col = V D U^T from H = Pc^T Qc = U S V^T.
    """
    Pc, Qc = P - P.mean(0), Q - Q.mean(0)
    H = Pc.T @ Qc
    U, _, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    R_col = Vt.T @ np.diag([1, 1, d]) @ U.T
    t = Q.mean(0) - P.mean(0) @ R_col.T
    return R_col.T, t


def read_nam(pdb_path):
    pts = []
    for line in open(pdb_path):
        if line.startswith("HETATM") and line[17:20].strip() == "NCA":
            pts.append([float(line[30:38]), float(line[38:46]),
                        float(line[46:54])])
    return np.array(pts)


def read_pdb_heavy(path, resname):
    atoms = []
    for line in open(path):
        if line.startswith("HETATM") and line[17:20].strip() == resname:
            el = line[76:78].strip() or line[12:16].strip()[0]
            if el == "H":
                continue
            atoms.append((line[12:16].strip(), el,
                          float(line[30:38]), float(line[38:46]),
                          float(line[46:54])))
    return atoms


def read_pose_model1(path):
    """Heavy atoms of MODEL 1, dummies excluded, in file order."""
    lines, cur = [], None
    for line in open(path):
        if line.startswith("MODEL"):
            cur = []
        elif line.startswith("ENDMDL"):
            lines = cur
            break
        elif cur is not None and line.startswith(("ATOM", "HETATM")):
            cur.append(line)
    pts, els, names = [], [], []
    for line in lines:
        ad = line.split()[-1]
        if ad in ("HD", "H", "CG0", "G0"):
            continue
        els.append(TYPE_TO_ELEMENT[ad])
        names.append(line[12:16].strip())
        pts.append([float(line[30:38]), float(line[38:46]),
                    float(line[46:54])])
    return np.array(pts), els, names


def main():
    # 1. align 7ENQ CA onto 8DSC CA
    ca8 = read_ca("data/8DSC/receptor.pdb")
    ca7 = read_ca("data/7ENQ/receptor.pdb")
    common = sorted(set(ca8) & set(ca7))
    P = np.array([ca7[r] for r in common])
    Q = np.array([ca8[r] for r in common])
    R, t = kabsch(P, Q)
    al = P @ R + t
    print(f"common CA residues: {len(common)}, CA RMSD after alignment: "
          f"{float(np.sqrt(((al - Q) ** 2).sum(1).mean())):.3f} A")

    nam = read_nam("data/8DSC/receptor_v3.pdb")
    print(f"NAM atoms in 8DSC v3 receptor: {len(nam)}")

    # 2. NAT crystal pose mapped into the 8DSC frame
    xtal = read_pdb_heavy("data/NAT_crystal.pdb", "J7F")
    xtal_xyz = np.array([[a[2], a[3], a[4]] for a in xtal])
    xtal_mapped = xtal_xyz @ R + t
    d = np.sqrt(((xtal_mapped[:, None, :] - nam[None, :, :]) ** 2).sum(-1))
    print(f"\nNAT crystal pose (7ENQ, mapped to 8DSC frame) -> NAM:")
    print(f"  min distance: {d.min():.2f} A "
          f"(classifier threshold < 4.0 A => "
          f"{'WOULD FAIL' if d.min() < 4.0 else 'passes'})")
    closest = np.unravel_index(np.argmin(d), d.shape)
    print(f"  closest pair: NAT atom {xtal[closest[0]][0]} "
          f"({xtal[closest[0]][1]}) - NAM atom #{closest[1]} "
          f"at {d.min():.2f} A")
    per_atom = d.min(axis=1)
    order = np.argsort(per_atom)
    print("  5 closest NAT crystal atoms to NAM:")
    for i in order[:5]:
        print(f"    {xtal[i][0]} ({xtal[i][1]}): {per_atom[i]:.2f} A")

    # 3. NAT docked top pose (8DSC screen) vs crystal pose
    sdf_mol = Chem.MolFromMolFile("lib/nat.sdf", removeHs=True, sanitize=True)
    xtal_raw = Chem.MolFromPDBFile("data/NAT_crystal.pdb", removeHs=True,
                                   sanitize=False)
    # PDB files carry no bond orders; assign them from the SDF template
    from rdkit.Chem import AllChem
    xtal_mol = AllChem.AssignBondOrdersFromTemplate(sdf_mol, xtal_raw)
    match = xtal_mol.GetSubstructMatch(sdf_mol)
    assert match is not None and len(match) == sdf_mol.GetNumAtoms()
    # match[i] = xtal atom index for sdf atom i
    pose_xyz, pose_els, _ = read_pose_model1(
        "results/screen_8DSC/nat/poses.pdbqt")
    # Meeko reorders atoms when writing PDBQT; recover the PDBQT->SDF
    # permutation by nearest-neighbour matching of lib/nat.pdbqt coords
    # to the SDF conformer coords (identical coordinates, < 0.05 A).
    def pdbqt_to_sdf_perm(pdbqt_path, sdf_mol):
        ppts, pels = [], []
        for line in open(pdbqt_path):
            if line.startswith(("ATOM", "HETATM")):
                ad = line.split()[-1]
                if ad in ("HD", "H", "CG0", "G0"):
                    continue
                pels.append(TYPE_TO_ELEMENT[ad])
                ppts.append([float(line[30:38]), float(line[38:46]),
                             float(line[46:54])])
        ppts = np.array(ppts)
        conf = sdf_mol.GetConformer()
        sxyz = np.array([list(conf.GetAtomPosition(i))
                         for i in range(sdf_mol.GetNumAtoms())])
        sels = [a.GetSymbol() for a in sdf_mol.GetAtoms()]
        perm = []
        for el, xyz in zip(pels, ppts):
            d = np.sqrt(((sxyz - xyz) ** 2).sum(1))
            same = np.array([s == el for s in sels])
            d = np.where(same, d, np.inf)
            j = int(np.argmin(d))
            assert d[j] < 0.05, "PDBQT/SDF coordinate mismatch"
            perm.append(j)
        assert sorted(perm) == list(range(len(perm))), "not a permutation"
        return perm

    perm = pdbqt_to_sdf_perm("lib/nat.pdbqt", sdf_mol)
    # pose_xyz[k] is PDBQT atom k = SDF atom perm[k]; invert to SDF order
    pose_sdf_order = np.empty_like(pose_xyz)
    for k, j in enumerate(perm):
        pose_sdf_order[j] = pose_xyz[k]
    sdf_els = [a.GetSymbol() for a in sdf_mol.GetAtoms()]
    assert len(pose_sdf_order) == len(xtal_mapped) == sdf_mol.GetNumAtoms()
    # reorder crystal coords into SDF order
    xtal_sdf_order = np.array([xtal_mapped[match[i]]
                               for i in range(len(match))])
    ca_ = pose_sdf_order - pose_sdf_order.mean(0)
    cb_ = xtal_sdf_order - xtal_sdf_order.mean(0)
    H = ca_.T @ cb_
    U, _, Vt = np.linalg.svd(H)
    dd = np.sign(np.linalg.det(Vt.T @ U.T))
    rot_col = Vt.T @ np.diag([1, 1, dd]) @ U.T
    aligned = ca_ @ rot_col.T
    plain = float(np.sqrt(((aligned - cb_) ** 2).sum(1).mean()))
    adj = np.zeros((len(sdf_els), len(sdf_els)), dtype=int)
    for b in sdf_mol.GetBonds():
        i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        adj[i, j] = adj[j, i] = 1
    anum = np.array([a.GetAtomicNum() for a in sdf_mol.GetAtoms()])
    sym = float(spyrmsd_rmsd.symmrmsd(xtal_sdf_order, pose_sdf_order, anum, anum,
                                      adj, adj))
    print(f"\nNAT docked top pose (8DSC) vs crystal pose (mapped):")
    print(f"  plain RMSD: {plain:.3f} A | symmetry-corrected RMSD: {sym:.3f} A")
    plain_unal = float(np.sqrt(((pose_sdf_order - xtal_sdf_order) ** 2).sum(1).mean()))
    print(f"  plain RMSD (receptor frame, no alignment): {plain_unal:.3f} A")
    print(f"  centroid distance: "
          f"{float(np.linalg.norm(pose_sdf_order.mean(0) - xtal_sdf_order.mean(0))):.3f} A")

    # 4. per-atom NAM distances for the docked top pose (SDF order)
    d2 = np.sqrt(((pose_sdf_order[:, None, :] - nam[None, :, :]) ** 2).sum(-1))
    per2 = d2.min(axis=1)
    print(f"\nNAT docked top pose -> NAM: min {per2.min():.2f} A")
    print("  5 closest NAT atoms to NAM:")
    for i in np.argsort(per2)[:5]:
        print(f"    atom #{i} ({sdf_els[i]}): {per2[i]:.2f} A")
    print(f"  atoms within 4.0 A of NAM: {(per2 < 4.0).sum()} of {len(per2)}")
    # which atoms are they (by SDF index -> approximate moiety)
    print("  SDF atom indices within 4 A:", np.where(per2 < 4.0)[0].tolist())

    # 5. control: NP-A1-R docked top pose per-atom NAM distances
    sdf_r = Chem.MolFromMolFile("lib/np-a1-r.sdf", removeHs=True, sanitize=True)
    pose_r, els_r, _ = read_pose_model1(
        "results/screen_8DSC/np-a1-r/poses.pdbqt")
    # per-atom min distances are order-independent; no SDF-order assertion
    # needed here (Meeko reorders PDBQT atoms vs SDF order)
    d3 = np.sqrt(((pose_r[:, None, :] - nam[None, :, :]) ** 2).sum(-1))
    per3 = d3.min(axis=1)
    print(f"\nNP-A1-R docked top pose -> NAM: min {per3.min():.2f} A; "
          f"atoms within 4.0 A: {(per3 < 4.0).sum()} of {len(per3)}")

    # 6. NAT contact profile vs NP-A1-R (from contacts.json)
    contacts = json.load(open("results/screen_8DSC/contacts.json"))
    by_slug = {c["slug"]: c for c in contacts}
    print("\nContact profiles (top pose, 8DSC):")
    for slug in ("nat", "np-a1-r"):
        c = by_slug[slug]
        print(f"  {slug}: NAM {c['nam_min_dist']} A, "
              f"contacts {c['contacts']}, class {c['classification']}")


if __name__ == "__main__":
    main()
