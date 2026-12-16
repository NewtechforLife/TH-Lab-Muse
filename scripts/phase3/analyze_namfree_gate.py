#!/usr/bin/env python3
"""Gate analysis for NAM-free (8DSC_nofnam) receptor docking.

For each gate compound's 9 poses, compute vs the REFERENCE NAM position
(8DSC NCA A1001, data/NAM.pdb -- NAM itself is absent from the receptor):
  - min heavy-atom distance to any NAM atom
  - overlap counts: ligand heavy atoms within 1.5 / 2.0 / 3.0 A of any NAM atom
  - centroid distance to the NAM centroid
  - key-residue contacts (chain A Tyr188, His191, Asp219, Val242, Ser275,
    Ile309, Lys189) -- min distance, 4.5 A contact
  - crystal-site coverage (activators only): fraction of docked atoms within
    2.0 A of any crystal-pose atom (NP-A1-R: 8DSC frame directly; NAT: 7ENQ
    crystal mapped onto 8DSC via CA Kabsch).

Gate criterion (decided in advance):
  - inhibitors (FK866, KPT-9274, OT-82, GNE-618): top pose must OVERLAP the
    NAM position -- min distance <= 2.0 A (occupying NAM's space).
  - activators (NP-A1-R, NAT): top pose must NOT overlap -- min distance
    >= 2.5 A (rear channel, adjacent at most).
If either fails, the discriminator fails: report and stop, do not screen.

Usage (run from phase3/):
  python scripts/analyze_namfree_gate.py
Writes results/namfree/gate_analysis.json and prints the table.
"""
import json
import os

import numpy as np

KEY_RESIDUES = {"TYR188": "Tyr188", "HIS191": "His191", "ASP219": "Asp219",
                "VAL242": "Val242", "SER275": "Ser275", "ILE309": "Ile309",
                "LYS189": "Lys189"}

GATE = {
    "np-a1-r": "activator",
    "nat": "activator",
    "fk866": "inhibitor",
    "kpt-9274": "inhibitor",
    "ot-82": "inhibitor",
    "gne-618": "inhibitor",
}

TYPE_TO_ELEMENT = {
    "C": "C", "A": "C", "CG0": "C", "G0": "C", "OA": "O", "OS": "O",
    "N": "N", "NA": "N", "NS": "N", "HD": "H", "H": "H", "F": "F",
    "Cl": "Cl", "Br": "Br", "I": "I", "S": "S", "SA": "S", "P": "P",
}


def read_poses(path):
    """All poses (MODEL blocks) as heavy-atom coordinate arrays."""
    poses, cur, in_model = [], None, False
    for line in open(path):
        if line.startswith("MODEL"):
            in_model, cur = True, []
        elif line.startswith("ENDMDL"):
            if in_model:
                poses.append(np.array(cur))
            in_model = False
        elif in_model and line.startswith(("ATOM", "HETATM")):
            ad = line.split()[-1]
            if ad in ("HD", "H", "CG0", "G0"):
                continue
            cur.append([float(line[30:38]), float(line[38:46]),
                        float(line[46:54])])
    return poses


def read_nam(path):
    pts = []
    for line in open(path):
        if line.startswith("HETATM") and line[17:20].strip() == "NCA":
            pts.append([float(line[30:38]), float(line[38:46]),
                        float(line[46:54])])
    return np.array(pts)


def read_residue_atoms(pdb_path, chain="A"):
    res = {}
    for line in open(pdb_path):
        if not line.startswith("ATOM") or line[21] != chain:
            continue
        key = f"{line[17:20].strip()}{int(line[22:26])}"
        if key not in KEY_RESIDUES:
            continue
        el = line[76:78].strip() or line[12:16].strip()[0]
        if el == "H":
            continue
        res.setdefault(key, []).append(
            [float(line[30:38]), float(line[38:46]), float(line[46:54])])
    return {k: np.array(v) for k, v in res.items()}


def read_ca(pdb_path, chain="A"):
    res = {}
    for line in open(pdb_path):
        if line.startswith("ATOM") and line[21] == chain \
                and line[12:16].strip() == "CA":
            res[int(line[22:26])] = np.array(
                [float(line[30:38]), float(line[38:46]), float(line[46:54])])
    return res


def kabsch(P, Q):
    Pc, Qc = P - P.mean(0), Q - Q.mean(0)
    H = Pc.T @ Qc
    U, _, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    R_col = Vt.T @ np.diag([1, 1, d]) @ U.T
    t = Q.mean(0) - P.mean(0) @ R_col.T
    return R_col.T, t


def read_pdb_heavy(path, resname):
    atoms = []
    for line in open(path):
        if line.startswith("HETATM") and line[17:20].strip() == resname:
            el = line[76:78].strip() or line[12:16].strip()[0]
            if el == "H":
                continue
            atoms.append([float(line[30:38]), float(line[38:46]),
                          float(line[46:54])])
    return np.array(atoms)


def min_dist(a, b):
    return float(np.sqrt(((a[:, None, :] - b[None, :, :]) ** 2).sum(-1)).min())


def main():
    nam = read_nam("data/NAM.pdb")
    nam_cen = nam.mean(0)
    res_atoms = read_residue_atoms("data/8DSC_nofnam/receptor_nofnam.pdb")
    # crystal poses for coverage check
    xtal = {}
    xtal["np-a1-r"] = read_pdb_heavy("data/NP_A1_R_crystal.pdb", "TIE")
    ca8 = read_ca("data/8DSC/receptor.pdb")
    ca7 = read_ca("data/7ENQ/receptor.pdb")
    common = sorted(set(ca8) & set(ca7))
    P = np.array([ca7[r] for r in common])
    Q = np.array([ca8[r] for r in common])
    R, t = kabsch(P, Q)
    nat_xtal = read_pdb_heavy("data/NAT_crystal.pdb", "J7F")
    xtal["nat"] = nat_xtal @ R + t
    print(f"7ENQ->8DSC CA alignment: {len(common)} common CA, "
          f"RMSD {float(np.sqrt((((P @ R + t) - Q) ** 2).sum(1).mean())):.3f} A")

    results = []
    for slug, role in GATE.items():
        out_dir = f"results/namfree/gate/{slug}"
        with open(os.path.join(out_dir, "energies.json")) as fh:
            energies = json.load(fh)
        poses = read_poses(os.path.join(out_dir, "poses.pdbqt"))
        assert len(poses) == len(energies), f"{slug}: pose/energy mismatch"
        pose_rows = []
        for i, (pose, e) in enumerate(zip(poses, energies)):
            d = np.sqrt(((pose[:, None, :] - nam[None, :, :]) ** 2).sum(-1))
            per_atom = d.min(axis=1)
            contacts = {}
            for key, label in KEY_RESIDUES.items():
                if key in res_atoms:
                    contacts[label] = round(min_dist(pose, res_atoms[key]), 2)
            contacted = [k for k, v in contacts.items() if v <= 4.5]
            row = {
                "pose": i + 1,
                "affinity": e["affinity"],
                "nam_min_dist": round(float(per_atom.min()), 2),
                "overlap_1.5A": int((per_atom < 1.5).sum()),
                "overlap_2.0A": int((per_atom < 2.0).sum()),
                "overlap_3.0A": int((per_atom < 3.0).sum()),
                "nam_centroid_dist": round(
                    float(np.linalg.norm(pose.mean(0) - nam_cen)), 2),
                "contacts": contacts,
                "contacted_residues": contacted,
            }
            if slug in xtal:
                dc = np.sqrt(
                    ((pose[:, None, :] - xtal[slug][None, :, :]) ** 2).sum(-1))
                row["crystal_coverage_2.0A"] = round(
                    float((dc.min(axis=1) < 2.0).mean()), 2)
                row["crystal_centroid_dist"] = round(
                    float(np.linalg.norm(
                        pose.mean(0) - xtal[slug].mean(0))), 2)
            pose_rows.append(row)
        top = pose_rows[0]
        # gate verdict for the top pose
        if role == "inhibitor":
            gate_ok = top["nam_min_dist"] <= 2.0
        else:
            gate_ok = top["nam_min_dist"] >= 2.5
        results.append({"slug": slug, "role": role, "gate_ok": gate_ok,
                        "top_pose": top, "poses": pose_rows})
        print(f"{slug:10s} ({role:9s}) top {top['affinity']:7.2f} | "
              f"NAM min {top['nam_min_dist']:5.2f} A | overlap "
              f"1.5A:{top['overlap_1.5A']} 2.0A:{top['overlap_2.0A']} "
              f"3.0A:{top['overlap_3.0A']} | cen {top['nam_centroid_dist']:5.2f} A | "
              f"contacts {top['contacted_residues']} | "
              f"GATE {'PASS' if gate_ok else 'FAIL'}")

    os.makedirs("results/namfree", exist_ok=True)
    with open("results/namfree/gate_analysis.json", "w") as fh:
        json.dump(results, fh, indent=2)
    n_pass = sum(1 for r in results if r["gate_ok"])
    print(f"\nGATE: {n_pass}/6 pass")
    if n_pass == 6:
        print("GATE PASSED -- hypothesis holds, screening may proceed.")
    else:
        print("GATE FAILED -- discriminator does not separate activators "
              "from inhibitors. STOP, do not screen.")


if __name__ == "__main__":
    main()
