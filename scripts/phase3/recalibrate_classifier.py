#!/usr/bin/env python3
"""Recalibrate the Phase 3 NAMPT rear-channel classifier (analysis only).

Old rule (analyze_contacts.py): inhibitor-like iff min distance to NAM < 4.0 A.
Flaw (confirmed 2026-12-11): NAT's true crystal pose is 2.75 A from NAM, so
even a perfect activator pose fails. NAT's contact is a single peripheral O
atom brushing NAM, not pocket occupancy.

Candidate new rule: inhibitor-like iff NAM overlap count >= N, where the
overlap count is the number of ligand heavy atoms within 4.0 A of any NAM
atom (volume overlap = real nucleobase-pocket occupancy). A single atom
within 4 A is peripheral contact, not occupancy.

Ground truth the rule must satisfy (no new docking; saved poses only):
  - NAT crystal pose (7ENQ J7F, Kabsch-mapped to 8DSC frame): activator-candidate.
  - NP-A1-R crystal pose (8DSC TIE, already in 8DSC frame): activator-candidate.
  - Known NAMPT inhibitors KPT-9274, OT-82, GNE-618, atorvastatin (docked
    top poses): inhibitor-like.

Also reports Phe193/Tyr18 min distances (the nucleobase pocket is the
Phe193/Tyr18 sandwich around NAM) as a secondary check.

Run from phase3/ with the venv python:
  ../../venv/bin/python scripts/recalibrate_classifier.py
Writes phase3/results/screen_8DSC/contacts_v2.json and prints the table.
"""
import json
import os

import numpy as np

KEY_RESIDUES = {"TYR188": "Tyr188", "HIS191": "His191", "ASP219": "Asp219",
                "VAL242": "Val242", "SER275": "Ser275", "ILE309": "Ile309",
                "LYS189": "Lys189"}

TYPE_TO_ELEMENT = {
    "C": "C", "A": "C", "CG0": "C", "G0": "C", "OA": "O", "OS": "O",
    "N": "N", "NA": "N", "NS": "N", "HD": "H", "H": "H", "F": "F",
    "Cl": "Cl", "Br": "Br", "I": "I", "S": "S", "SA": "S", "P": "P",
    "FE": "Fe", "ZN": "Zn", "MG": "Mg", "CA": "Ca",
}


def read_pose_model1(path):
    """Heavy atoms of MODEL 1 from a Vina poses.pdbqt (dummies excluded).

    Returns (coords, elements) with AutoDock atom types mapped to elements.
    """
    lines, cur = [], None
    for line in open(path):
        if line.startswith("MODEL"):
            cur = []
        elif line.startswith("ENDMDL"):
            lines = cur
            break
        elif cur is not None and line.startswith(("ATOM", "HETATM")):
            cur.append(line)
    pts, els = [], []
    for line in lines:
        ad = line.split()[-1]
        if ad in ("HD", "H", "CG0", "G0"):
            continue
        pts.append([float(line[30:38]), float(line[38:46]), float(line[46:54])])
        els.append(TYPE_TO_ELEMENT.get(ad, "?"))
    return np.array(pts), els


def read_pdb_heavy(path, resname):
    atoms, els = [], []
    for line in open(path):
        if line.startswith("HETATM") and line[17:20].strip() == resname:
            el = line[76:78].strip() or line[12:16].strip()[0]
            if el == "H":
                continue
            atoms.append([float(line[30:38]), float(line[38:46]),
                          float(line[46:54])])
            els.append(el)
    return np.array(atoms), els


def read_receptor(path):
    """NAM (NCA) atoms + Phe193/Tyr18 chain-A/B heavy atoms from receptor PDB.

    NAM atoms (file order): N1, C2, C3, C4, C5, C6 = pyridine ring;
    C7, O7, N7 = amide group. The nucleobase pocket sandwiches NAM between
    Phe193 (chain A) and Tyr18 (chain B, dimer interface) -- chain-A Tyr18
    is ~41 A away and irrelevant, so both chains are read.
    """
    nam, nam_names = [], []
    phe193 = {"A": [], "B": []}
    tyr18 = {"A": [], "B": []}
    for line in open(path):
        if line.startswith("HETATM") and line[17:20].strip() == "NCA":
            nam.append([float(line[30:38]), float(line[38:46]),
                        float(line[46:54])])
            nam_names.append(line[12:16].strip())
        elif line.startswith("ATOM"):
            chain = line[21]
            resname = line[17:20].strip()
            resseq = int(line[22:26])
            el = line[76:78].strip() or line[12:16].strip()[0]
            if el == "H":
                continue
            xyz = [float(line[30:38]), float(line[38:46]), float(line[46:54])]
            if resname == "PHE" and resseq == 193 and chain in phe193:
                phe193[chain].append(xyz)
            elif resname == "TYR" and resseq == 18 and chain in tyr18:
                tyr18[chain].append(xyz)
    return (np.array(nam), nam_names,
            {k: np.array(v) for k, v in phe193.items()},
            {k: np.array(v) for k, v in tyr18.items()})


def read_ca(pdb_path, chain="A"):
    res = {}
    for line in open(pdb_path):
        if line.startswith("ATOM") and line[21] == chain and line[12:16].strip() == "CA":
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


def metrics(xyz, nam, nam_names, phe193, tyr18, els=None):
    """Per-pose metrics vs NAM (ring vs amide split) and pocket residues."""
    d_nam = np.sqrt(((xyz[:, None, :] - nam[None, :, :]) ** 2).sum(-1))
    per_atom_min = d_nam.min(axis=1)
    ring_idx = [i for i, n in enumerate(nam_names)
                if n in ("N1", "C2", "C3", "C4", "C5", "C6")]
    amide_idx = [i for i, n in enumerate(nam_names)
                 if n in ("C7", "O7", "N7")]
    d_ring = d_nam[:, ring_idx].min()
    d_amide = d_nam[:, amide_idx].min()
    li, ni = np.unravel_index(np.argmin(d_nam), d_nam.shape)
    closest_nam = nam_names[ni]
    closest_lig = els[li] if els is not None else "?"
    d_phe_a = np.sqrt(((xyz[:, None, :] - phe193["A"][None, :, :]) ** 2).sum(-1)).min()
    d_tyr_b = np.sqrt(((xyz[:, None, :] - tyr18["B"][None, :, :]) ** 2).sum(-1)).min()
    d_phe_b = np.sqrt(((xyz[:, None, :] - phe193["B"][None, :, :]) ** 2).sum(-1)).min()
    # centroid-based: ligand centroid vs NAM centroid / NAM ring centroid /
    # nucleobase-pocket centre (midpoint of Phe193A and Tyr18B centroids)
    cen = xyz.mean(0)
    nam_cen = nam.mean(0)
    ring_cen = nam[ring_idx].mean(0)
    pocket_cen = (phe193["A"].mean(0) + tyr18["B"].mean(0)) / 2
    return {
        "nam_min_dist": round(float(per_atom_min.min()), 2),
        "nam_overlap_4A": int((per_atom_min < 4.0).sum()),
        "nam_atoms_within_3A": int((per_atom_min < 3.0).sum()),
        "nam_ring_min": round(float(d_ring), 2),
        "nam_amide_min": round(float(d_amide), 2),
        "closest_nam_atom": closest_nam,
        "closest_lig_element": closest_lig,
        "phe193A_min": round(float(d_phe_a), 2),
        "tyr18B_min": round(float(d_tyr_b), 2),
        "phe193B_min": round(float(d_phe_b), 2),
        "cen_to_nam_cen": round(float(np.linalg.norm(cen - nam_cen)), 2),
        "cen_to_ring_cen": round(float(np.linalg.norm(cen - ring_cen)), 2),
        "cen_to_pocket_cen": round(float(np.linalg.norm(cen - pocket_cen)), 2),
    }


def main():
    nam, nam_names, phe193, tyr18 = read_receptor("data/8DSC/receptor_v3.pdb")
    print(f"NAM atoms: {len(nam)} {nam_names}, Phe193 A/B: "
          f"{len(phe193['A'])}/{len(phe193['B'])}, Tyr18 A/B: "
          f"{len(tyr18['A'])}/{len(tyr18['B'])}")

    # --- ground truth 1: NP-A1-R crystal pose (TIE, already 8DSC frame) ---
    tie, tie_els = read_pdb_heavy("data/NP_A1_R_crystal.pdb", "TIE")
    m_tie = metrics(tie, nam, nam_names, phe193, tyr18, tie_els)
    print(f"\nNP-A1-R crystal (TIE): {m_tie}")

    # --- ground truth 2: NAT crystal pose (J7F, 7ENQ -> 8DSC frame) ---
    ca8 = read_ca("data/8DSC/receptor.pdb")
    ca7 = read_ca("data/7ENQ/receptor.pdb")
    common = sorted(set(ca8) & set(ca7))
    P = np.array([ca7[r] for r in common])
    Q = np.array([ca8[r] for r in common])
    R, t = kabsch(P, Q)
    j7f, j7f_els = read_pdb_heavy("data/NAT_crystal.pdb", "J7F")
    j7f_mapped = j7f @ R + t
    m_nat_xtal = metrics(j7f_mapped, nam, nam_names, phe193, tyr18, j7f_els)
    print(f"NAT crystal (J7F, mapped): {m_nat_xtal}")

    # --- all 52 screened compounds, saved top poses ---
    old = json.load(open("results/screen_8DSC/contacts.json"))
    old_by_slug = {e["slug"]: e for e in old}
    rows = []
    for entry in old:
        slug = entry["slug"]
        poses_path = os.path.join("results/screen_8DSC", slug, "poses.pdbqt")
        if entry.get("status") != "ok" or not os.path.exists(poses_path):
            rows.append({"name": entry["name"], "slug": slug,
                         "role": entry.get("role"), "status": entry.get("status"),
                         "top_affinity": entry.get("top_affinity"),
                         "old_classification": entry.get("classification")})
            continue
        xyz, els = read_pose_model1(poses_path)
        m = metrics(xyz, nam, nam_names, phe193, tyr18, els)
        rows.append({"name": entry["name"], "slug": slug,
                     "role": entry.get("role"), "status": "ok",
                     "top_affinity": entry.get("top_affinity"),
                     "old_classification": entry.get("classification"),
                     "nam_min_dist": m["nam_min_dist"],
                     "nam_overlap_4A": m["nam_overlap_4A"],
                     "nam_atoms_within_3A": m["nam_atoms_within_3A"],
                     "nam_ring_min": m["nam_ring_min"],
                     "nam_amide_min": m["nam_amide_min"],
                     "closest_nam_atom": m["closest_nam_atom"],
                     "closest_lig_element": m["closest_lig_element"],
                     "phe193A_min": m["phe193A_min"],
                     "tyr18B_min": m["tyr18B_min"],
                     "phe193B_min": m["phe193B_min"],
                     "cen_to_nam_cen": m["cen_to_nam_cen"],
                     "cen_to_ring_cen": m["cen_to_ring_cen"],
                     "cen_to_pocket_cen": m["cen_to_pocket_cen"],
                     "contacted_residues": entry.get("contacted_residues")})
    with open("results/screen_8DSC/contacts_v2.json", "w") as fh:
        json.dump({"ground_truth": {
            "NP-A1-R_crystal_TIE": m_tie, "NAT_crystal_J7F_mapped": m_nat_xtal},
            "compounds": rows}, fh, ensure_ascii=False, indent=1)

    print(f"\n{'compound':28s} {'NAMmin':>6s} {'ligAt':>5s} {'NAMat':>5s} "
          f"{'ring':>5s} {'cenNAM':>6s}  old class")
    for r in sorted(rows, key=lambda x: (x.get("cen_to_nam_cen", 99))):
        if r.get("status") != "ok":
            print(f"{r['name']:28s}  {r.get('status')}")
            continue
        print(f"{r['name']:28s} {r['nam_min_dist']:6.2f} {r['closest_lig_element']:>5s} "
              f"{r['closest_nam_atom']:>5s} {r['nam_ring_min']:5.2f} "
              f"{r['cen_to_nam_cen']:6.2f}  {r['old_classification']}")


if __name__ == "__main__":
    main()
