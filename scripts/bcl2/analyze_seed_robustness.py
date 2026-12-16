#!/usr/bin/env python3
"""Analyze BCL-xL seed-robustness docking.

Reads results/seed_robustness/summary.json, computes per-compound
top-score mean/range, per-seed ranking among the 8 library compounds,
candidate order stability, and A-1155463 gate reproduction (top-pose
symmetry-corrected RMSD vs crystal, for both library input and the
exact gate input). Writes results/seed_robustness/analysis.json.

Usage (run from bcl2/): python scripts/analyze_seed_robustness.py
"""
import json
import statistics

import numpy as np
from rdkit import Chem
from spyrmsd import rmsd as spyrmsd_rmsd

SEEDS = [11, 23, 47, 101, 202]
CANDIDATES = ["losartan", "nordihydroguaiaretic_acid", "apigenin",
              "pioglitazone"]
CONTROLS = ["a-1155463", "wehi-539", "a-1331852", "venetoclax"]
LIBRARY = CANDIDATES + CONTROLS
TYPE_TO_ELEMENT = {
    "C": "C", "A": "C", "OA": "O", "OS": "O", "N": "N", "NA": "N",
    "NS": "N", "HD": "H", "H": "H", "F": "F", "Cl": "Cl", "Br": "Br",
    "S": "S", "SA": "S", "P": "P",
}


def parse_pdbqt(path):
    atoms = []
    for line in open(path):
        if line.startswith(("ATOM", "HETATM")):
            atoms.append((TYPE_TO_ELEMENT[line.split()[-1]],
                          float(line[30:38]), float(line[38:46]),
                          float(line[46:54])))
    return atoms


def parse_poses(path):
    poses, current = [], []
    for line in open(path):
        if line.startswith("MODEL"):
            current = []
        elif line.startswith("ENDMDL"):
            poses.append(current)
        elif line.startswith(("ATOM", "HETATM")):
            current.append((TYPE_TO_ELEMENT[line.split()[-1]],
                            float(line[30:38]), float(line[38:46]),
                            float(line[46:54])))
    return poses


def crystal_reference():
    atoms = []
    for line in open("data/A1155463_crystal.pdb"):
        if line.startswith(("ATOM", "HETATM")):
            element = (line[76:78].strip()
                       or line[12:16].strip()[0]).title()
            if element == "H":
                continue
            atoms.append((element, float(line[30:38]), float(line[38:46]),
                          float(line[46:54])))
    xyz = np.array([[a[1], a[2], a[3]] for a in atoms])
    mol = Chem.MolFromMolFile("data/A1155463.sdf", removeHs=True)
    assert mol.GetNumAtoms() == len(atoms)
    assert [a.GetSymbol() for a in mol.GetAtoms()] == [a[0] for a in atoms]
    adj = np.zeros((len(atoms), len(atoms)), dtype=int)
    for b in mol.GetBonds():
        i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        adj[i, j] = adj[j, i] = 1
    atomic_nums = np.array([a.GetAtomicNum() for a in mol.GetAtoms()])
    return xyz, adj, atomic_nums, mol


def input_perm_to_crystal(input_pdbqt, lib_sdf, crystal_mol, crystal_xyz):
    """Permutation: input PDBQT heavy-atom index -> crystal atom index."""
    atoms = parse_pdbqt(input_pdbqt)
    heavy_idx = [i for i, a in enumerate(atoms) if a[0] != "H"]
    if lib_sdf is None:
        # gate input: coordinates match crystal atom-for-atom
        elems = [a.GetSymbol() for a in crystal_mol.GetAtoms()]
        perm, maxd = [], 0.0
        for i in heavy_idx:
            e, x, y, z = atoms[i]
            d = np.sqrt(((crystal_xyz - np.array([x, y, z])) ** 2).sum(1))
            d = np.where([s == e for s in elems], d, np.inf)
            j = int(np.argmin(d))
            perm.append(j)
            maxd = max(maxd, float(d[j]))
        assert maxd < 0.05, maxd
        return heavy_idx, perm
    mol = Chem.MolFromMolFile(lib_sdf, removeHs=True)
    conf = mol.GetConformer()
    sdf_xyz = np.array([list(conf.GetAtomPosition(i))
                        for i in range(mol.GetNumAtoms())])
    sdf_elems = [a.GetSymbol() for a in mol.GetAtoms()]
    # pdbqt heavy -> lib sdf atom (nearest neighbour, same element;
    # input conformer coordinates are preserved by Meeko)
    to_sdf, maxd = [], 0.0
    for i in heavy_idx:
        e, x, y, z = atoms[i]
        d = np.sqrt(((sdf_xyz - np.array([x, y, z])) ** 2).sum(1))
        d = np.where([s == e for s in sdf_elems], d, np.inf)
        j = int(np.argmin(d))
        to_sdf.append(j)
        maxd = max(maxd, float(d[j]))
    assert maxd < 0.05 and len(set(to_sdf)) == len(to_sdf), maxd
    # lib sdf atom -> crystal-order atom via graph match
    match = crystal_mol.GetSubstructMatch(mol)
    assert len(match) == mol.GetNumAtoms()
    # match[k] = crystal atom index of lib atom k
    perm = [match[j] for j in to_sdf]
    assert len(set(perm)) == len(perm)
    return heavy_idx, perm


def pose_rmsds(poses_path, heavy_idx, perm, crystal_xyz, adj, atomic_nums):
    out = []
    for pose in parse_poses(poses_path):
        docked = np.zeros_like(crystal_xyz)
        for k, atom_i in enumerate(heavy_idx):
            docked[perm[k]] = pose[atom_i][1:]
        sym = float(spyrmsd_rmsd.symmrmsd(
            crystal_xyz, docked, atomic_nums, atomic_nums, adj, adj))
        out.append(round(sym, 3))
    return out


def main():
    summary = json.load(open("results/seed_robustness/summary.json"))
    by = {(r["slug"], r["seed"]): r for r in summary}
    ranking = json.load(open("results/screen_4QVX/ranking.json"))
    screen_top = {r["slug"]: r["top_affinity"] for r in ranking}
    screen_rank = {r["slug"]: r["rank"] for r in ranking}

    compounds = {}
    for slug in LIBRARY + ["gate_input_a-1155463"]:
        tops = {}
        for seed in SEEDS:
            rec = by.get((slug, seed))
            if rec and rec["status"] == "ok":
                tops[seed] = rec["top_affinity"]
        vals = list(tops.values())
        compounds[slug] = {
            "top_by_seed": {str(s): tops[s] for s in sorted(tops)},
            "n_ok": len(vals),
            "mean_top": round(statistics.mean(vals), 3) if vals else None,
            "sd_top": round(statistics.pstdev(vals), 3)
            if len(vals) > 1 else None,
            "range_top": [min(vals), max(vals)] if vals else None,
            "screen_top": screen_top.get(slug.replace("gate_input_", "")),
            "screen_rank": screen_rank.get(slug),
        }

    per_seed_ranking = {}
    candidate_order = {}
    for seed in SEEDS:
        scored = [(by[(s, seed)]["top_affinity"], s) for s in LIBRARY
                  if (s, seed) in by and by[(s, seed)]["status"] == "ok"]
        scored.sort()
        per_seed_ranking[str(seed)] = [s for _, s in scored]
        candidate_order[str(seed)] = [s for _, s in scored
                                      if s in CANDIDATES]

    crystal_xyz, adj, atomic_nums, crystal_mol = crystal_reference()
    gate = {}
    for label, pdbqt, sdf in [
            ("library_input", "lib/a-1155463.pdbqt", "lib/a-1155463.sdf"),
            ("gate_input", "data/A1155463.pdbqt", None)]:
        slug = "a-1155463" if label == "library_input" \
            else "gate_input_a-1155463"
        heavy_idx, perm = input_perm_to_crystal(
            pdbqt, sdf, crystal_mol, crystal_xyz)
        per_seed = {}
        strict = relaxed = 0
        for seed in SEEDS:
            path = f"results/seed_robustness/{slug}/seed{seed}/poses.pdbqt"
            try:
                rmsds = pose_rmsds(path, heavy_idx, perm, crystal_xyz,
                                   adj, atomic_nums)
            except FileNotFoundError:
                continue
            per_seed[str(seed)] = {
                "top_pose_rmsd": rmsds[0],
                "best_rmsd": min(rmsds),
                "best_pose_rank": int(np.argmin(rmsds)) + 1,
                "all_pose_rmsds": rmsds,
            }
            strict += rmsds[0] <= 2.0
            relaxed += min(rmsds[:3]) <= 2.0
        gate[label] = {"per_seed": per_seed,
                       "strict_pass": f"{strict}/{len(per_seed)}",
                       "relaxed_top3_pass": f"{relaxed}/{len(per_seed)}"}

    analysis = {
        "seeds": SEEDS,
        "protocol": "Vina exhaustiveness 8, 9 poses, 26 A box, "
                    "library inputs (gate_input supplement = crystal "
                    "conformer)",
        "compounds": compounds,
        "per_seed_ranking_among_8": per_seed_ranking,
        "candidate_order_per_seed": candidate_order,
        "a1155463_gate_reproduction": gate,
    }
    with open("results/seed_robustness/analysis.json", "w") as fh:
        json.dump(analysis, fh, indent=2, ensure_ascii=False)
    print(json.dumps(analysis, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
