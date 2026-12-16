#!/usr/bin/env python3
"""Analyze SIRT1 seed-robustness docking.

Reads results/seed_robustness/summary.json, computes per-compound
top-score mean/range, per-seed ranking among the 8 library compounds,
candidate order stability, control positions, and 4TQ gate reproduction
(top-pose symmetry-corrected RMSD vs crystal, for both library input
and the exact gate input). Also records the seed determinism check if
results/seed_robustness/seed_check/ exists. Writes
results/seed_robustness/analysis.json.

Usage (run from sirt1/): python scripts/analyze_seed_robustness.py
"""
import hashlib
import json
import os
import statistics

import numpy as np
from rdkit import Chem
from spyrmsd import rmsd as spyrmsd_rmsd

SEEDS = [11, 23, 47, 101, 202]
CANDIDATES = ["17alpha-estradiol", "ursolic_acid",
              "dehydroepiandrosterone", "simvastatin", "dasatinib"]
CONTROLS = ["4tq", "srt1720", "srt2104"]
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
    for line in open("data/4TQ_crystal.pdb"):
        if line.startswith(("ATOM", "HETATM")):
            element = (line[76:78].strip()
                       or line[12:16].strip()[0]).title()
            if element == "H":
                continue
            atoms.append((element, float(line[30:38]), float(line[38:46]),
                          float(line[46:54])))
    xyz = np.array([[a[1], a[2], a[3]] for a in atoms])
    mol = Chem.MolFromMolFile("data/4TQ.sdf", removeHs=True)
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
        kept = []
        for i in heavy_idx:
            e, x, y, z = atoms[i]
            d = np.sqrt(((crystal_xyz - np.array([x, y, z])) ** 2).sum(1))
            d = np.where([s == e for s in elems], d, np.inf)
            j = int(np.argmin(d))
            if j in perm:
                continue  # duplicate dummy atom -> drop
            perm.append(j)
            kept.append(i)
            maxd = max(maxd, float(d[j]))
        assert maxd < 0.05, maxd
        assert len(perm) == len(crystal_xyz)
        return kept, perm
    mol = Chem.MolFromMolFile(lib_sdf, removeHs=True)
    conf = mol.GetConformer()
    sdf_xyz = np.array([list(conf.GetAtomPosition(i))
                        for i in range(mol.GetNumAtoms())])
    sdf_elems = [a.GetSymbol() for a in mol.GetAtoms()]
    to_sdf, maxd = [], 0.0
    for i in heavy_idx:
        e, x, y, z = atoms[i]
        d = np.sqrt(((sdf_xyz - np.array([x, y, z])) ** 2).sum(1))
        d = np.where([s == e for s in sdf_elems], d, np.inf)
        j = int(np.argmin(d))
        to_sdf.append(j)
        maxd = max(maxd, float(d[j]))
    assert maxd < 0.05 and len(set(to_sdf)) == len(to_sdf), maxd
    match = crystal_mol.GetSubstructMatch(mol)
    assert len(match) == mol.GetNumAtoms(), match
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


def seed_check():
    base = "results/seed_robustness/seed_check"
    runs = []
    for label in ("run1", "run2"):
        epath = os.path.join(base, label, "energies.json")
        ppath = os.path.join(base, label, "poses.pdbqt")
        if not (os.path.exists(epath) and os.path.exists(ppath)):
            return None
        energies = json.load(open(epath))
        # hash pose coordinates only (ignore REMARK lines)
        coords = [ln[30:54] for ln in open(ppath)
                  if ln.startswith(("ATOM", "HETATM"))]
        runs.append({
            "label": label,
            "energies": energies,
            "pose_coords_sha256": hashlib.sha256(
                "".join(coords).encode()).hexdigest(),
        })
    return {
        "compound": "17alpha-estradiol",
        "seed": 11,
        "runs": runs,
        "energies_identical": runs[0]["energies"] == runs[1]["energies"],
        "poses_identical": (runs[0]["pose_coords_sha256"]
                            == runs[1]["pose_coords_sha256"]),
    }


def main():
    summary = json.load(open("results/seed_robustness/summary.json"))
    by = {(r["slug"], r["seed"]): r for r in summary}
    ranking = json.load(open("results/screen_4ZZJ/ranking.json"))
    screen_top = {r["slug"]: r["top_affinity"] for r in ranking}
    screen_rank = {r["slug"]: r["rank"] for r in ranking}

    compounds = {}
    for slug in LIBRARY + ["gate_input_4tq"]:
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
    control_ranks = {s: {} for s in CONTROLS}
    for seed in SEEDS:
        scored = [(by[(s, seed)]["top_affinity"], s) for s in LIBRARY
                  if (s, seed) in by and by[(s, seed)]["status"] == "ok"]
        scored.sort()
        order = [s for _, s in scored]
        per_seed_ranking[str(seed)] = order
        candidate_order[str(seed)] = [s for s in order if s in CANDIDATES]
        for s in CONTROLS:
            if s in order:
                control_ranks[s][str(seed)] = order.index(s) + 1

    crystal_xyz, adj, atomic_nums, crystal_mol = crystal_reference()
    gate = {}
    for label, pdbqt, sdf in [
            ("library_input", "lib/4tq.pdbqt", "lib/4tq.sdf"),
            ("gate_input", "data/4TQ.pdbqt", None)]:
        slug = "4tq" if label == "library_input" else "gate_input_4tq"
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
        "protocol": "Vina exhaustiveness 8, 9 poses, 20 A box, 4ZZJ "
                    "receptor, library inputs (gate_input supplement = "
                    "crystal conformer)",
        "candidates": CANDIDATES,
        "controls": CONTROLS,
        "compounds": compounds,
        "per_seed_ranking_among_8": per_seed_ranking,
        "candidate_order_per_seed": candidate_order,
        "control_rank_among_8_per_seed": control_ranks,
        "gate_4tq_reproduction": gate,
        "seed_determinism_check": seed_check(),
        "limitations": [
            "Seed robustness only checks ranking stability; it does not "
            "prove binding or function.",
            "Binding at the allosteric site does not guarantee "
            "activation; function can only be confirmed by enzyme "
            "activity assays, which we cannot perform.",
            "Direct SIRT1 activation is contested in the literature and "
            "the controls themselves are controversial.",
            "All compounds remain activator candidates only (hypothesis "
            "stage without experimental validation).",
        ],
    }
    with open("results/seed_robustness/analysis.json", "w") as fh:
        json.dump(analysis, fh, indent=2, ensure_ascii=False)
    print(json.dumps(analysis, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
