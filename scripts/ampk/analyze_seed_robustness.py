#!/usr/bin/env python3
"""Analyze AMPK seed-robustness docking results.

For each compound x seed run in results/seed_robustness/, compute:
  - top-score distribution and within-subset rank stability across seeds
  - top-pose centroid distance to the 991/ADaM-site centre and pocket
    consistency (centroid within 5 A, as in the AMPK screen)
  - pairwise symmetry-corrected RMSD among the five top poses
  - for compound 991: per-seed top-pose / best-pose symmetry-corrected
    RMSD vs the 4CFE crystal pose

Pose atoms are mapped back to the atom order of the Meeko
"REMARK SMILES" with the "REMARK SMILES IDX" records in each input PDBQT. Compound 991 seed runs
use the screening-library input (lib/compound_991.pdbqt), whereas the
original gate used the crystal-conformation input (data/C991.pdbqt);
the 991 RMSD below therefore tests crystal-pose reproduction under the
screening input, and the report states that distinction explicitly.

Usage (run from ampk/):
  python scripts/analyze_seed_robustness.py
Writes results/seed_robustness/analysis.json and
results/seed_robustness/seed_control.json, and prints a summary.
"""
import hashlib
import itertools
import json
import os
import re
import statistics
import subprocess
import sys

import numpy as np
from rdkit import Chem
from spyrmsd import rmsd as spyrmsd_rmsd

COMPOUNDS = ["compound_991", "mk-8722", "pf-739", "a-769662",
             "genistein", "apigenin", "srt1720"]
REFERENCES = ["compound_991", "mk-8722", "pf-739", "a-769662"]
CANDIDATES = ["genistein", "apigenin", "srt1720"]
SEEDS = [11, 23, 47, 101, 202]
ROOT = "results/seed_robustness"
TYPE_TO_ELEMENT = {
    "C": "C", "A": "C", "CG0": "C", "G0": "C", "OA": "O", "OS": "O",
    "N": "N", "NA": "N", "NS": "N", "HD": "H", "H": "H", "F": "F",
    "Cl": "Cl", "Br": "Br", "I": "I", "S": "S", "SA": "S", "P": "P",
}


def parse_pdbqt_atoms(lines):
    atoms = []
    for line in lines:
        if line.startswith(("ATOM", "HETATM")):
            ad_type = line.split()[-1]
            atoms.append({
                "serial": int(line[6:11]),
                "element": TYPE_TO_ELEMENT[ad_type],
                "xyz": [float(line[30:38]), float(line[38:46]),
                        float(line[46:54])],
            })
    return atoms


def input_mapping(slug):
    """Return (REMARK-SMILES heavy mol, PDBQT serial -> SMILES atom index)."""
    pdbqt_path = os.path.join("lib", f"{slug}.pdbqt")
    input_lines = open(pdbqt_path).read().splitlines()
    smiles = None
    pairs = []
    for line in input_lines:
        if line.startswith("REMARK SMILES IDX"):
            nums = [int(x) for x in line.split()[3:]]
            assert len(nums) % 2 == 0, f"{slug}: odd SMILES IDX count"
            pairs.extend(zip(nums[0::2], nums[1::2]))
        elif line.startswith("REMARK SMILES "):
            smiles = line.split(maxsplit=2)[2].strip()
    assert smiles, f"{slug}: no REMARK SMILES in {pdbqt_path}"
    mol = Chem.MolFromSmiles(smiles)
    assert mol is not None, f"{slug}: cannot parse REMARK SMILES"
    # Pairs are (REMARK-SMILES atom number, PDBQT atom serial), 1-based.
    serial_to_smiles = {pdbqt_serial: smiles_atom - 1
                        for smiles_atom, pdbqt_serial in pairs}
    assert sorted(serial_to_smiles.values()) == list(range(mol.GetNumAtoms())), \
        f"{slug}: SMILES IDX does not cover each heavy atom exactly once"

    input_atoms = parse_pdbqt_atoms(input_lines)
    assert [a["serial"] for a in input_atoms] == \
        list(range(1, len(input_atoms) + 1)), f"{slug}: non-sequential serials"
    for atom in input_atoms:
        smiles_idx = serial_to_smiles.get(atom["serial"])
        if smiles_idx is not None:
            expected = mol.GetAtomWithIdx(smiles_idx).GetSymbol()
            assert atom["element"] == expected, (
                f"{slug}: PDBQT atom {atom['serial']} element "
                f"{atom['element']} != SMILES atom {smiles_idx + 1} {expected}")
    return mol, serial_to_smiles, len(input_atoms)


def graph_arrays(mol):
    n = mol.GetNumAtoms()
    adj = np.zeros((n, n), dtype=int)
    for bond in mol.GetBonds():
        i, j = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
        adj[i, j] = adj[j, i] = 1
    atomic_nums = np.array([a.GetAtomicNum() for a in mol.GetAtoms()])
    return adj, atomic_nums


def read_poses(path, serial_to_sdf, n_heavy, n_input_atoms):
    """Heavy-atom coords of every MODEL, in REMARK-SMILES atom order."""
    poses, current, in_model = [], [], False
    for line in open(path):
        if line.startswith("MODEL"):
            in_model, current = True, []
        elif line.startswith("ENDMDL"):
            if in_model:
                poses.append(current)
            in_model = False
        elif in_model and line.startswith(("ATOM", "HETATM")):
            current.append(line)
    if not poses and current:
        poses.append(current)

    out = []
    for pose_lines in poses:
        atoms = parse_pdbqt_atoms(pose_lines)
        assert len(atoms) == n_input_atoms, \
            f"{path}: pose has {len(atoms)} atoms, input has {n_input_atoms}"
        coords = np.zeros((n_heavy, 3))
        seen = set()
        for atom in atoms:
            sdf_idx = serial_to_sdf.get(atom["serial"])
            if sdf_idx is None:
                continue
            coords[sdf_idx] = atom["xyz"]
            seen.add(sdf_idx)
        assert seen == set(range(n_heavy)), f"{path}: missing heavy atoms"
        out.append(coords)
    return out


def symm_rmsd(coords1, coords2, adj, atomic_nums):
    return float(spyrmsd_rmsd.symmrmsd(
        coords1, coords2, atomic_nums, atomic_nums, adj, adj))


def compound_991_crystal_mapping(library_mol):
    """Map library REMARK-SMILES indices to crystal-SDF heavy indices."""
    crystal_mol_full = Chem.MolFromMolFile(
        "data/C991.sdf", removeHs=False, sanitize=True)
    heavy_idx = [a.GetIdx() for a in crystal_mol_full.GetAtoms()
                 if a.GetAtomicNum() > 1]
    assert heavy_idx == list(range(len(heavy_idx)))
    crystal_mol = Chem.RemoveHs(crystal_mol_full)
    assert crystal_mol.GetNumAtoms() == library_mol.GetNumAtoms()
    match = crystal_mol.GetSubstructMatch(library_mol, useChirality=False)
    assert len(match) == library_mol.GetNumAtoms(), \
        "991 library/crystal graph match failed"
    # match[library_idx] = crystal_idx. Validate elements and bonds.
    for lib_idx, cry_idx in enumerate(match):
        assert library_mol.GetAtomWithIdx(lib_idx).GetSymbol() == \
            crystal_mol.GetAtomWithIdx(cry_idx).GetSymbol()
    lib_adj, _ = graph_arrays(library_mol)
    cry_adj, cry_atomic_nums = graph_arrays(crystal_mol)
    for i, j in itertools.combinations(range(len(match)), 2):
        assert lib_adj[i, j] == cry_adj[match[i], match[j]], \
            "991 library/crystal adjacency mismatch"
    conf = crystal_mol_full.GetConformer()
    crystal_xyz = np.array([list(conf.GetAtomPosition(i))
                            for i in range(len(match))])
    return list(match), crystal_xyz, cry_adj, cry_atomic_nums


def exact_gate_input_991():
    """Optional supplementary runs with the original crystal-conformation
    gate input (data/C991.pdbqt), if present."""
    root = os.path.join(ROOT, "gate_input_991")
    if not all(os.path.exists(os.path.join(root, f"seed_{seed}", "energies.json"))
               for seed in SEEDS):
        return None
    by_seed = {}
    for seed in SEEDS:
        d = os.path.join(root, f"seed_{seed}")
        energies = json.load(open(os.path.join(d, "energies.json")))
        proc = subprocess.run(
            [sys.executable, "scripts/rmsd_redock.py", "data/C991.pdbqt",
             "data/C991_crystal.pdb", "992", "data/C991.sdf",
             os.path.join(d, "poses.pdbqt")],
            capture_output=True, text=True)
        if proc.returncode != 0:
            raise RuntimeError(
                f"rmsd_redock failed for exact gate seed {seed}:\n"
                f"{proc.stdout[-800:]}\n{proc.stderr[-800:]}")
        rmsds = {}
        for line in proc.stdout.splitlines():
            m = re.match(r"pose (\d+): plain RMSD = ([\d.]+) A \| "
                         r"symmetry-corrected RMSD = ([\d.]+) A", line)
            if m:
                rmsds[int(m.group(1))] = float(m.group(3))
        ordered = [rmsds[i] for i in sorted(rmsds)]
        best_idx = int(np.argmin(ordered))
        by_seed[str(seed)] = {
            "top_pose_affinity": energies[0]["affinity"],
            "top_pose_symm_rmsd_A": ordered[0],
            "best_pose": best_idx + 1,
            "best_pose_affinity": energies[best_idx]["affinity"],
            "best_pose_symm_rmsd_A": ordered[best_idx],
            "best_in_top3_symm_rmsd_A": min(ordered[:3]),
            "all_symm_rmsd_A": ordered,
            "strict_pass": ordered[0] <= 2.0,
            "relaxed_pass_top3": min(ordered[:3]) <= 2.0,
        }
    return by_seed


def ranks_for_seed(top_scores):
    """Ordinal ranks (1 = best/lowest score); average ranks for ties."""
    ordered = sorted(top_scores, key=lambda s: top_scores[s])
    ranks = {}
    i = 0
    while i < len(ordered):
        j = i
        while j + 1 < len(ordered) and \
                top_scores[ordered[j + 1]] == top_scores[ordered[i]]:
            j += 1
        avg_rank = (i + 1 + j + 1) / 2
        for k in range(i, j + 1):
            ranks[ordered[k]] = avg_rank
        i = j + 1
    return ranks


def seed_control():
    paths = {
        "genistein_seed11": os.path.join(ROOT, "genistein", "seed_11"),
        "genistein_seed11_repeat": os.path.join(
            ROOT, "seed_control", "genistein_seed11_repeat"),
        "genistein_seed23": os.path.join(ROOT, "genistein", "seed_23"),
    }
    rec = {}
    for label, path in paths.items():
        energies = json.load(open(os.path.join(path, "energies.json")))
        pose_bytes = open(os.path.join(path, "poses.pdbqt"), "rb").read()
        rec[label] = {
            "energies_kcal_mol": [e["affinity"] for e in energies],
            "poses_sha256": hashlib.sha256(pose_bytes).hexdigest(),
        }
    rec["same_seed_energies_identical"] = (
        rec["genistein_seed11"]["energies_kcal_mol"] ==
        rec["genistein_seed11_repeat"]["energies_kcal_mol"])
    rec["same_seed_poses_identical"] = (
        rec["genistein_seed11"]["poses_sha256"] ==
        rec["genistein_seed11_repeat"]["poses_sha256"])
    rec["different_seed_energies_differ"] = (
        rec["genistein_seed11"]["energies_kcal_mol"] !=
        rec["genistein_seed23"]["energies_kcal_mol"])
    rec["different_seed_poses_differ"] = (
        rec["genistein_seed11"]["poses_sha256"] !=
        rec["genistein_seed23"]["poses_sha256"])
    assert rec["same_seed_energies_identical"]
    assert rec["same_seed_poses_identical"]
    assert rec["different_seed_energies_differ"]
    assert rec["different_seed_poses_differ"]
    with open(os.path.join(ROOT, "seed_control.json"), "w") as fh:
        json.dump(rec, fh, indent=2)
    return rec


def main():
    with open("lib/library.json") as fh:
        library = json.load(fh)
    names = {e["slug"]: e["name"] for e in library}
    center = np.array([float(x) for x in
                       open("data/4CFE/box_center.txt").read().split()])

    screen_ranking = json.load(open("results/screen_4CFE/ranking.json"))
    screen_rows = screen_ranking if isinstance(screen_ranking, list) else \
        screen_ranking.get("ranking", screen_ranking.get("compounds", []))
    screen_by_slug = {}
    for i, row in enumerate(screen_rows, start=1):
        slug = row.get("slug")
        if slug in COMPOUNDS:
            screen_by_slug[slug] = {
                "screen_rank_of_47": row.get("rank", i),
                "screen_top_affinity": row.get(
                    "top_affinity", row.get("affinity", row.get("score"))),
            }

    control = seed_control()
    print("seed control: same seed identical =",
          control["same_seed_energies_identical"],
          "| different seed differs =",
          control["different_seed_energies_differ"])

    per_compound = {}
    top_scores_by_seed = {seed: {} for seed in SEEDS}
    for slug in COMPOUNDS:
        mol, serial_to_sdf, n_input_atoms = input_mapping(slug)
        adj, atomic_nums = graph_arrays(mol)
        top_scores, top_centroid_dist, pocket_counts = {}, {}, {}
        top_poses = {}
        n_poses_by_seed = {}
        for seed in SEEDS:
            d = os.path.join(ROOT, slug, f"seed_{seed}")
            energies = json.load(open(os.path.join(d, "energies.json")))
            poses = read_poses(os.path.join(d, "poses.pdbqt"),
                               serial_to_sdf, mol.GetNumAtoms(),
                               n_input_atoms)
            assert len(poses) == len(energies), \
                f"{slug} seed {seed}: {len(poses)} poses vs {len(energies)} energies"
            top_scores[seed] = float(energies[0]["affinity"])
            top_scores_by_seed[seed][slug] = top_scores[seed]
            top_poses[seed] = poses[0]
            top_centroid_dist[seed] = float(np.linalg.norm(
                poses[0].mean(axis=0) - center))
            pocket_counts[seed] = sum(
                1 for p in poses
                if np.linalg.norm(p.mean(axis=0) - center) <= 5.0)
            n_poses_by_seed[seed] = len(poses)

        pairwise = {}
        for seed_a, seed_b in itertools.combinations(SEEDS, 2):
            pairwise[f"{seed_a}-{seed_b}"] = round(symm_rmsd(
                top_poses[seed_a], top_poses[seed_b], adj, atomic_nums), 3)
        pairwise_values = list(pairwise.values())
        # Dominant top-pose mode: seed whose top pose has the most other
        # top poses within 2.0 A (ties broken by lowest mean RMSD).
        neighbour_counts = {}
        for seed in SEEDS:
            vals = []
            for other in SEEDS:
                if other == seed:
                    continue
                key = f"{min(seed, other)}-{max(seed, other)}"
                vals.append(pairwise[key])
            neighbour_counts[seed] = sum(1 for v in vals if v <= 2.0)
        dominant_count = max(neighbour_counts.values()) + 1

        scores = np.array([top_scores[s] for s in SEEDS], dtype=float)
        rec = {
            "name": names[slug],
            "slug": slug,
            "role": "reference_activator" if slug in REFERENCES
                    else "consensus_candidate",
            **screen_by_slug.get(slug, {}),
            "top_scores_by_seed": {str(s): round(top_scores[s], 3)
                                   for s in SEEDS},
            "top_score_mean": round(float(scores.mean()), 3),
            "top_score_min": round(float(scores.min()), 3),
            "top_score_max": round(float(scores.max()), 3),
            "top_score_range": round(float(scores.max() - scores.min()), 3),
            "top_score_std": round(float(scores.std(ddof=1)), 3),
            "n_poses_by_seed": {str(s): n_poses_by_seed[s] for s in SEEDS},
            "top_centroid_distance_to_991_centroid_A": {
                str(s): round(top_centroid_dist[s], 3) for s in SEEDS},
            "top_pose_in_pocket_count": (
                f"{sum(1 for s in SEEDS if top_centroid_dist[s] <= 5.0)}/5"),
            "pocket_poses_per_seed": {str(s): pocket_counts[s]
                                      for s in SEEDS},
            "top_pose_pairwise_symm_rmsd_A": pairwise,
            "top_pose_pairwise_rmsd_median_A": round(
                float(statistics.median(pairwise_values)), 3),
            "top_pose_pairwise_rmsd_max_A": round(
                float(max(pairwise_values)), 3),
            "dominant_top_pose_mode_count": f"{dominant_count}/5",
        }
        per_compound[slug] = rec

    ranks_by_seed = {}
    ordered_by_seed = {}
    for seed in SEEDS:
        ranks = ranks_for_seed(top_scores_by_seed[seed])
        ranks_by_seed[seed] = ranks
        ordered_by_seed[seed] = sorted(
            COMPOUNDS, key=lambda s: top_scores_by_seed[seed][s])
        for slug in COMPOUNDS:
            per_compound[slug].setdefault("rank_within_7_by_seed", {})[
                str(seed)] = ranks[slug]
    for slug in COMPOUNDS:
        ranks = [ranks_by_seed[s][slug] for s in SEEDS]
        per_compound[slug]["rank_within_7_mean"] = round(
            float(np.mean(ranks)), 2)
        per_compound[slug]["rank_within_7_range"] = [
            float(min(ranks)), float(max(ranks))]
    mean_order = sorted(COMPOUNDS,
                        key=lambda s: per_compound[s]["top_score_mean"])
    for i, slug in enumerate(mean_order, start=1):
        per_compound[slug]["rank_by_mean_top_score"] = i

    # Compound 991 crystal-pose reproduction (screening-library input).
    lib_mol, serial_to_sdf, n_input_atoms = input_mapping("compound_991")
    mapping, crystal_xyz, cry_adj, cry_atomic_nums = \
        compound_991_crystal_mapping(lib_mol)
    gate_by_seed = {}
    for seed in SEEDS:
        d = os.path.join(ROOT, "compound_991", f"seed_{seed}")
        energies = json.load(open(os.path.join(d, "energies.json")))
        poses = read_poses(os.path.join(d, "poses.pdbqt"), serial_to_sdf,
                           lib_mol.GetNumAtoms(), n_input_atoms)
        rmsds = []
        for pose in poses:
            in_crystal_order = np.zeros_like(pose)
            for lib_idx, cry_idx in enumerate(mapping):
                in_crystal_order[cry_idx] = pose[lib_idx]
            rmsds.append(round(symm_rmsd(
                crystal_xyz, in_crystal_order, cry_adj, cry_atomic_nums), 3))
        best_idx = int(np.argmin(rmsds))
        gate_by_seed[str(seed)] = {
            "top_pose_affinity": energies[0]["affinity"],
            "top_pose_symm_rmsd_A": rmsds[0],
            "best_pose": best_idx + 1,
            "best_pose_affinity": energies[best_idx]["affinity"],
            "best_pose_symm_rmsd_A": rmsds[best_idx],
            "best_in_top3_symm_rmsd_A": min(rmsds[:3]),
            "all_symm_rmsd_A": rmsds,
            "strict_pass": rmsds[0] <= 2.0,
            "relaxed_pass_top3": min(rmsds[:3]) <= 2.0,
        }
    per_compound["compound_991"]["crystal_rmsd_by_seed"] = gate_by_seed
    per_compound["compound_991"]["strict_gate_pass_count"] = (
        f"{sum(1 for v in gate_by_seed.values() if v['strict_pass'])}/5")
    per_compound["compound_991"]["relaxed_gate_pass_count"] = (
        f"{sum(1 for v in gate_by_seed.values() if v['relaxed_pass_top3'])}/5")
    exact_gate = exact_gate_input_991()
    if exact_gate is not None:
        per_compound["compound_991"]["exact_gate_input_crystal_rmsd_by_seed"] = exact_gate
        per_compound["compound_991"]["exact_gate_input_strict_pass_count"] = (
            f"{sum(1 for v in exact_gate.values() if v['strict_pass'])}/5")
        per_compound["compound_991"]["exact_gate_input_relaxed_pass_count"] = (
            f"{sum(1 for v in exact_gate.values() if v['relaxed_pass_top3'])}/5")

    reference_top4_by_seed = {
        str(seed): ordered_by_seed[seed][:4] for seed in SEEDS}
    all_refs_top4_count = sum(
        1 for seed in SEEDS
        if set(ordered_by_seed[seed][:4]) == set(REFERENCES))
    candidate_order_by_seed = {
        str(seed): [s for s in ordered_by_seed[seed] if s in CANDIDATES]
        for seed in SEEDS}

    results = {
        "protocol": {
            "receptor": "data/4CFE/receptor.pdbqt",
            "box_center_A": center.tolist(),
            "box_size_A": [20.0, 20.0, 20.0],
            "exhaustiveness": 8,
            "n_poses_requested": 9,
            "seeds": SEEDS,
            "ligand_inputs": "screening library lib/<slug>.pdbqt for all 7 compounds",
            "gate_input_note": (
                "Original gate used crystal-conformation data/C991.pdbqt; "
                "seed runs use screening-library lib/compound_991.pdbqt."),
        },
        "seed_control": control,
        "compounds": per_compound,
        "ordered_by_seed": {str(s): ordered_by_seed[s] for s in SEEDS},
        "ordered_by_mean_top_score": mean_order,
        "reference_top4_by_seed": reference_top4_by_seed,
        "all_four_references_in_top4_seed_count": f"{all_refs_top4_count}/5",
        "candidate_order_by_seed": candidate_order_by_seed,
    }
    out_path = os.path.join(ROOT, "analysis.json")
    with open(out_path, "w") as fh:
        json.dump(results, fh, indent=2, ensure_ascii=False)

    print(f"\n{'compound':<16} {'mean':>7} {'range':>6} {'std':>5} "
          f"{'meanRank':>8} {'rankRange':>9} {'mode':>5} {'pocketTop':>9}")
    for slug in mean_order:
        r = per_compound[slug]
        print(f"{r['name']:<16} {r['top_score_mean']:>7.2f} "
              f"{r['top_score_range']:>6.2f} {r['top_score_std']:>5.2f} "
              f"{r['rank_within_7_mean']:>8.2f} "
              f"{str(r['rank_within_7_range']):>9} "
              f"{r['dominant_top_pose_mode_count']:>5} "
              f"{r['top_pose_in_pocket_count']:>9}")
    print("\norder by seed:")
    for seed in SEEDS:
        print(f"  seed {seed}: " + " > ".join(
            names[s] for s in ordered_by_seed[seed]))
    print("\ncompound 991 crystal RMSD (symmetry-corrected, A):")
    for seed in SEEDS:
        v = gate_by_seed[str(seed)]
        print(f"  seed {seed}: top {v['top_pose_symm_rmsd_A']:.3f}, "
              f"best pose {v['best_pose']} {v['best_pose_symm_rmsd_A']:.3f}, "
              f"best top3 {v['best_in_top3_symm_rmsd_A']:.3f}")
    print("991 strict pass:",
          per_compound["compound_991"]["strict_gate_pass_count"],
          "| relaxed pass:",
          per_compound["compound_991"]["relaxed_gate_pass_count"])
    if exact_gate is not None:
        print("\ncompound 991 exact gate-input crystal RMSD "
              "(symmetry-corrected, A):")
        for seed in SEEDS:
            v = exact_gate[str(seed)]
            print(f"  seed {seed}: top {v['top_pose_symm_rmsd_A']:.3f}, "
                  f"best pose {v['best_pose']} {v['best_pose_symm_rmsd_A']:.3f}, "
                  f"best top3 {v['best_in_top3_symm_rmsd_A']:.3f}")
        print("991 exact gate-input strict pass:",
              per_compound["compound_991"]["exact_gate_input_strict_pass_count"],
              "| relaxed pass:",
              per_compound["compound_991"]["exact_gate_input_relaxed_pass_count"])
    print("all four references in top 4:",
          results["all_four_references_in_top4_seed_count"])
    print(f"\nwrote {out_path}")


if __name__ == "__main__":
    main()
