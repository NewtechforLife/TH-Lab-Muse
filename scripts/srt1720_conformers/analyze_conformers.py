#!/usr/bin/env python3
"""Analyze SRT1720 20-conformer docking across NAMPT/mTOR/AMPK.

For each target: top-score distribution vs the original screen, top-pose
centroid spread, symmetry-corrected receptor-frame pose RMSD clustering,
residue-contact profile stability, and (NAMPT) NAM minimum-distance
distribution. Writes results/analysis.json.
"""
import json
import os
import re
from collections import Counter, defaultdict
from itertools import combinations

import numpy as np
from rdkit import Chem
from scipy.cluster.hierarchy import fcluster, linkage
from scipy.spatial.distance import squareform

ROOT = os.path.expanduser("~/workspace/longevity-screening")
BASE = os.path.join(ROOT, "srt1720_conformers")
SMILES = "O=C(Nc1ccccc1-c1cn2c(CN3CCNCC3)csc2n1)c1cnc2ccccc2n1"
CONTACT_CUTOFF = 4.5
CLUSTER_CUTOFF = 2.0

TARGETS = {
    "nampt_8dsc_v3": {
        "label": "NAMPT 8DSC v3",
        "receptor_pdb": "phase3/data/8DSC/receptor_v3.pdb",
        "original_dir": "phase3/results/screen_8DSC/srt1720",
    },
    "mtor_4jt5": {
        "label": "mTOR 4JT5",
        "receptor_pdb": "mtor/data/4JT5/receptor.pdb",
        "original_dir": "mtor/results/screen_4JT5/srt1720",
    },
    "ampk_4cfe": {
        "label": "AMPK 4CFE",
        "receptor_pdb": "ampk/data/4CFE/receptor.pdb",
        "original_dir": "ampk/results/screen_4CFE/srt1720",
    },
}


def parse_top_pose(path):
    """Return heavy-atom coords ordered by SMILES atom index.

    Vina/Meeko poses carry REMARK SMILES IDX pairs. Empirically each pair is
    (SMILES atom index, PDBQT atom serial); verify by element matching in
    main() before trusting the ordering.
    """
    atoms = {}          # serial -> (xyz, ad_type)
    idx_pairs = []
    model = 0
    for line in open(path):
        if line.startswith("MODEL"):
            model += 1
            if model > 1:
                break
            continue
        if model != 1:
            continue
        if line.startswith("REMARK SMILES IDX"):
            nums = [int(x) for x in re.findall(r"\d+", line.split("IDX", 1)[1])]
            idx_pairs.extend(zip(nums[0::2], nums[1::2]))
        elif line.startswith(("ATOM", "HETATM")):
            ad_type = line.split()[-1]
            if ad_type in ("HD", "H", "CG0", "G0"):
                continue
            serial = int(line[6:11])
            xyz = [float(line[30:38]), float(line[38:46]), float(line[46:54])]
            atoms[serial] = (xyz, ad_type)
    if idx_pairs:
        # pairs are (smiles_idx_1based, pdbqt_serial)
        ordered = [atoms[serial][0] for _, serial in sorted(idx_pairs)]
        types = [atoms[serial][1] for _, serial in sorted(idx_pairs)]
        return np.array(ordered, dtype=float), types, True
    serials = sorted(atoms)
    return (np.array([atoms[s][0] for s in serials], dtype=float),
            [atoms[s][1] for s in serials], False)


def read_receptor(path):
    """Protein heavy atoms grouped by residue; NAM atoms separately."""
    residues = {}
    nam = []
    for line in open(path):
        if line.startswith("HETATM") and line[17:20].strip() == "NCA":
            nam.append([float(line[30:38]), float(line[38:46]),
                        float(line[46:54])])
            continue
        if not line.startswith("ATOM"):
            continue
        element = line[76:78].strip() or line[12:16].strip()[0]
        if element == "H":
            continue
        chain = line[21].strip() or "-"
        resname = line[17:20].strip()
        resseq = line[22:26].strip()
        key = f"{resname}{resseq}{chain}"
        residues.setdefault(key, []).append(
            [float(line[30:38]), float(line[38:46]), float(line[46:54])])
    return ({k: np.array(v, dtype=float) for k, v in residues.items()},
            np.array(nam, dtype=float) if nam else None)


def min_dist(a, b):
    return float(np.sqrt(((a[:, None, :] - b[None, :, :]) ** 2).sum(-1)).min())


def stats(values):
    v = np.asarray(values, dtype=float)
    return {
        "n": int(len(v)), "mean": float(v.mean()),
        "sd_sample": float(v.std(ddof=1)) if len(v) > 1 else 0.0,
        "median": float(np.median(v)),
        "q1": float(np.percentile(v, 25)), "q3": float(np.percentile(v, 75)),
        "min": float(v.min()), "max": float(v.max()),
        "range": float(v.max() - v.min()),
    }


def main():
    mol = Chem.MolFromSmiles(SMILES)
    assert mol.GetNumAtoms() == 34
    symbols = [a.GetSymbol() for a in mol.GetAtoms()]
    # Symmetry permutations (automorphisms) for receptor-frame RMSD.
    matches = mol.GetSubstructMatches(mol, uniquify=False, useChirality=False)
    perms = [np.array(m, dtype=int) for m in matches]
    print(f"symmetry permutations: {len(perms)}")

    # AD type -> element sanity map
    ad_element = {"C": "C", "A": "C", "N": "N", "NA": "N", "OA": "O",
                  "O": "O", "SA": "S", "S": "S"}

    manifest = json.load(open(os.path.join(BASE, "lib", "conformers.json")))
    conformers = manifest["conformers"]
    out = {
        "compound": "SRT1720 free base",
        "n_conformers": len(conformers),
        "contact_cutoff_A": CONTACT_CUTOFF,
        "cluster_cutoff_A": CLUSTER_CUTOFF,
        "symmetry_permutations": len(perms),
        "selected_input_pairwise_rmsd_A":
            manifest["selected_pairwise_heavy_atom_rmsd_A"],
        "targets": {},
    }

    for target, cfg in TARGETS.items():
        residues, nam = read_receptor(os.path.join(ROOT, cfg["receptor_pdb"]))
        rows = []
        poses = []
        for conf in conformers:
            slug = conf["slug"]
            d = os.path.join(BASE, "results", target, slug)
            energies = json.load(open(os.path.join(d, "energies.json")))
            xyz, types, mapped = parse_top_pose(os.path.join(d, "poses.pdbqt"))
            assert xyz.shape == (34, 3), (target, slug, xyz.shape)
            if mapped:
                got = [ad_element.get(t, "?") for t in types]
                assert got == symbols, (target, slug, got, symbols)
            poses.append(xyz)
            contacts = sorted(
                k for k, pts in residues.items()
                if min_dist(xyz, pts) <= CONTACT_CUTOFF)
            row = {
                "index": conf["index"], "slug": slug,
                "input_relative_energy_kcal_mol":
                    conf["relative_energy_kcal_mol"],
                "top_affinity": float(energies[0]["affinity"]),
                "all_affinities": [float(e["affinity"]) for e in energies],
                "centroid": xyz.mean(0).tolist(),
                "contacts_4p5A": contacts,
            }
            if nam is not None:
                row["nam_min_dist_A"] = min_dist(xyz, nam)
            rows.append(row)

        scores = np.array([r["top_affinity"] for r in rows])
        orig_energies = json.load(open(os.path.join(
            ROOT, cfg["original_dir"], "energies.json")))
        orig_score = float(orig_energies[0]["affinity"])
        orig_xyz, orig_types, orig_mapped = parse_top_pose(os.path.join(
            ROOT, cfg["original_dir"], "poses.pdbqt"))
        orig_centroid = orig_xyz.mean(0)
        orig_contacts = sorted(
            k for k, pts in residues.items()
            if min_dist(orig_xyz, pts) <= CONTACT_CUTOFF)

        centroids = np.array([r["centroid"] for r in rows])
        centroid_mean = centroids.mean(0)
        centroid_rms_spread = float(np.sqrt(
            ((centroids - centroid_mean) ** 2).sum(1).mean()))
        pair_centroid = [float(np.linalg.norm(centroids[i] - centroids[j]))
                         for i, j in combinations(range(len(rows)), 2)]

        # Symmetry-corrected receptor-frame pairwise pose RMSD.
        n = len(poses)
        rmsd = np.zeros((n, n))
        for i, j in combinations(range(n), 2):
            best = min(float(np.sqrt(((poses[i] - poses[j][p]) ** 2)
                                     .sum(1).mean())) for p in perms)
            rmsd[i, j] = rmsd[j, i] = best
        pair_rmsd = rmsd[np.triu_indices(n, 1)]

        # RMSD of each conformer top pose to the original screen top pose.
        rmsd_to_orig = [
            min(float(np.sqrt(((poses[i] - orig_xyz[p]) ** 2).sum(1).mean()))
                for p in perms) for i in range(n)]
        for r, v in zip(rows, rmsd_to_orig):
            r["rmsd_to_original_top_pose_A"] = v
            r["centroid_dist_to_original_A"] = float(
                np.linalg.norm(np.array(r["centroid"]) - orig_centroid))

        # Hierarchical clustering (average linkage) at the cutoff.
        if pair_rmsd.max() > 0:
            labels = fcluster(linkage(squareform(rmsd), method="average"),
                              t=CLUSTER_CUTOFF, criterion="distance")
        else:
            labels = np.ones(n, dtype=int)
        clusters = defaultdict(list)
        for i, lab in enumerate(labels):
            clusters[int(lab)].append(i)
        cluster_list = sorted(clusters.values(), key=len, reverse=True)
        for ci, members in enumerate(cluster_list):
            for i in members:
                rows[i]["cluster"] = ci

        # Contact-profile stability.
        contact_sets = [set(r["contacts_4p5A"]) for r in rows]
        jaccards = []
        for i, j in combinations(range(n), 2):
            union = contact_sets[i] | contact_sets[j]
            jaccards.append(len(contact_sets[i] & contact_sets[j]) /
                            len(union) if union else 1.0)
        contact_freq = Counter()
        for s in contact_sets:
            contact_freq.update(s)
        common_contacts = {k: int(v) for k, v in contact_freq.most_common()
                           if v >= n // 2}

        target_out = {
            "label": cfg["label"],
            "original_top_affinity": orig_score,
            "original_contacts_4p5A": orig_contacts,
            "top_score_distribution": stats(scores),
            "score_minus_original": stats(scores - orig_score),
            "n_within_0p5_of_original": int((np.abs(scores - orig_score) <= 0.5).sum()),
            "n_within_1p0_of_original": int((np.abs(scores - orig_score) <= 1.0).sum()),
            "n_stronger_than_original": int((scores < orig_score).sum()),
            "centroid_rms_spread_A": centroid_rms_spread,
            "pairwise_centroid_distance_A": stats(pair_centroid),
            "pairwise_top_pose_rmsd_A": stats(pair_rmsd),
            "rmsd_to_original_top_pose_A": stats(rmsd_to_orig),
            "n_within_2A_of_original_pose": int((np.array(rmsd_to_orig) <= 2.0).sum()),
            "clusters_at_2A": [
                {"cluster": ci, "size": len(members),
                 "members": [rows[i]["slug"] for i in members],
                 "mean_top_affinity": float(np.mean(
                     [rows[i]["top_affinity"] for i in members]))}
                for ci, members in enumerate(cluster_list)],
            "dominant_cluster_fraction": len(cluster_list[0]) / n,
            "contact_jaccard_pairwise": stats(jaccards),
            "contacts_in_at_least_half": common_contacts,
            "rows": rows,
        }
        if nam is not None:
            nam_d = np.array([r["nam_min_dist_A"] for r in rows])
            target_out["nam_min_dist_A"] = stats(nam_d)
            target_out["nam_counts"] = {
                "lt_4A_nam_proximal": int((nam_d < 4.0).sum()),
                "ge_4A_nam_distal": int((nam_d >= 4.0).sum()),
                "lt_3p5A": int((nam_d < 3.5).sum()),
                "ge_6A": int((nam_d >= 6.0).sum()),
            }
            target_out["original_nam_min_dist_A"] = min_dist(orig_xyz, nam)
        out["targets"][target] = target_out

        print(f"\n{cfg['label']}: original {orig_score:.3f}; "
              f"20-conf mean {scores.mean():.3f} sd {scores.std(ddof=1):.3f} "
              f"range {scores.min():.3f}..{scores.max():.3f}")
        print(f"  centroid RMS spread {centroid_rms_spread:.2f} A; "
              f"pair pose RMSD median {np.median(pair_rmsd):.2f} A; "
              f"clusters {[len(c) for c in cluster_list]}; "
              f"contact Jaccard median {np.median(jaccards):.2f}")
        if nam is not None:
            print(f"  NAM dist median {np.median(nam_d):.2f} A "
                  f"range {nam_d.min():.2f}..{nam_d.max():.2f}; "
                  f"<4A {(nam_d < 4).sum()}/20, >=4A {(nam_d >= 4).sum()}/20; "
                  f"original {target_out['original_nam_min_dist_A']:.2f} A")

    with open(os.path.join(BASE, "results", "analysis.json"), "w") as fh:
        json.dump(out, fh, indent=2)
    print("\nwrote", os.path.join(BASE, "results", "analysis.json"))


if __name__ == "__main__":
    main()
