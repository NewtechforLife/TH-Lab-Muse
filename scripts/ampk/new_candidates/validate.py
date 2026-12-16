#!/usr/bin/env python3
"""Validation of AMPK expansion new top candidates (ozanimod, eltrombopag,
tecovirimat) with the same methods used for earlier candidates.

Stages (checkpointed, resumable; run from ~/workspace/longevity-screening/):
  venv/bin/python ampk/new_candidates/scripts/validate.py seeds
  venv/bin/python ampk/new_candidates/scripts/validate.py conformers
  venv/bin/python ampk/new_candidates/scripts/validate.py mmgbsa
  venv/bin/python ampk/new_candidates/scripts/validate.py analyze

Protocol identical to the AMPK screen / expansion screen: receptor
ampk/data/4CFE/receptor.pdbqt, box center from box_center.txt, 20 A box,
exhaustiveness 8, 9 poses. Seed stage uses explicit seeds 11/23/47/101/202
(same as ampk/scripts/dock_seed_batch.py). Conformer stage: ETKDGv3 pool,
MMFF94 minimization, greedy lowest-energy selection with heavy-atom
RMSD > 1.0 A spacing (same as srt1720_conformers), 10 conformers per
compound (reduced from 20; ozanimod docking took 308 s in the expansion
screen, so 20 each would have dominated the budget). MM-GBSA reuses
scripts/mm_gbsa.py functions with min_steps=20, MMFF94 charges, and
recomputes compound 991 / SRT1720 alongside for consistency with
results/mm_gbsa/ampk.json.
"""
import argparse
import json
import os
import re
import subprocess
import sys
import time
from collections import Counter, defaultdict
from itertools import combinations

import numpy as np

ROOT = os.path.expanduser("~/workspace/longevity-screening")
BASE = os.path.join(ROOT, "ampk", "new_candidates")
VENV_PY = os.path.join(ROOT, "venv", "bin", "python")
RECEPTOR_PDBQT = os.path.join(ROOT, "ampk/data/4CFE/receptor.pdbqt")
RECEPTOR_PDB = os.path.join(ROOT, "ampk/data/4CFE/receptor.pdb")
BOX_FILE = os.path.join(ROOT, "ampk/data/4CFE/box_center.txt")
BOX_CENTER = (476.900, 42.270, 987.993)
SEEDS = [11, 23, 47, 101, 202]
N_CONFORMERS = 10
TIMEOUT = 1200

CANDIDATES = {
    "ozanimod": {
        "name_ko": "오자니모드",
        "slug": "chembl3707246",
        "chembl_id": "CHEMBL3707246",
        "expansion_rank": 8,
        "expansion_top": -9.887,
    },
    "eltrombopag": {
        "name_ko": "엘트롬보팍",
        "slug": "chembl461101",
        "chembl_id": "CHEMBL461101",
        "expansion_rank": 4,
        "expansion_top": -10.458,
    },
    "tecovirimat": {
        "name_ko": "테코비리마트",
        "slug": "chembl1257073",
        "chembl_id": "CHEMBL1257073",
        "expansion_rank": 16,
        "expansion_top": -9.553,
    },
}
for _k, _v in CANDIDATES.items():
    _res = json.load(open(os.path.join(
        ROOT, "ampk/expansion/results/screen", _v["slug"], "result.json")))
    _v["smiles"] = _res["smiles"]
    assert abs(_res["top_affinity"] - _v["expansion_top"]) < 1e-9, _k
    _v["lib_pdbqt"] = os.path.join(ROOT, "ampk/expansion/lib", _v["slug"] + ".pdbqt")
    _v["orig_dir"] = os.path.join(ROOT, "ampk/expansion/results/screen", _v["slug"])


def dock(ligand_pdbqt, out_dir, seed=None):
    """Dock with checkpoint; returns dict with status/top_affinity."""
    energies_path = os.path.join(out_dir, "energies.json")
    poses_path = os.path.join(out_dir, "poses.pdbqt")
    if os.path.exists(energies_path) and os.path.exists(poses_path) \
            and os.path.getsize(poses_path) > 0:
        try:
            energies = json.load(open(energies_path))
            if energies:
                return {"status": "ok", "top_affinity": energies[0]["affinity"],
                        "n_poses": len(energies), "note": "checkpoint"}
        except Exception:
            pass
    os.makedirs(out_dir, exist_ok=True)
    if seed is None:
        cmd = [VENV_PY, os.path.join(ROOT, "nampt/scripts/dock.py"),
               RECEPTOR_PDBQT, ligand_pdbqt, BOX_FILE, out_dir]
    else:
        cmd = [VENV_PY, os.path.join(ROOT, "ampk/scripts/dock_seed.py"),
               RECEPTOR_PDBQT, ligand_pdbqt, BOX_FILE, out_dir,
               "--seed", str(seed)]
    t0 = time.time()
    try:
        proc = subprocess.run(cmd, cwd=ROOT, capture_output=True, text=True,
                              timeout=TIMEOUT)
    except subprocess.TimeoutExpired:
        return {"status": "timeout", "seconds": round(time.time() - t0, 1)}
    dt = round(time.time() - t0, 1)
    if proc.returncode != 0 or not os.path.exists(energies_path):
        return {"status": "failed", "seconds": dt,
                "stdout_tail": proc.stdout[-1500:],
                "stderr_tail": proc.stderr[-1500:]}
    energies = json.load(open(energies_path))
    return {"status": "ok", "top_affinity": energies[0]["affinity"],
            "n_poses": len(energies), "seconds": dt}


def stage_seeds():
    summary = {}
    for key, cand in CANDIDATES.items():
        summary[key] = {}
        for seed in SEEDS:
            out_dir = os.path.join(BASE, "results/seed_robustness", key,
                                   f"seed_{seed}")
            rec = dock(cand["lib_pdbqt"], out_dir, seed=seed)
            summary[key][str(seed)] = rec
            print(f"[seeds] {key} seed {seed}: {rec['status']}"
                  + (f" top {rec['top_affinity']:.3f}" if rec["status"] == "ok" else ""),
                  flush=True)
            with open(os.path.join(BASE, "results/seed_summary.json"), "w") as fh:
                json.dump(summary, fh, indent=2)
    return summary


def gen_conformers(key, cand):
    """ETKDGv3 + MMFF94, greedy RMSD>1.0A selection of N_CONFORMERS."""
    from rdkit import Chem
    from rdkit.Chem import AllChem

    lib_dir = os.path.join(BASE, "lib", key)
    os.makedirs(lib_dir, exist_ok=True)
    manifest_path = os.path.join(lib_dir, "conformers.json")
    if os.path.exists(manifest_path):
        manifest = json.load(open(manifest_path))
        if len(manifest["conformers"]) == N_CONFORMERS and all(
                os.path.exists(os.path.join(ROOT, c["pdbqt"]))
                for c in manifest["conformers"]):
            print(f"[conformers] {key}: checkpoint manifest", flush=True)
            return manifest

    mol = Chem.AddHs(Chem.MolFromSmiles(cand["smiles"]))
    params = AllChem.ETKDGv3()
    params.randomSeed = 20261214
    params.numThreads = 1
    params.useRandomCoords = True
    params.pruneRmsThresh = 0.25
    cids = list(AllChem.EmbedMultipleConfs(mol, 500, params))
    print(f"[conformers] {key}: embedded {len(cids)}", flush=True)
    props = AllChem.MMFFGetMoleculeProperties(mol, mmffVariant="MMFF94")
    assert props is not None, f"{key}: MMFF94 unavailable"
    opt = AllChem.MMFFOptimizeMoleculeConfs(
        mol, numThreads=1, maxIters=500, mmffVariant="MMFF94")
    energies = np.array([x[1] for x in opt], dtype=float)
    order = np.argsort(energies)

    def heavy_xyz(cid):
        conf = mol.GetConformer(cid)
        return np.array([list(conf.GetAtomPosition(i))
                         for i, a in enumerate(mol.GetAtoms())
                         if a.GetAtomicNum() > 1], dtype=float)

    def kabsch_rmsd(xyz, ref):
        c1 = xyz - xyz.mean(0)
        c2 = ref - ref.mean(0)
        h = c1.T @ c2
        u, _, vt = np.linalg.svd(h)
        d = np.sign(np.linalg.det(vt.T @ u.T))
        rot = vt.T @ np.diag([1, 1, d]) @ u.T
        aligned = c1 @ rot.T
        return float(np.sqrt(((aligned - c2) ** 2).sum(1).mean()))

    selected = []  # (cid, xyz, energy)
    spacing = 1.0
    for spacing in (1.0, 0.75, 0.5):
        selected = []
        for idx in order:
            cid = cids[idx]
            xyz = heavy_xyz(cid)
            if all(kabsch_rmsd(xyz, s[1]) > spacing for s in selected):
                selected.append((cid, xyz, float(energies[idx])))
            if len(selected) >= N_CONFORMERS:
                break
        if len(selected) >= N_CONFORMERS:
            break
    print(f"[conformers] {key}: selected {len(selected)} "
          f"at RMSD>{spacing} A spacing", flush=True)
    assert len(selected) == N_CONFORMERS, \
        f"{key}: only {len(selected)} conformers pass RMSD>1.0 spacing"

    pair = [kabsch_rmsd(selected[i][1], selected[j][1])
            for i, j in combinations(range(len(selected)), 2)]
    e_min = min(s[2] for s in selected)
    conformers = []
    for i, (cid, xyz, energy) in enumerate(selected, start=1):
        slug = f"{key}_conf{i:02d}"
        sdf = os.path.join(lib_dir, slug + ".sdf")
        pdbqt = os.path.join(lib_dir, slug + ".pdbqt")
        single = Chem.Mol(mol)
        single.RemoveAllConformers()
        single.AddConformer(Chem.Conformer(mol.GetConformer(cid)), assignId=True)
        writer = Chem.SDWriter(sdf)
        writer.write(single)
        writer.close()
        proc = subprocess.run(
            [os.path.join(ROOT, "venv/bin/mk_prepare_ligand.py"),
             "-i", sdf, "-o", pdbqt],
            capture_output=True, text=True, timeout=300)
        assert proc.returncode == 0 and os.path.exists(pdbqt), \
            f"{key} conf{i}: meeko failed {proc.stdout[-500:]} {proc.stderr[-500:]}"
        conformers.append({
            "index": i, "slug": slug,
            "sdf": os.path.relpath(sdf, ROOT),
            "pdbqt": os.path.relpath(pdbqt, ROOT),
            "mmff94_energy_kcal_mol": energy,
            "relative_energy_kcal_mol": energy - e_min,
        })
    manifest = {
        "compound": key, "smiles": cand["smiles"],
        "n_embedded_after_prune": len(cids),
        "n_selected": len(conformers),
        "selection": "ETKDGv3 pool 500, pruneRmsThresh 0.25, MMFF94 "
                     "minimization, greedy lowest-energy-first, "
                     f"heavy-atom RMSD > {spacing} A spacing"
                     + (" (1.0 A gave <10 for this rigid compound; "
                        "spacing lowered and recorded)"
                        if spacing < 1.0 else ""),
        "spacing_A": spacing,
        "selected_pairwise_heavy_atom_rmsd_A": {
            "min": float(np.min(pair)), "median": float(np.median(pair)),
            "max": float(np.max(pair))},
        "conformers": conformers,
    }
    with open(manifest_path, "w") as fh:
        json.dump(manifest, fh, indent=2)
    return manifest


def stage_conformers():
    summary = {}
    for key, cand in CANDIDATES.items():
        manifest = gen_conformers(key, cand)
        summary[key] = {}
        for conf in manifest["conformers"]:
            out_dir = os.path.join(BASE, "results/conformers", key, conf["slug"])
            rec = dock(os.path.join(ROOT, conf["pdbqt"]), out_dir, seed=None)
            summary[key][conf["slug"]] = rec
            print(f"[conformers] {conf['slug']}: {rec['status']}"
                  + (f" top {rec['top_affinity']:.3f}" if rec["status"] == "ok" else ""),
                  flush=True)
            with open(os.path.join(BASE, "results/conformer_summary.json"), "w") as fh:
                json.dump(summary, fh, indent=2)
    return summary


def stage_mmgbsa():
    sys.path.insert(0, os.path.join(ROOT, "scripts"))
    import mm_gbsa as mg

    jobs = []
    for key, cand in CANDIDATES.items():
        jobs.append({
            "key": key, "slug": cand["slug"], "name": key,
            "role": "new_candidate_expansion",
            "vina_top": cand["expansion_top"],
            "pose_path": os.path.join(cand["orig_dir"], "poses.pdbqt"),
        })
    jobs.append({
        "key": "compound_991", "slug": "compound_991", "name": "compound 991",
        "role": "reference_activator", "vina_top": -11.026,
        "pose_path": os.path.join(ROOT, "ampk/results/screen_4CFE/compound_991/poses.pdbqt"),
    })
    jobs.append({
        "key": "srt1720", "slug": "srt1720", "name": "SRT1720",
        "role": "previous_consensus_candidate", "vina_top": -8.998,
        "pose_path": os.path.join(ROOT, "ampk/results/screen_4CFE/srt1720/poses.pdbqt"),
    })

    out_path = os.path.join(ROOT, "results/mm_gbsa/ampk_new_candidates.json")
    done = {}
    if os.path.exists(out_path):
        done = {d["key"]: d for d in json.load(open(out_path)) if "dG_kcal" in d}
    cached = {d["slug"]: d for d in json.load(
        open(os.path.join(ROOT, "results/mm_gbsa/ampk.json")))}

    mm = mg.Mmgbsa(charge_method="mmff94", max_min_steps=20)
    rec_topo, rec_pos, removed = mg.prep_receptor(RECEPTOR_PDB, BOX_CENTER, {})
    print(f"[mmgbsa] receptor ready, removed: {removed or 'none'}", flush=True)
    results = []
    for job in jobs:
        if job["key"] in done:
            print(f"[mmgbsa] {job['key']}: cached, skip", flush=True)
            results.append(done[job["key"]])
            continue
        try:
            mol, smiles = mg.ligand_positions_from_pose(job["pose_path"], 1)
            off, used = mg.off_molecule(mol, "mmff94")
            dg, info = mm.dG(rec_topo, rec_pos, off, off.conformers[0])
            rec = {**{k: job[k] for k in ("key", "slug", "name", "role", "vina_top")},
                   "dG_kcal": round(dg, 2), "charge_method": used,
                   "min_steps": 20, "poses": {"1": round(dg, 2)}, **info}
            if job["slug"] in cached:
                rec["cached_ampk_json_dG_kcal"] = cached[job["slug"]]["dG_kcal"]
            print(f"[mmgbsa] {job['key']}: dG={dg:.2f} kcal/mol", flush=True)
        except Exception as e:
            rec = {**{k: job[k] for k in ("key", "slug", "name", "role", "vina_top")},
                   "error": str(e)[:300]}
            print(f"[mmgbsa] {job['key']}: FAILED {e}", flush=True)
        results.append(rec)
        with open(out_path, "w") as fh:
            json.dump(results, fh, indent=1, ensure_ascii=False)
    with open(os.path.join(BASE, "results/mm_gbsa.json"), "w") as fh:
        json.dump(results, fh, indent=1, ensure_ascii=False)
    return results


# --------------------------------------------------------------- analysis
AD_ELEMENT = {"C": "C", "A": "C", "N": "N", "NA": "N", "OA": "O", "O": "O",
              "SA": "S", "S": "S", "F": "F", "CL": "Cl", "BR": "Br", "I": "I"}


def parse_poses(path):
    """All models: heavy-atom coords ordered by SMILES atom index."""
    models, cur, idx_pairs = [], None, []
    for line in open(path):
        if line.startswith("MODEL"):
            cur = {}
            models.append(cur)
            idx_pairs = []
            continue
        if line.startswith("ENDMDL"):
            cur = None
            continue
        if cur is None:
            continue
        if line.startswith("REMARK SMILES IDX"):
            nums = [int(x) for x in re.findall(r"\d+", line.split("IDX", 1)[1])]
            idx_pairs.extend(zip(nums[0::2], nums[1::2]))
            cur["__idx_pairs__"] = idx_pairs
        elif line.startswith(("ATOM", "HETATM")):
            ad_type = line.split()[-1]
            if ad_type in ("HD", "H", "CG0", "G0"):
                continue
            serial = int(line[6:11])
            xyz = [float(line[30:38]), float(line[38:46]), float(line[46:54])]
            cur[serial] = (xyz, ad_type)
    out = []
    for atoms in models:
        pairs = atoms.pop("__idx_pairs__", [])
        if pairs:
            ordered = [atoms[s][0] for _, s in sorted(pairs)]
            types = [atoms[s][1] for _, s in sorted(pairs)]
        else:
            serials = sorted(atoms)
            ordered = [atoms[s][0] for s in serials]
            types = [atoms[s][1] for s in serials]
        out.append((np.array(ordered, dtype=float), types, bool(pairs)))
    return out


def read_receptor_residues(path):
    residues = {}
    for line in open(path):
        if not line.startswith("ATOM"):
            continue
        element = line[76:78].strip() or line[12:16].strip()[0]
        if element == "H":
            continue
        key = f"{line[17:20].strip()}{line[22:26].strip()}{line[21].strip() or '-'}"
        residues.setdefault(key, []).append(
            [float(line[30:38]), float(line[38:46]), float(line[46:54])])
    return {k: np.array(v, dtype=float) for k, v in residues.items()}


def stats(values):
    v = np.asarray(values, dtype=float)
    return {"n": int(len(v)), "mean": float(v.mean()),
            "sd_sample": float(v.std(ddof=1)) if len(v) > 1 else 0.0,
            "median": float(np.median(v)), "min": float(v.min()),
            "max": float(v.max()), "range": float(v.max() - v.min())}


def pose_metrics(key, cand, pose_dirs, labels, residues, ref_centroid):
    """Score/pose consistency metrics for a set of docked top poses."""
    from rdkit import Chem
    from scipy.cluster.hierarchy import fcluster, linkage
    from scipy.spatial.distance import squareform

    mol = Chem.MolFromSmiles(cand["smiles"])
    symbols = [a.GetSymbol() for a in mol.GetAtoms()]
    matches = mol.GetSubstructMatches(mol, uniquify=False, useChirality=False)
    perms = [np.array(m, dtype=int) for m in matches]

    orig_poses = parse_poses(os.path.join(cand["orig_dir"], "poses.pdbqt"))
    orig_xyz = orig_poses[0][0]
    assert orig_xyz.shape == (len(symbols), 3), (key, orig_xyz.shape, len(symbols))

    rows, poses = [], []
    for label, d in zip(labels, pose_dirs):
        energies = json.load(open(os.path.join(d, "energies.json")))
        parsed = parse_poses(os.path.join(d, "poses.pdbqt"))
        xyz, types, mapped = parsed[0]
        assert xyz.shape == (len(symbols), 3), (key, label, xyz.shape)
        if mapped:
            got = [AD_ELEMENT.get(t.upper(), "?") for t in types]
            assert got == symbols, (key, label, got, symbols)
        poses.append(xyz)
        contacts = sorted(
            k for k, pts in residues.items()
            if float(np.sqrt(((xyz[:, None, :] - pts[None, :, :]) ** 2)
                             .sum(-1)).min()) <= 4.5)
        # all-pose pocket consistency (991 centroid within 5 A), as in screen
        within = sum(1 for p_xyz, _, _ in parsed
                     if np.linalg.norm(p_xyz.mean(0) - ref_centroid) <= 5.0)
        rows.append({
            "label": label,
            "top_affinity": float(energies[0]["affinity"]),
            "all_affinities": [float(e["affinity"]) for e in energies],
            "centroid": xyz.mean(0).tolist(),
            "centroid_dist_to_991_A": float(np.linalg.norm(xyz.mean(0) - ref_centroid)),
            "poses_within_5A_of_991": f"{within}/{len(parsed)}",
            "contacts_4p5A": contacts,
            "rmsd_to_original_top_pose_A": min(
                float(np.sqrt(((xyz - orig_xyz[p]) ** 2).sum(1).mean()))
                for p in perms),
        })

    n = len(poses)
    rmsd = np.zeros((n, n))
    for i, j in combinations(range(n), 2):
        best = min(float(np.sqrt(((poses[i] - poses[j][p]) ** 2).sum(1).mean()))
                   for p in perms)
        rmsd[i, j] = rmsd[j, i] = best
    pair_rmsd = rmsd[np.triu_indices(n, 1)] if n > 1 else np.array([0.0])
    if pair_rmsd.max() > 0:
        labels_c = fcluster(linkage(squareform(rmsd), method="average"),
                            t=2.0, criterion="distance")
    else:
        labels_c = np.ones(n, dtype=int)
    clusters = defaultdict(list)
    for i, lab in enumerate(labels_c):
        clusters[int(lab)].append(i)
    cluster_list = sorted(clusters.values(), key=len, reverse=True)
    for ci, members in enumerate(cluster_list):
        for i in members:
            rows[i]["cluster"] = ci

    contact_sets = [set(r["contacts_4p5A"]) for r in rows]
    jaccards = []
    for i, j in combinations(range(n), 2):
        union = contact_sets[i] | contact_sets[j]
        jaccards.append(len(contact_sets[i] & contact_sets[j]) / len(union)
                        if union else 1.0)
    contact_freq = Counter()
    for s in contact_sets:
        contact_freq.update(s)

    scores = np.array([r["top_affinity"] for r in rows])
    orig_score = cand["expansion_top"]
    centroids = np.array([r["centroid"] for r in rows])
    return {
        "symmetry_permutations": len(perms),
        "original_top_affinity": orig_score,
        "top_score_distribution": stats(scores),
        "n_stronger_than_original": int((scores < orig_score).sum()),
        "n_within_0p5_of_original": int((np.abs(scores - orig_score) <= 0.5).sum()),
        "centroid_rms_spread_A": float(np.sqrt(
            ((centroids - centroids.mean(0)) ** 2).sum(1).mean())),
        "pairwise_top_pose_rmsd_A": stats(pair_rmsd),
        "rmsd_to_original_top_pose_A": stats(
            [r["rmsd_to_original_top_pose_A"] for r in rows]),
        "n_within_2A_of_original_pose": int(sum(
            1 for r in rows if r["rmsd_to_original_top_pose_A"] <= 2.0)),
        "clusters_at_2A": [
            {"cluster": ci, "size": len(members),
             "members": [rows[i]["label"] for i in members],
             "mean_top_affinity": float(np.mean(
                 [rows[i]["top_affinity"] for i in members]))}
            for ci, members in enumerate(cluster_list)],
        "dominant_cluster_fraction": len(cluster_list[0]) / n,
        "contact_jaccard_pairwise": stats(jaccards) if jaccards else None,
        "contacts_in_at_least_half": {k: int(v) for k, v in
                                      contact_freq.most_common() if v >= n / 2},
        "rows": rows,
    }


def stage_analyze():
    residues = read_receptor_residues(RECEPTOR_PDB)
    ref_poses = parse_poses(os.path.join(
        ROOT, "ampk/results/screen_4CFE/compound_991/poses.pdbqt"))
    ref_centroid = ref_poses[0][0].mean(0)
    out = {"protocol": {
               "receptor": "ampk/data/4CFE/receptor.pdbqt",
               "box_center": list(BOX_CENTER), "box_size_A": 20,
               "exhaustiveness": 8, "n_poses": 9, "seeds": SEEDS,
               "n_conformers_per_compound": N_CONFORMERS,
               "conformer_note": "10 instead of SRT1720's 20 (ozanimod "
                                 "docking 308 s in expansion screen)"},
           "candidates": {}}
    for key, cand in CANDIDATES.items():
        seed_dirs = [os.path.join(BASE, "results/seed_robustness", key,
                                  f"seed_{s}") for s in SEEDS]
        manifest = json.load(open(os.path.join(BASE, "lib", key, "conformers.json")))
        conf_dirs = [os.path.join(BASE, "results/conformers", key, c["slug"])
                     for c in manifest["conformers"]]
        entry = {
            "name_ko": cand["name_ko"], "slug": cand["slug"],
            "chembl_id": cand["chembl_id"], "smiles": cand["smiles"],
            "expansion_rank_of_1242": cand["expansion_rank"],
            "expansion_top_affinity": cand["expansion_top"],
            "seed_robustness": pose_metrics(
                key, cand, seed_dirs, [f"seed_{s}" for s in SEEDS],
                residues, ref_centroid),
            "conformer_input_diversity": manifest["selected_pairwise_heavy_atom_rmsd_A"],
            "conformer_consistency": pose_metrics(
                key, cand, conf_dirs, [c["slug"] for c in manifest["conformers"]],
                residues, ref_centroid),
        }
        out["candidates"][key] = entry
        s = entry["seed_robustness"]["top_score_distribution"]
        c = entry["conformer_consistency"]
        print(f"{key}: seeds mean {s['mean']:.3f} range {s['range']:.3f} "
              f"clusters {[cl['size'] for cl in entry['seed_robustness']['clusters_at_2A']]}; "
              f"conformers mean {c['top_score_distribution']['mean']:.3f} "
              f"clusters {[cl['size'] for cl in c['clusters_at_2A']]} "
              f"pairRMSD med {c['pairwise_top_pose_rmsd_A']['median']:.2f} "
              f"jaccard med {c['contact_jaccard_pairwise']['median']:.2f}",
              flush=True)
    mm_path = os.path.join(ROOT, "results/mm_gbsa/ampk_new_candidates.json")
    if os.path.exists(mm_path):
        out["mm_gbsa"] = json.load(open(mm_path))
    with open(os.path.join(BASE, "results/analysis.json"), "w") as fh:
        json.dump(out, fh, indent=2, ensure_ascii=False)
    print("wrote", os.path.join(BASE, "results/analysis.json"))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("stage", choices=["seeds", "conformers", "mmgbsa",
                                      "analyze", "all"])
    args = ap.parse_args()
    t0 = time.time()
    if args.stage in ("seeds", "all"):
        stage_seeds()
    if args.stage in ("conformers", "all"):
        stage_conformers()
    if args.stage in ("mmgbsa", "all"):
        stage_mmgbsa()
    if args.stage in ("analyze", "all"):
        stage_analyze()
    print(f"done {args.stage} in {time.time() - t0:.0f}s")


if __name__ == "__main__":
    main()
