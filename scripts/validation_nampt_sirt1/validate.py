#!/usr/bin/env python3
"""Validation of NAMPT/SIRT1 expansion candidates (abiraterone on both).

Same methods as ampk/new_candidates/scripts/validate.py: seed robustness
(11/23/47/101/202), 10 ETKDGv3+MMFF94 conformers with greedy RMSD spacing
(1.0 A, relaxed only if needed and recorded), MM-GBSA via scripts/mm_gbsa.py
(min_steps=20, MMFF94 charges) with target reference compounds recomputed in
the same batch. Checkpointed/resumable per docking and per MM-GBSA job.

Run from ~/workspace/longevity-screening/:
  venv/bin/python validation_nampt_sirt1/scripts/validate.py all
"""
import argparse
import importlib.util
import json
import os
import subprocess
import sys
import time
from collections import Counter, defaultdict
from itertools import combinations

import numpy as np

ROOT = os.path.expanduser("~/workspace/longevity-screening")
BASE = os.path.join(ROOT, "validation_nampt_sirt1")
VENV_PY = os.path.join(ROOT, "venv/bin/python")
SEEDS = [11, 23, 47, 101, 202]
N_CONFORMERS = 10
TIMEOUT = 1200

# reuse pose parsing / stats helpers from the AMPK validation script
_spec = importlib.util.spec_from_file_location(
    "ampk_validate", os.path.join(ROOT, "ampk/new_candidates/scripts/validate.py"))
_av = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(_av)
parse_poses = _av.parse_poses
read_receptor_residues = _av.read_receptor_residues
stats = _av.stats
AD_ELEMENT = _av.AD_ELEMENT

TARGETS = {
    "nampt": {
        "label": "NAMPT (8DSC v3 rear channel)",
        "receptor_pdbqt": "phase3/data/8DSC/receptor_v3.pdbqt",
        "receptor_pdb": "phase3/data/8DSC/receptor_v3.pdb",
        "box_file": "phase3/data/8DSC/box_center.txt",
        "box_size": 20.0,
        "center": (14.404, 1.381, -6.071),
        "expansion_root": "phase3/expansion/results/screen",
        "archived_mmgbsa": "results/mm_gbsa/nampt.json",
    },
    "sirt1": {
        "label": "SIRT1 (4ZZJ allosteric site)",
        "receptor_pdbqt": "sirt1/data/4ZZJ/receptor.pdbqt",
        "receptor_pdb": "sirt1/data/4ZZJ/receptor.pdb",
        "box_file": "sirt1/data/4ZZJ/box_center.txt",
        "box_size": 20.0,
        "center": (-0.558, 44.823, -0.327),
        "expansion_root": "sirt1/expansion/results/screen",
        "archived_mmgbsa": "results/mm_gbsa/sirt1.json",
    },
}

COMPOUNDS = {
    "aprepitant": {"name_ko": "아프레피탄트", "slug": "chembl1471",
                   "chembl_id": "CHEMBL1471"},
    "zuranolone": {"name_ko": "주라놀론", "slug": "chembl4105630",
                   "chembl_id": "CHEMBL4105630"},
    "abiraterone": {"name_ko": "아비라테론", "slug": "chembl254328",
                    "chembl_id": "CHEMBL254328"},
    "finasteride": {"name_ko": "피나스테리드", "slug": "chembl710",
                    "chembl_id": "CHEMBL710"},
    "doc_acetate": {"name_ko": "데속시코르티코스테론 아세테이트",
                    "slug": "chembl1200542",
                    "chembl_id": "CHEMBL1200542"},
}

# (target, compound, expansion combined rank, expansion top affinity)
JOBS = [
    ("nampt", "aprepitant", 2, -10.83),
    ("nampt", "zuranolone", 9, -10.311),
    ("nampt", "abiraterone", 12, -10.291),
    ("sirt1", "abiraterone", 3, -7.052),
    ("sirt1", "finasteride", 7, -6.649),
    ("sirt1", "doc_acetate", 13, -6.424),
]

for _t, _c, _rank, _top in JOBS:
    _slug = COMPOUNDS[_c]["slug"]
    _res = json.load(open(os.path.join(
        ROOT, TARGETS[_t]["expansion_root"], _slug, "result.json")))
    assert abs(_res["top_affinity"] - _top) < 1e-9, (_t, _c, _res["top_affinity"])
    if "smiles" in COMPOUNDS[_c]:
        assert COMPOUNDS[_c]["smiles"] == _res["smiles"], _c
    COMPOUNDS[_c]["smiles"] = _res["smiles"]
    COMPOUNDS[_c]["lib_pdbqt"] = os.path.join(
        ROOT, "ampk/expansion/lib", _slug + ".pdbqt")
    assert os.path.exists(COMPOUNDS[_c]["lib_pdbqt"]), _c


def job_dir(target, compound):
    return os.path.join(BASE, "results", target, compound)


def dock(target, ligand_pdbqt, out_dir, seed=None):
    cfg = TARGETS[target]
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
               os.path.join(ROOT, cfg["receptor_pdbqt"]), ligand_pdbqt,
               os.path.join(ROOT, cfg["box_file"]), out_dir,
               "--box-size", str(cfg["box_size"])]
    else:
        cmd = [VENV_PY, os.path.join(ROOT, "ampk/scripts/dock_seed.py"),
               os.path.join(ROOT, cfg["receptor_pdbqt"]), ligand_pdbqt,
               os.path.join(ROOT, cfg["box_file"]), out_dir,
               "--seed", str(seed), "--box-size", str(cfg["box_size"])]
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
    for target, compound, _rank, _top in JOBS:
        summary[f"{target}:{compound}"] = {}
        for seed in SEEDS:
            out_dir = os.path.join(job_dir(target, compound),
                                   "seed_robustness", f"seed_{seed}")
            rec = dock(target, COMPOUNDS[compound]["lib_pdbqt"], out_dir,
                       seed=seed)
            summary[f"{target}:{compound}"][str(seed)] = rec
            print(f"[seeds] {target} {compound} seed {seed}: {rec['status']}"
                  + (f" top {rec['top_affinity']:.3f}"
                     if rec["status"] == "ok" else ""), flush=True)
            with open(os.path.join(BASE, "results/seed_summary.json"), "w") as fh:
                json.dump(summary, fh, indent=2)
    return summary


def gen_conformers(key):
    """ETKDGv3 + MMFF94, greedy RMSD spacing selection of N_CONFORMERS.
    Identical to ampk/new_candidates validate.py (spacing relaxed only if
    1.0 A yields <10, and recorded)."""
    from rdkit import Chem
    from rdkit.Chem import AllChem

    cand = COMPOUNDS[key]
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

    def embed_and_select(n_pool, prune):
        mol = Chem.AddHs(Chem.MolFromSmiles(cand["smiles"]))
        params = AllChem.ETKDGv3()
        params.randomSeed = 20261216
        params.numThreads = 1
        params.useRandomCoords = True
        params.pruneRmsThresh = prune
        cids = list(AllChem.EmbedMultipleConfs(mol, n_pool, params))
        print(f"[conformers] {key}: embedded {len(cids)} "
              f"(pool {n_pool}, prune {prune})", flush=True)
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

        selected, spacing = [], 1.0
        for spacing in (1.0, 0.75, 0.5, 0.3):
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
        return mol, cids, selected, spacing, kabsch_rmsd

    mol, cids, selected, spacing, kabsch_rmsd = embed_and_select(500, 0.25)
    pool_note = "ETKDGv3 pool 500, pruneRmsThresh 0.25"
    if len(selected) < N_CONFORMERS:
        # rigid compound: denser pool so 10 conformers exist at all;
        # deviation recorded in the manifest and the report
        mol, cids, selected, spacing, kabsch_rmsd = embed_and_select(2000, 0.05)
        pool_note = ("ETKDGv3 pool 2000, pruneRmsThresh 0.05 "
                     "(standard pool 500/prune 0.25 gave <10 conformers "
                     "for this rigid compound; deviation recorded)")
    assert len(selected) == N_CONFORMERS, \
        f"{key}: only {len(selected)} conformers selected"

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
        "selection": pool_note + ", MMFF94 "
                     "minimization, greedy lowest-energy-first, "
                     f"heavy-atom RMSD > {spacing} A spacing"
                     + (" (1.0 A gave <10; spacing lowered and recorded)"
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
    manifests = {c: gen_conformers(c) for c in
                 sorted({compound for _t, compound, _r, _top in JOBS})}
    summary = {}
    for target, compound, _rank, _top in JOBS:
        summary[f"{target}:{compound}"] = {}
        for conf in manifests[compound]["conformers"]:
            out_dir = os.path.join(job_dir(target, compound), "conformers",
                                   conf["slug"])
            rec = dock(target, os.path.join(ROOT, conf["pdbqt"]), out_dir,
                       seed=None)
            summary[f"{target}:{compound}"][conf["slug"]] = rec
            print(f"[conformers] {target} {conf['slug']}: {rec['status']}"
                  + (f" top {rec['top_affinity']:.3f}"
                     if rec["status"] == "ok" else ""), flush=True)
            with open(os.path.join(BASE, "results/conformer_summary.json"),
                      "w") as fh:
                json.dump(summary, fh, indent=2)
    return summary


# MM-GBSA reference compounds recomputed in the same batch per target:
# (key, slug, name, role, vina_top, pose_path)
MMGBSA_REFS = {
    "nampt": [
        ("np-a1-r", "np-a1-r", "NP-A1-R", "reference_activator",
         -10.05, "phase3/results/screen_8DSC/np-a1-r/poses.pdbqt"),
        ("cb30865", "cb30865", "CB30865", "previous_consensus_candidate",
         -9.911, "phase3/results/screen_8DSC/cb30865/poses.pdbqt"),
        ("srt1720", "srt1720", "SRT1720", "previous_candidate",
         -10.197, "phase3/results/screen_8DSC/srt1720/poses.pdbqt"),
        ("kpt-9274", "kpt-9274", "KPT-9274", "known_inhibitor_reference",
         -11.039, "phase3/results/screen_8DSC/kpt-9274/poses.pdbqt"),
    ],
    "sirt1": [
        ("4tq", "4tq", "4TQ", "crystal_ligand_reference",
         -7.16, "sirt1/results/screen_4ZZJ/4tq/poses.pdbqt"),
        ("srt1720", "srt1720", "SRT1720", "stac_reference",
         -6.363, "sirt1/results/screen_4ZZJ/srt1720/poses.pdbqt"),
        ("srt2183", "srt2183", "SRT2183", "stac_reference",
         -6.239, "sirt1/results/screen_4ZZJ/srt2183/poses.pdbqt"),
        ("ursolic_acid", "ursolic_acid", "ursolic acid",
         "previous_candidate", -6.307,
         "sirt1/results/screen_4ZZJ/ursolic_acid/poses.pdbqt"),
    ],
}


def stage_mmgbsa():
    sys.path.insert(0, os.path.join(ROOT, "scripts"))
    import mm_gbsa as mg

    out_path = os.path.join(
        ROOT, "results/mm_gbsa/nampt_sirt1_new_candidates.json")
    done = {}
    if os.path.exists(out_path):
        done = {f"{d['target']}:{d['key']}": d
                for d in json.load(open(out_path)) if "dG_kcal" in d}

    jobs = []
    for target, compound, _rank, top in JOBS:
        slug = COMPOUNDS[compound]["slug"]
        jobs.append({
            "target": target, "key": compound, "slug": slug,
            "name": compound, "role": "new_candidate_expansion",
            "vina_top": top,
            "pose_path": os.path.join(
                ROOT, TARGETS[target]["expansion_root"], slug, "poses.pdbqt"),
        })
    for target, refs in MMGBSA_REFS.items():
        for key, slug, name, role, vina_top, pose in refs:
            jobs.append({
                "target": target, "key": key, "slug": slug, "name": name,
                "role": role, "vina_top": vina_top,
                "pose_path": os.path.join(ROOT, pose),
            })

    archived = {}
    for target, cfg in TARGETS.items():
        path = os.path.join(ROOT, cfg["archived_mmgbsa"])
        if os.path.exists(path):
            archived[target] = {d["slug"]: d for d in json.load(open(path))}

    mm = mg.Mmgbsa(charge_method="mmff94", max_min_steps=20)
    receptor_cache = {}
    results = []
    for job in jobs:
        jid = f"{job['target']}:{job['key']}"
        if jid in done:
            print(f"[mmgbsa] {jid}: cached, skip", flush=True)
            results.append(done[jid])
            continue
        cfg = TARGETS[job["target"]]
        if job["target"] not in receptor_cache:
            receptor_cache[job["target"]] = mg.prep_receptor(
                os.path.join(ROOT, cfg["receptor_pdb"]), cfg["center"], {})
            print(f"[mmgbsa] {job['target']} receptor ready, removed: "
                  f"{receptor_cache[job['target']][2] or 'none'}", flush=True)
        rec_topo, rec_pos, _removed = receptor_cache[job["target"]]
        try:
            mol, _smiles = mg.ligand_positions_from_pose(job["pose_path"], 1)
            off, used = mg.off_molecule(mol, "mmff94")
            dg, info = mm.dG(rec_topo, rec_pos, off, off.conformers[0])
            rec = {**{k: job[k] for k in
                      ("target", "key", "slug", "name", "role", "vina_top")},
                   "dG_kcal": round(dg, 2), "charge_method": used,
                   "min_steps": 20, "poses": {"1": round(dg, 2)}, **info}
            arch = archived.get(job["target"], {}).get(job["slug"])
            if arch and "dG_kcal" in arch:
                rec["archived_dG_kcal"] = arch["dG_kcal"]
            print(f"[mmgbsa] {jid}: dG={dg:.2f} kcal/mol", flush=True)
        except Exception as e:
            rec = {**{k: job[k] for k in
                      ("target", "key", "slug", "name", "role", "vina_top")},
                   "error": str(e)[:500]}
            print(f"[mmgbsa] {jid}: FAILED {e}", flush=True)
        results.append(rec)
        with open(out_path, "w") as fh:
            json.dump(results, fh, indent=1, ensure_ascii=False)
    with open(os.path.join(BASE, "results/mm_gbsa.json"), "w") as fh:
        json.dump(results, fh, indent=1, ensure_ascii=False)
    return results


def pose_metrics(target, compound, orig_top, pose_dirs, labels, residues):
    from rdkit import Chem
    from scipy.cluster.hierarchy import fcluster, linkage
    from scipy.spatial.distance import squareform

    cand = COMPOUNDS[compound]
    mol = Chem.MolFromSmiles(cand["smiles"])
    symbols = [a.GetSymbol() for a in mol.GetAtoms()]
    matches = mol.GetSubstructMatches(mol, uniquify=False, useChirality=False)
    perms = [np.array(m, dtype=int) for m in matches]
    center = np.array(TARGETS[target]["center"], dtype=float)
    hinge_pts = residues.get("VAL2240A") if target == "mtor" else None
    nam_pts = None
    if target == "nampt":
        # NAM (NCA A1001) heavy atoms from the receptor PDB; geometry only,
        # functional classification was withdrawn (v2 rule)
        pts = []
        for line in open(os.path.join(ROOT, TARGETS[target]["receptor_pdb"])):
            if line.startswith("HETATM") and line[17:20].strip() == "NCA":
                pts.append([float(line[30:38]), float(line[38:46]),
                            float(line[46:54])])
        nam_pts = np.array(pts, dtype=float)
        assert len(nam_pts) == 9, len(nam_pts)

    orig_dir = os.path.join(ROOT, TARGETS[target]["expansion_root"],
                            cand["slug"])
    orig_xyz = parse_poses(os.path.join(orig_dir, "poses.pdbqt"))[0][0]
    assert orig_xyz.shape == (len(symbols), 3), (target, compound)

    rows, poses = [], []
    for label, d in zip(labels, pose_dirs):
        energies = json.load(open(os.path.join(d, "energies.json")))
        parsed = parse_poses(os.path.join(d, "poses.pdbqt"))
        xyz, types, mapped = parsed[0]
        assert xyz.shape == (len(symbols), 3), (target, compound, label)
        if mapped:
            got = [AD_ELEMENT.get(t.upper(), "?") for t in types]
            assert got == symbols, (target, compound, label, got, symbols)
        poses.append(xyz)
        contacts = sorted(
            k for k, pts in residues.items()
            if float(np.sqrt(((xyz[:, None, :] - pts[None, :, :]) ** 2)
                             .sum(-1)).min()) <= 4.5)
        within5 = sum(1 for p_xyz, _, _ in parsed
                      if np.linalg.norm(p_xyz.mean(0) - center) <= 5.0)
        within6 = sum(1 for p_xyz, _, _ in parsed
                      if np.linalg.norm(p_xyz.mean(0) - center) <= 6.0)
        row = {
            "label": label,
            "top_affinity": float(energies[0]["affinity"]),
            "all_affinities": [float(e["affinity"]) for e in energies],
            "centroid": xyz.mean(0).tolist(),
            "centroid_dist_to_box_center_A":
                float(np.linalg.norm(xyz.mean(0) - center)),
            "poses_centroid_within_5A_of_center": f"{within5}/{len(parsed)}",
            "poses_centroid_within_6A_of_center": f"{within6}/{len(parsed)}",
            "contacts_4p5A": contacts,
            "rmsd_to_original_top_pose_A": min(
                float(np.sqrt(((xyz - orig_xyz[p]) ** 2).sum(1).mean()))
                for p in perms),
        }
        if nam_pts is not None:
            nam_dists = [
                float(np.sqrt(((p_xyz[:, None, :] - nam_pts[None, :, :]) ** 2)
                              .sum(-1)).min()) for p_xyz, _, _ in parsed]
            row["nam_min_dist_top_pose_A"] = nam_dists[0]
            row["nam_geometry_top_pose"] = (
                "NAM-distal" if nam_dists[0] >= 4.0
                else "NAM-proximal-unresolved")
            row["poses_nam_distal_ge4A"] = (
                f"{sum(1 for x in nam_dists if x >= 4.0)}/{len(nam_dists)}")
        if hinge_pts is not None:
            hinge_dists = [
                float(np.sqrt(((p_xyz[:, None, :] - hinge_pts[None, :, :]) ** 2)
                              .sum(-1)).min()) for p_xyz, _, _ in parsed]
            row["hinge_val2240_min_dist_top_pose_A"] = hinge_dists[0]
            row["hinge_val2240_contact_poses_le4p5A"] = (
                f"{sum(1 for x in hinge_dists if x <= 4.5)}/{len(hinge_dists)}")
        rows.append(row)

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
    centroids = np.array([r["centroid"] for r in rows])
    return {
        "symmetry_permutations": len(perms),
        "original_top_affinity": orig_top,
        "top_score_distribution": stats(scores),
        "n_stronger_than_original": int((scores < orig_top).sum()),
        "n_within_0p5_of_original": int((np.abs(scores - orig_top) <= 0.5).sum()),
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
        **({"nam_min_dist_top_pose_A": stats(
                [r["nam_min_dist_top_pose_A"] for r in rows]),
            "n_top_poses_nam_distal": int(sum(
                1 for r in rows if r["nam_min_dist_top_pose_A"] >= 4.0))}
           if nam_pts is not None else {}),
    }


def stage_analyze():
    out = {"protocol": {
               "seeds": SEEDS, "n_conformers_per_compound": N_CONFORMERS,
               "exhaustiveness": 8, "n_poses": 9,
               "targets": {t: {"label": c["label"], "box_size_A": c["box_size"],
                               "center": list(c["center"])}
                           for t, c in TARGETS.items()}},
           "jobs": {}}
    residues_by_target = {
        t: read_receptor_residues(os.path.join(ROOT, c["receptor_pdb"]))
        for t, c in TARGETS.items()}
    for target, compound, rank, top in JOBS:
        seed_dirs = [os.path.join(job_dir(target, compound),
                                  "seed_robustness", f"seed_{s}")
                     for s in SEEDS]
        manifest = json.load(open(os.path.join(
            BASE, "lib", compound, "conformers.json")))
        conf_dirs = [os.path.join(job_dir(target, compound), "conformers",
                                  c["slug"]) for c in manifest["conformers"]]
        entry = {
            "target": target, "compound": compound,
            "name_ko": COMPOUNDS[compound]["name_ko"],
            "slug": COMPOUNDS[compound]["slug"],
            "chembl_id": COMPOUNDS[compound]["chembl_id"],
            "smiles": COMPOUNDS[compound]["smiles"],
            "expansion_combined_rank": rank,
            "expansion_top_affinity": top,
            "seed_robustness": pose_metrics(
                target, compound, top, seed_dirs,
                [f"seed_{s}" for s in SEEDS], residues_by_target[target]),
            "conformer_input_diversity":
                manifest["selected_pairwise_heavy_atom_rmsd_A"],
            "conformer_spacing_A": manifest["spacing_A"],
            "conformer_consistency": pose_metrics(
                target, compound, top, conf_dirs,
                [c["slug"] for c in manifest["conformers"]],
                residues_by_target[target]),
        }
        out["jobs"][f"{target}:{compound}"] = entry
        s = entry["seed_robustness"]["top_score_distribution"]
        c = entry["conformer_consistency"]
        print(f"{target} {compound}: seeds mean {s['mean']:.3f} "
              f"range {s['range']:.3f} clusters "
              f"{[cl['size'] for cl in entry['seed_robustness']['clusters_at_2A']]}; "
              f"conformers mean {c['top_score_distribution']['mean']:.3f} "
              f"clusters {[cl['size'] for cl in c['clusters_at_2A']]} "
              f"pairRMSD med {c['pairwise_top_pose_rmsd_A']['median']:.2f} "
              f"jaccard med {c['contact_jaccard_pairwise']['median']:.2f}",
              flush=True)
    mm_path = os.path.join(
        ROOT, "results/mm_gbsa/nampt_sirt1_new_candidates.json")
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
    os.makedirs(os.path.join(BASE, "results"), exist_ok=True)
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
