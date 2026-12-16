#!/usr/bin/env python3
"""Approved-drug expansion screens for BCL-xL (4QVX, 26 A box),
mTOR (4JT5, 20 A box), NAMPT (8DSC v3 rear channel, 20 A box) and
SIRT1 (4ZZJ allosteric site, 20 A box), following the AMPK precedent.

Library: ampk/expansion/data/library_ordered.json (ChEMBL max_phase=4,
salt-normalized parents, MW 200-600, logP <=5.5, Lipinski violations <=1,
AMPK existing-47 removed; order = AMPK pilot50 + shuffled remainder,
seed 20261214). Target-specific existing-library duplicates are removed
by constitution InChIKey block and normalized name; the first 1,200
remaining compounds are selected, so removals are backfilled from the
ordered remainder. Ligand PDBQTs prepared for AMPK are reused; any
missing ligand is prepared with the same ETKDGv3/MMFF-UFF/Meeko method.

Docking: nampt/scripts/dock.py, exhaustiveness 8, 9 poses, sequential,
per-compound timeout 1200 s, checkpointed result.json per compound.
BCL-xL box size 26 A is the user-approved protocol for that target;
mTOR box size 20 A. The protocol is not changed for failures/timeouts.

NAMPT note: decoy AUC 0.631 (weak discrimination) and the NAM-distance
functional classification was withdrawn; analysis records geometry only
(NAM-distal vs NAM-proximal-unresolved), never activation/inhibition.
SIRT1 note: direct activation and the STAC controls are contested, so
ranks are not activation evidence.

Usage:
  venv/bin/python scripts/expansion_targets.py build bclxl|mtor|nampt|sirt1
  venv/bin/python scripts/expansion_targets.py dock bclxl|mtor|nampt|sirt1 [--pilot|--limit N]
  venv/bin/python scripts/expansion_targets.py analyze bclxl|mtor|nampt|sirt1
"""
import argparse
import collections
import json
import math
import os
import re
import subprocess
import sys
import tempfile
import time

ROOT = os.path.expanduser("~/workspace/longevity-screening")
VENV_PY = os.path.join(ROOT, "venv/bin/python")
ORDERED = os.path.join(ROOT, "ampk/expansion/data/library_ordered.json")
AMPK_LIB = os.path.join(ROOT, "ampk/expansion/lib")

TARGETS = {
    "bclxl": {
        "label": "BCL-xL (4QVX)",
        "exp": os.path.join(ROOT, "bcl2/expansion"),
        "existing_lib": os.path.join(ROOT, "bcl2/lib/library.json"),
        "existing_results": os.path.join(ROOT, "bcl2/results/screen_4QVX/ranking.json"),
        "existing_poses_root": os.path.join(ROOT, "bcl2/results/screen_4QVX"),
        "receptor": os.path.join(ROOT, "bcl2/data/4QVX/receptor.pdbqt"),
        "receptor_pdb": os.path.join(ROOT, "bcl2/data/4QVX/receptor.pdb"),
        "box": os.path.join(ROOT, "bcl2/data/4QVX/box_center.txt"),
        "box_size": 26.0,
        "named": ["a-1155463", "wehi-539", "venetoclax", "a-1331852",
                  "navitoclax", "abt-737", "losartan",
                  "nordihydroguaiaretic_acid", "apigenin", "dasatinib",
                  "pioglitazone", "srt1720", "genistein"],
    },
    "mtor": {
        "label": "mTOR (4JT5)",
        "exp": os.path.join(ROOT, "mtor/expansion"),
        "existing_lib": os.path.join(ROOT, "mtor/lib/library.json"),
        "existing_results": os.path.join(ROOT, "mtor/results/screen_4JT5/summary_full.json"),
        "existing_poses_root": os.path.join(ROOT, "mtor/results/screen_4JT5"),
        "receptor": os.path.join(ROOT, "mtor/data/4JT5/receptor.pdbqt"),
        "receptor_pdb": os.path.join(ROOT, "mtor/data/4JT5/receptor.pdb"),
        "box": os.path.join(ROOT, "mtor/data/4JT5/box_center.txt"),
        "box_size": 20.0,
        "named": ["pp242", "bez235", "torin1", "torin2", "vistusertib",
                  "azd8055", "wye-354", "pi-103", "osi-027", "ku-0063794",
                  "sapanisertib", "gdc-0980", "srt1720", "dasatinib",
                  "genistein", "urolithin_a", "apigenin", "navitoclax",
                  "nordihydroguaiaretic_acid"],
    },
    "nampt": {
        "label": "NAMPT (8DSC v3 rear channel)",
        "exp": os.path.join(ROOT, "phase3/expansion"),
        "existing_lib": os.path.join(ROOT, "phase3/lib/library.json"),
        "existing_results": os.path.join(
            ROOT, "phase3/results/screen_8DSC/summary_full.json"),
        "existing_poses_root": os.path.join(
            ROOT, "phase3/results/screen_8DSC"),
        "receptor": os.path.join(ROOT, "phase3/data/8DSC/receptor_v3.pdbqt"),
        "receptor_pdb": os.path.join(ROOT, "phase3/data/8DSC/receptor_v3.pdb"),
        "box": os.path.join(ROOT, "phase3/data/8DSC/box_center.txt"),
        "box_size": 20.0,
        "named": ["kpt-9274", "srt1720", "np-a1-r", "cb30865",
                  "ursolic_acid", "ot-82", "stf-118804", "gne-618",
                  "losartan", "atorvastatin", "sbi-797812", "nat", "p7c3"],
    },
    "sirt1": {
        "label": "SIRT1 (4ZZJ allosteric site)",
        "exp": os.path.join(ROOT, "sirt1/expansion"),
        "existing_lib": os.path.join(ROOT, "sirt1/lib/library.json"),
        "existing_results": os.path.join(
            ROOT, "sirt1/results/screen_4ZZJ/summary.json"),
        "existing_poses_root": os.path.join(
            ROOT, "sirt1/results/screen_4ZZJ"),
        "receptor": os.path.join(ROOT, "sirt1/data/4ZZJ/receptor.pdbqt"),
        "receptor_pdb": os.path.join(ROOT, "sirt1/data/4ZZJ/receptor.pdb"),
        "box": os.path.join(ROOT, "sirt1/data/4ZZJ/box_center.txt"),
        "box_size": 20.0,
        "named": ["4tq", "srt1720", "srt2183", "srt2104", "resveratrol",
                  "piceatannol", "ursolic_acid", "navitoclax",
                  "dehydroepiandrosterone", "dasatinib",
                  "17alpha-estradiol", "simvastatin"],
    },
}
N_SELECT = 1200
PILOT_N = 50
TIMEOUT = 1200
TERMINAL = ("ok", "timeout", "prep_failed", "meeko_failed",
            "prep_timeout", "failed")


def norm_name(s):
    s = s.upper()
    s = re.sub(r"\b(HYDROCHLORIDE|HYDROBROMIDE|SULFATE|SULPHATE|PHOSPHATE|"
               r"MESYLATE|MALEATE|FUMARATE|TARTRATE|SODIUM|POTASSIUM|"
               r"CALCIUM|MONOHYDRATE|DIHYDRATE|TRIHYDRATE|HCL|HBR)\b", "", s)
    return re.sub(r"[^A-Z0-9]", "", s)


def constitution_key(smiles):
    from rdkit import Chem, RDLogger
    from rdkit.Chem.MolStandardize import rdMolStandardize
    RDLogger.DisableLog("rdApp.*")
    m = Chem.MolFromSmiles(smiles)
    if m is None:
        return None
    try:
        m = rdMolStandardize.Uncharger().uncharge(
            rdMolStandardize.FragmentParent(m))
    except Exception:
        m = max(Chem.GetMolFrags(m, asMols=True),
                key=lambda x: x.GetNumHeavyAtoms())
    try:
        return Chem.MolToInchiKey(m).split("-")[0]
    except Exception:
        return None


def build(target):
    cfg = TARGETS[target]
    ordered = json.load(open(ORDERED))["compounds"]
    existing = json.load(open(cfg["existing_lib"]))
    ex_const = {constitution_key(e["isomeric_smiles"]) for e in existing}
    ex_const.discard(None)
    ex_names = {norm_name(e["name"]) for e in existing}
    removed, kept = [], []
    for pos, c in enumerate(ordered, 1):
        reasons = []
        if c["inchikey"].split("-")[0] in ex_const:
            reasons.append("constitution_inchikey")
        if norm_name(c["name"]) in ex_names:
            reasons.append("normalized_name")
        if reasons:
            removed.append({"ordered_position": pos, "name": c["name"],
                            "chembl_id": c["chembl_id"], "reasons": reasons})
        else:
            kept.append(c)
    selected = kept[:N_SELECT]
    os.makedirs(os.path.join(cfg["exp"], "data"), exist_ok=True)
    manifest = {
        "target": target,
        "source": "ampk/expansion/data/library_ordered.json "
                  "(ChEMBL max_phase=4 approved drugs, AMPK expansion set)",
        "existing_library": os.path.relpath(cfg["existing_lib"], ROOT),
        "existing_n": len(existing),
        "ordered_n": len(ordered),
        "removed_duplicates": removed,
        "selected_n": len(selected),
        "selection_rule": "first 1200 in AMPK ordered list after removing "
                          "target existing-library duplicates "
                          "(constitution InChIKey block or normalized name); "
                          "removals backfilled from ordered remainder",
        "pilot": "first 50 selected (= AMPK pilot50 order; no duplicate "
                 "removal fell inside the first 50)",
        "box_size": cfg["box_size"],
        "receptor": os.path.relpath(cfg["receptor"], ROOT),
        "box_center_file": os.path.relpath(cfg["box"], ROOT),
        "ligand_prep": "AMPK expansion PDBQT reused when present; missing "
                       "ligands prepared ETKDGv3/MMFF-UFF/Meeko identically",
    }
    with open(os.path.join(cfg["exp"], "data/library_selected.json"), "w") as fh:
        json.dump({"manifest": manifest, "compounds": selected}, fh, indent=1)
    with open(os.path.join(cfg["exp"], "data/pilot50.json"), "w") as fh:
        json.dump({"note": manifest["pilot"],
                   "compounds": selected[:PILOT_N]}, fh, indent=1)
    print(target, "existing", len(existing), "removed", removed,
          "selected", len(selected))
    return selected


def load_selected(target):
    path = os.path.join(TARGETS[target]["exp"], "data/library_selected.json")
    if not os.path.exists(path):
        return build(target)
    return json.load(open(path))["compounds"]


def prep_one(cfg, entry):
    slug = entry["slug"]
    cached = os.path.join(AMPK_LIB, slug + ".pdbqt")
    if os.path.exists(cached) and os.path.getsize(cached) > 0:
        return cached, {"prep_status": "ok_cached_ampk", "prep_seconds": 0}
    lib = os.path.join(cfg["exp"], "lib")
    os.makedirs(lib, exist_ok=True)
    sdf = os.path.join(lib, slug + ".sdf")
    pdbqt = os.path.join(lib, slug + ".pdbqt")
    if os.path.exists(pdbqt) and os.path.getsize(pdbqt) > 0:
        return pdbqt, {"prep_status": "ok_cached", "prep_seconds": 0}
    t0 = time.time()
    code = f'''
from rdkit import Chem
from rdkit.Chem import AllChem
smi={entry["smiles"]!r}; out={sdf!r}
mol=Chem.MolFromSmiles(smi)
if mol is None: raise SystemExit("bad_smiles")
mol=Chem.AddHs(mol); ok=False
for seed in (42,1,7,123):
    p=AllChem.ETKDGv3(); p.randomSeed=seed; p.numThreads=1; p.useRandomCoords=True
    if AllChem.EmbedMolecule(mol,p)==0: ok=True; break
if not ok: raise SystemExit("embed_failed")
try:
    props=AllChem.MMFFGetMoleculeProperties(mol)
    if props is None: raise ValueError
    AllChem.MMFFOptimizeMolecule(mol,maxIters=500)
except Exception:
    AllChem.UFFOptimizeMolecule(mol,maxIters=500)
w=Chem.SDWriter(out); w.write(mol); w.close()
'''
    try:
        r = subprocess.run([VENV_PY, "-c", code], capture_output=True,
                           text=True, timeout=300)
        if r.returncode != 0:
            return None, {"prep_status": "prep_failed",
                          "prep_seconds": round(time.time() - t0, 1),
                          "error": (r.stdout + r.stderr)[-500:]}
        r = subprocess.run([os.path.join(ROOT, "venv/bin/mk_prepare_ligand.py"),
                            "-i", sdf, "-o", pdbqt],
                           capture_output=True, text=True, timeout=300)
        if r.returncode != 0 or not os.path.exists(pdbqt):
            return None, {"prep_status": "meeko_failed",
                          "prep_seconds": round(time.time() - t0, 1),
                          "error": (r.stdout + r.stderr)[-500:]}
    except subprocess.TimeoutExpired:
        return None, {"prep_status": "prep_timeout",
                      "prep_seconds": round(time.time() - t0, 1)}
    return pdbqt, {"prep_status": "ok",
                   "prep_seconds": round(time.time() - t0, 1)}


def base_rec(entry):
    return {k: entry.get(k) for k in
            ("name", "slug", "chembl_id", "smiles", "inchikey", "mw",
             "logp", "rotb", "heavy_atoms", "formula")}


def dock_one(target, entry):
    cfg = TARGETS[target]
    out_dir = os.path.join(cfg["exp"], "results/screen", entry["slug"])
    os.makedirs(out_dir, exist_ok=True)
    result_path = os.path.join(out_dir, "result.json")
    if os.path.exists(result_path):
        try:
            r = json.load(open(result_path))
            if r.get("status") in TERMINAL:
                return r
        except Exception:
            pass
    energies_path = os.path.join(out_dir, "energies.json")
    if os.path.exists(energies_path) and os.path.exists(
            os.path.join(out_dir, "poses.pdbqt")):
        energies = json.load(open(energies_path))
        rec = {**base_rec(entry), "status": "ok",
               "top_affinity": energies[0]["affinity"], "poses": energies,
               "n_poses": len(energies), "prep_seconds": None,
               "dock_seconds": None, "note": "recovered_from_energies"}
        json.dump(rec, open(result_path, "w"), indent=1)
        return rec
    ligand, prep = prep_one(cfg, entry)
    if ligand is None:
        rec = {**base_rec(entry), "status": prep["prep_status"],
               "prep_seconds": prep["prep_seconds"],
               "error": prep.get("error", "")}
        json.dump(rec, open(result_path, "w"), indent=1)
        return rec
    t0 = time.time()
    try:
        proc = subprocess.run(
            [VENV_PY, os.path.join(ROOT, "nampt/scripts/dock.py"),
             cfg["receptor"], ligand, cfg["box"], out_dir,
             "--box-size", str(cfg["box_size"])],
            capture_output=True, text=True, timeout=TIMEOUT)
        dt = time.time() - t0
        if proc.returncode != 0:
            rec = {"status": "failed",
                   "error": (proc.stdout + proc.stderr)[-1000:]}
        else:
            energies = json.load(open(energies_path))
            rec = {"status": "ok", "top_affinity": energies[0]["affinity"],
                   "poses": energies, "n_poses": len(energies)}
    except subprocess.TimeoutExpired:
        dt = time.time() - t0
        rec = {"status": "timeout"}
    rec = {**base_rec(entry), **rec,
           "prep_seconds": prep["prep_seconds"],
           "prep_status": prep["prep_status"],
           "dock_seconds": round(dt, 1)}
    json.dump(rec, open(result_path, "w"), indent=1)
    return rec


def write_summary(target, compounds):
    cfg = TARGETS[target]
    allres = []
    for c in compounds:
        p = os.path.join(cfg["exp"], "results/screen", c["slug"], "result.json")
        if os.path.exists(p):
            try:
                allres.append(json.load(open(p)))
            except Exception:
                pass
    path = os.path.join(cfg["exp"], "results/screen_summary.json")
    json.dump(allres, open(path, "w"), indent=1)
    return allres


def dock(target, pilot=False, limit=None):
    cfg = TARGETS[target]
    compounds = load_selected(target)
    todo = compounds[:PILOT_N] if pilot else compounds
    if limit:
        todo = todo[:limit]
    os.makedirs(os.path.join(cfg["exp"], "results/screen"), exist_ok=True)
    t_start = time.time()
    for i, c in enumerate(todo, 1):
        r = dock_one(target, c)
        print(f"[{i}/{len(todo)}] {r['slug']} {r.get('name')} {r['status']} "
              f"top={r.get('top_affinity')} dock={r.get('dock_seconds')}s "
              f"elapsed={time.time() - t_start:.0f}s", flush=True)
        if i % 10 == 0:
            write_summary(target, compounds)
    allres = write_summary(target, compounds)
    done = [r for r in allres if r["slug"] in {c["slug"] for c in todo}]
    counts = collections.Counter(r["status"] for r in done)
    secs = [r["dock_seconds"] for r in done
            if r.get("dock_seconds") is not None]
    stats = {"target": target, "n_todo": len(todo),
             "status_counts": dict(counts),
             "mean_dock_seconds": round(sum(secs) / len(secs), 1) if secs else None,
             "median_dock_seconds": sorted(secs)[len(secs) // 2] if secs else None,
             "max_dock_seconds": max(secs) if secs else None,
             "wall_seconds_this_run": round(time.time() - t_start)}
    name = "pilot_stats.json" if pilot else "screen_stats.json"
    json.dump(stats, open(os.path.join(cfg["exp"], "results", name), "w"),
              indent=1)
    print("DONE", stats, flush=True)


def pose_atoms(pdbqt):
    poses, cur = [], []
    for line in open(pdbqt):
        if line.startswith("MODEL"):
            cur = []
        elif line.startswith("ENDMDL"):
            if cur:
                poses.append(cur)
            cur = []
        elif line.startswith(("ATOM", "HETATM")):
            try:
                cur.append([float(line[30:38]), float(line[38:46]),
                            float(line[46:54])])
            except ValueError:
                p = line.split()
                cur.append([float(p[6]), float(p[7]), float(p[8])])
    if cur and not poses:
        poses.append(cur)
    return poses


def centroid(atoms):
    return [sum(a[i] for a in atoms) / len(atoms) for i in range(3)]


def receptor_residue_atoms(pdb_path):
    residues = collections.defaultdict(list)
    for line in open(pdb_path):
        if line.startswith(("ATOM", "HETATM")):
            try:
                res = int(line[22:26])
                xyz = [float(line[30:38]), float(line[38:46]),
                       float(line[46:54])]
            except ValueError:
                continue
            residues[res].append(xyz)
    return residues


def receptor_chain_residue_atoms(pdb_path):
    """(chain, resnum, resname) -> atoms; needed for NAMPT (chains A/B
    share residue numbers, NAM is NCA A1001)."""
    residues = collections.defaultdict(list)
    for line in open(pdb_path):
        if line.startswith(("ATOM", "HETATM")):
            try:
                key = (line[21], int(line[22:26]), line[17:20].strip())
                xyz = [float(line[30:38]), float(line[38:46]),
                       float(line[46:54])]
            except ValueError:
                continue
            residues[key].append(xyz)
    return residues


def consistency(target, cfg, poses_path, center, residues):
    poses = pose_atoms(poses_path)
    cents = [centroid(p) for p in poses]
    out = {"n_poses_file": len(poses),
           "top_pose_centroid_dist_to_center":
               round(math.dist(cents[0], center), 3) if cents else None}
    if target in ("bclxl", "sirt1"):
        within = sum(1 for c in cents if math.dist(c, cents[0]) <= 3.0)
        out["poses_within_3A_of_top_centroid"] = f"{within}/{len(cents)}"
        within5 = sum(1 for c in cents if math.dist(c, center) <= 5.0)
        out["poses_centroid_within_5A_of_center"] = f"{within5}/{len(cents)}"
    elif target == "nampt":
        within = sum(1 for c in cents if math.dist(c, cents[0]) <= 3.0)
        out["poses_within_3A_of_top_centroid"] = f"{within}/{len(cents)}"
        chain_res = receptor_chain_residue_atoms(cfg["receptor_pdb"])
        nam_atoms = chain_res.get(("A", 1001, "NCA"), [])

        def min_dist(atoms, ref):
            return min(math.dist(a, b) for a in atoms for b in ref)

        if poses and nam_atoms:
            d = min_dist(poses[0], nam_atoms)
            out["top_pose_nam_min_dist"] = round(d, 3)
            # Geometry only (v2 rule): functional labels were withdrawn
            # because known activator NAT is NAM-proximal too.
            out["nam_geometry"] = ("NAM-distal" if d >= 4.0
                                   else "NAM-proximal-unresolved")
            out["poses_nam_distal"] = (
                f"{sum(1 for p in poses if min_dist(p, nam_atoms) >= 4.0)}"
                f"/{len(poses)}")
        core = [188, 191, 219, 242, 275, 309, 189]
        contacts = []
        for r in core:
            atoms = [a for (ch, rn, _), aa in chain_res.items()
                     if ch == "A" and rn == r for a in aa]
            if atoms and poses and min_dist(poses[0], atoms) <= 4.5:
                contacts.append(r)
        out["top_pose_core_residue_contacts_chainA"] = contacts
    else:
        core = [2185, 2187, 2195, 2225, 2237, 2238, 2239, 2240,
                2345, 2356, 2357, 2358]

        def min_dist(atoms, res_atoms):
            return min(math.dist(a, b) for a in atoms for b in res_atoms)

        hinge = residues.get(2240, [])
        hinge_poses = sum(1 for p in poses
                          if hinge and min_dist(p, hinge) <= 4.5)
        out["hinge_val2240_contact_poses"] = f"{hinge_poses}/{len(poses)}"
        out["top_pose_hinge_min_dist"] = (
            round(min_dist(poses[0], hinge), 3) if hinge and poses else None)
        out["top_pose_core_residue_contacts"] = sum(
            1 for r in core
            if residues.get(r) and min_dist(poses[0], residues[r]) <= 4.5)
        within6 = sum(1 for c in cents if math.dist(c, center) <= 6.0)
        out["poses_centroid_within_6A_of_center"] = f"{within6}/{len(cents)}"
    return out


def analyze(target):
    cfg = TARGETS[target]
    sys.path.insert(0, os.path.join(ROOT, "scripts"))
    sys.path.insert(0, ROOT)
    from admet_triage import triage
    from scripts.rescore_vinardo import split_poses
    center = [float(x) for x in open(cfg["box"]).read().split()]
    residues = receptor_residue_atoms(cfg["receptor_pdb"])
    lib = {e["slug"]: e for e in json.load(open(cfg["existing_lib"]))}
    existing = json.load(open(cfg["existing_results"]))
    rows, existing_status = [], collections.Counter()
    for e in existing:
        existing_status[e.get("status")] += 1
        if e.get("status") != "ok":
            continue
        rows.append({
            "name": e["name"], "slug": e["slug"], "origin": "existing",
            "role": e.get("role"), "top_affinity": e["top_affinity"],
            "smiles": lib[e["slug"]]["isomeric_smiles"],
            "poses_path": os.path.join(cfg["existing_poses_root"],
                                       e["slug"], "poses.pdbqt")})
    selected = load_selected(target)
    status_counts = collections.Counter()
    failures = []
    for c in selected:
        p = os.path.join(cfg["exp"], "results/screen", c["slug"], "result.json")
        if not os.path.exists(p):
            status_counts["missing"] += 1
            failures.append({"slug": c["slug"], "name": c["name"],
                             "status": "missing"})
            continue
        r = json.load(open(p))
        status_counts[r["status"]] += 1
        if r["status"] != "ok":
            failures.append({"slug": c["slug"], "name": c["name"],
                             "status": r["status"],
                             "error_tail": (r.get("error") or "")[-300:]})
            continue
        rows.append({
            "name": c["name"], "slug": c["slug"], "origin": "expansion",
            "role": "approved_drug", "chembl_id": c["chembl_id"],
            "top_affinity": r["top_affinity"], "smiles": c["smiles"],
            "mw": c["mw"], "logp": c["logp"], "rotb": c["rotb"],
            "inchikey": c["inchikey"],
            "poses_path": os.path.join(cfg["exp"], "results/screen",
                                       c["slug"], "poses.pdbqt")})
    rows.sort(key=lambda x: x["top_affinity"])
    for i, r in enumerate(rows, 1):
        r["combined_rank"] = i
    named = set(cfg["named"])
    detail = [r for r in rows if r["combined_rank"] <= 40 or r["slug"] in named]

    from rdkit import Chem
    from rdkit.Chem import FilterCatalog
    flav = [Chem.MolFromSmarts(s) for s in [
        "O=c1cc(-c2ccccc2)oc2ccccc12",
        "O=c1c(O)c(-c2ccccc2)oc2ccccc12",
        "O=c1coc(-c2ccccc2)c2ccccc12",
        "O=C(/C=C/c1ccccc1)c1ccccc1"]]
    phenol = Chem.MolFromSmarts("c[OH]")
    pains = FilterCatalog.FilterCatalog(
        FilterCatalog.FilterCatalogParams(
            FilterCatalog.FilterCatalogParams.FilterCatalogs.PAINS))
    brenk = FilterCatalog.FilterCatalog(
        FilterCatalog.FilterCatalogParams(
            FilterCatalog.FilterCatalogParams.FilterCatalogs.BRENK))
    for r in detail:
        r.update(consistency(target, cfg, r["poses_path"], center, residues))
        ad = triage(r["name"], r["smiles"])
        r["admet"] = {k: ad[k] for k in
                      ("mw", "logp", "hbd", "hba", "tpsa", "rotb", "qed",
                       "lipinski_violations")}
        m = Chem.MolFromSmiles(r["smiles"])
        r["flavonoid_like"] = bool(
            m and any(m.HasSubstructMatch(p) for p in flav if p))
        r["phenol_oh_count"] = len(m.GetSubstructMatches(phenol)) if m else 0
        r["polyphenol_caution"] = bool(
            r["flavonoid_like"] or r["phenol_oh_count"] >= 3)
        r["pains_alerts"] = ([e.GetDescription() for e in pains.GetMatches(m)]
                             if m else [])
        r["brenk_alerts"] = ([e.GetDescription() for e in brenk.GetMatches(m)]
                             if m else [])
        heavy = m.GetNumHeavyAtoms() if m else None
        r["ligand_efficiency"] = (round(-r["top_affinity"] / heavy, 3)
                                  if heavy else None)

    from vina import Vina
    scorers = {}
    for sf in ("vina", "vinardo"):
        v = Vina(sf_name=sf, verbosity=0)
        v.set_receptor(cfg["receptor"])
        v.compute_vina_maps(center=center, box_size=[cfg["box_size"]] * 3)
        scorers[sf] = v
    with tempfile.TemporaryDirectory() as tmp:
        for r in detail:
            pf = split_poses(r["poses_path"], os.path.join(tmp, r["slug"]))
            for sf in ("vina", "vinardo"):
                scores = []
                for f in pf:
                    scorers[sf].set_ligand_from_file(f)
                    scores.append(round(float(scorers[sf].score()[0]), 3))
                r[f"{sf}_rescore_all_poses"] = scores
            r["vinardo_top_pose"] = r["vinardo_rescore_all_poses"][0]
            r["vinardo_best_pose"] = min(r["vinardo_rescore_all_poses"])
    for i, r in enumerate(sorted(detail, key=lambda x: x["vinardo_top_pose"]), 1):
        r["vinardo_rank_in_detail"] = i

    def clean(r):
        return {k: v for k, v in r.items() if k != "poses_path"}

    out = {"target": target, "box_size": cfg["box_size"], "center": center,
           "status_counts_expansion": dict(status_counts),
           "status_counts_existing": dict(existing_status),
           "n_expansion_selected": len(selected),
           "n_combined_ok": len(rows),
           "failures_expansion": failures,
           "ranking": [clean(r) for r in rows],
           "detail_top40_plus_refs": [clean(r) for r in detail]}
    path = os.path.join(cfg["exp"], "results/analysis.json")
    json.dump(out, open(path, "w"), indent=1)
    print(target, dict(status_counts), "existing", dict(existing_status),
          "combined ok", len(rows), "->", path)
    for r in rows[:30]:
        print(r["combined_rank"], r["origin"], r["name"], r["top_affinity"])
    print("named:")
    for r in rows:
        if r["slug"] in named:
            print(r["combined_rank"], r["name"], r["top_affinity"])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("command", choices=["build", "dock", "analyze"])
    ap.add_argument("target", choices=sorted(TARGETS))
    ap.add_argument("--pilot", action="store_true")
    ap.add_argument("--limit", type=int)
    args = ap.parse_args()
    if args.command == "build":
        build(args.target)
    elif args.command == "dock":
        dock(args.target, pilot=args.pilot, limit=args.limit)
    else:
        analyze(args.target)


if __name__ == "__main__":
    main()
