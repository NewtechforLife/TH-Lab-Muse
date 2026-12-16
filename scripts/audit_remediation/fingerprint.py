#!/usr/bin/env python3
"""Audit remediation item 3: interaction fingerprints.

For each saved top pose, list receptor residues with any heavy atom within
4.5 A (4.0 A sensitivity also recorded) of a ligand heavy atom, and
H-bond-like contacts (ligand N/O to receptor N/O within 3.5 A; geometry and
protonation not assessed, so these are proximity contacts only).

AMPK: candidates ozanimod / SRT1720 (+ apigenin, genistein for context) vs
known ADaM-site activators compound 991, A-769662, MK-8722, PF-739.
Core contacts = 991 n A-769662; consensus = contacted by >=3 of 4 activators.
BCL-xL: netarsudil vs A-1155463, WEHI-539, venetoclax.
"""
import json
import os
from collections import Counter

import numpy as np

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
OUT = os.path.join(ROOT, "audit_remediation", "results",
                   "interaction_fingerprints.json")

AD_TYPE_ELEMENT = {"C": "C", "A": "C", "N": "N", "NA": "N", "OA": "O",
                   "O": "O", "SA": "S", "S": "S", "F": "F", "CL": "Cl",
                   "BR": "Br", "I": "I", "HD": "H", "H": "H", "P": "P"}


def parse_receptor(path):
    atoms = []
    for line in open(path):
        if not line.startswith("ATOM"):
            continue
        element = line[76:78].strip() or line[12:16].strip()[0]
        if element == "H":
            continue
        atoms.append({
            "residue": f"{line[21]}{line[22:26].strip()}{line[17:20].strip()}",
            "chain": line[21],
            "resnum": int(line[22:26]),
            "resname": line[17:20].strip(),
            "atom": line[12:16].strip(),
            "element": element,
            "xyz": [float(line[30:38]), float(line[38:46]),
                    float(line[46:54])],
        })
    return atoms


def parse_top_pose(path):
    atoms = []
    in_first = False
    for line in open(path):
        if line.startswith("MODEL"):
            if in_first:
                break
            in_first = True
            continue
        if line.startswith("ENDMDL") and in_first:
            break
        if line.startswith(("ATOM", "HETATM")):
            ad_type = line.split()[-1].upper()
            element = AD_TYPE_ELEMENT.get(ad_type, ad_type)
            if element == "H":
                continue
            atoms.append({"element": element,
                          "xyz": [float(line[30:38]), float(line[38:46]),
                                  float(line[46:54])]})
    if not atoms:  # file without MODEL records: take all atoms
        for line in open(path):
            if line.startswith(("ATOM", "HETATM")):
                ad_type = line.split()[-1].upper()
                element = AD_TYPE_ELEMENT.get(ad_type, ad_type)
                if element != "H":
                    atoms.append({"element": element,
                                  "xyz": [float(line[30:38]),
                                          float(line[38:46]),
                                          float(line[46:54])]})
    return atoms


def fingerprint(receptor, ligand, cutoff=4.5):
    rec_xyz = np.array([a["xyz"] for a in receptor])
    lig_xyz = np.array([a["xyz"] for a in ligand])
    dist = np.linalg.norm(rec_xyz[:, None, :] - lig_xyz[None, :, :], axis=2)
    contacts = {}
    for i, atom in enumerate(receptor):
        d = float(dist[i].min())
        if d <= cutoff:
            prev = contacts.get(atom["residue"])
            if prev is None or d < prev["min_dist"]:
                contacts[atom["residue"]] = {
                    "chain": atom["chain"], "resnum": atom["resnum"],
                    "resname": atom["resname"], "min_dist": round(d, 2),
                    "closest_receptor_atom": atom["atom"]}
    hbond = {}
    for i, atom in enumerate(receptor):
        if atom["element"] not in ("N", "O"):
            continue
        for j, latom in enumerate(ligand):
            if latom["element"] in ("N", "O") and dist[i, j] <= 3.5:
                key = atom["residue"]
                if key not in hbond or dist[i, j] < hbond[key]["min_dist"]:
                    hbond[key] = {"min_dist": round(float(dist[i, j]), 2),
                                  "receptor_atom": atom["atom"],
                                  "ligand_element": latom["element"]}
    centroid = lig_xyz.mean(axis=0)
    return {"contacts_4p5A": contacts, "hbond_like_3p5A": hbond,
            "centroid": [round(float(x), 2) for x in centroid],
            "n_ligand_heavy_atoms": len(ligand)}


def jaccard(a, b):
    a, b = set(a), set(b)
    return len(a & b) / len(a | b) if a | b else 1.0


AMPK_POSES = {
    "compound_991": "ampk/results/screen_4CFE/compound_991/poses.pdbqt",
    "a-769662": "ampk/results/screen_4CFE/a-769662/poses.pdbqt",
    "mk-8722": "ampk/results/screen_4CFE/mk-8722/poses.pdbqt",
    "pf-739": "ampk/results/screen_4CFE/pf-739/poses.pdbqt",
    "ozanimod": "ampk/expansion/results/screen/chembl3707246/poses.pdbqt",
    "srt1720": "ampk/results/screen_4CFE/srt1720/poses.pdbqt",
    "apigenin": "ampk/results/screen_4CFE/apigenin/poses.pdbqt",
    "genistein": "ampk/results/screen_4CFE/genistein/poses.pdbqt",
    "netarsudil_ampk_pose":
        "ampk/expansion/results/screen/chembl4594250/poses.pdbqt",
}
BCLXL_POSES = {
    "a-1155463": "bcl2/results/screen_4QVX/a-1155463/poses.pdbqt",
    "wehi-539": "bcl2/results/screen_4QVX/wehi-539/poses.pdbqt",
    "venetoclax": "bcl2/results/screen_4QVX/venetoclax/poses.pdbqt",
    "netarsudil": "bcl2/expansion/results/screen/chembl4594250/poses.pdbqt",
}


def analyse(receptor_path, poses, activators, candidates, core_pair):
    receptor = parse_receptor(os.path.join(ROOT, receptor_path))
    fps = {}
    for name, rel in poses.items():
        path = os.path.join(ROOT, rel)
        if not os.path.exists(path):
            fps[name] = {"error": f"missing {rel}"}
            continue
        ligand = parse_top_pose(path)
        fp = fingerprint(receptor, ligand, 4.5)
        fp45 = set(fp["contacts_4p5A"])
        fp["contacts_4p0A"] = sorted(
            r for r, v in fp["contacts_4p5A"].items() if v["min_dist"] <= 4.0)
        fp["pose_path"] = rel
        fps[name] = fp
    core = set(fps[core_pair[0]]["contacts_4p5A"]) & \
        set(fps[core_pair[1]]["contacts_4p5A"])
    counter = Counter()
    for name in activators:
        counter.update(fps[name]["contacts_4p5A"].keys())
    consensus = {r for r, c in counter.items() if c >= 3}
    summary = {"core_pair": core_pair, "core_contacts": sorted(core),
               "activator_consensus_ge3of4": sorted(consensus),
               "activator_contact_counts": dict(sorted(counter.items()))}
    for name in activators + candidates:
        if "error" in fps.get(name, {}):
            continue
        contacts = set(fps[name]["contacts_4p5A"])
        summary[name] = {
            "n_contacts_4p5A": len(contacts),
            "contacts": sorted(contacts),
            "hbond_like": sorted(fps[name]["hbond_like_3p5A"]),
            "jaccard_vs_" + core_pair[0]:
                round(jaccard(contacts, fps[core_pair[0]]["contacts_4p5A"]), 3),
            "jaccard_vs_" + core_pair[1]:
                round(jaccard(contacts, fps[core_pair[1]]["contacts_4p5A"]), 3),
            "core_recall": f"{len(contacts & core)}/{len(core)}",
            "core_missing": sorted(core - contacts),
            "consensus_recall": f"{len(contacts & consensus)}/{len(consensus)}",
            "consensus_missing": sorted(consensus - contacts),
            "candidate_only_vs_core_pair_union": sorted(
                contacts - set(fps[core_pair[0]]["contacts_4p5A"])
                - set(fps[core_pair[1]]["contacts_4p5A"])),
            "centroid": fps[name]["centroid"],
        }
    return {"fingerprints": fps, "summary": summary}


def main():
    result = {
        "method": "heavy-atom contacts <=4.5 A from saved top poses; "
                  "H-bond-like = ligand N/O to receptor N/O <=3.5 A "
                  "(proximity only)",
        "ampk": analyse("ampk/data/4CFE/receptor.pdb", AMPK_POSES,
                        ["compound_991", "a-769662", "mk-8722", "pf-739"],
                        ["ozanimod", "srt1720", "apigenin", "genistein",
                         "netarsudil_ampk_pose"],
                        ("compound_991", "a-769662")),
        "bclxl": analyse("bcl2/data/4QVX/receptor.pdb", BCLXL_POSES,
                         ["a-1155463", "wehi-539", "venetoclax"],
                         ["netarsudil"],
                         ("a-1155463", "wehi-539")),
    }
    with open(OUT, "w") as fh:
        json.dump(result, fh, indent=1, ensure_ascii=False)
    for target in ("ampk", "bclxl"):
        s = result[target]["summary"]
        print(f"\n=== {target} core {s['core_pair']}: {s['core_contacts']}")
        print("consensus>=3:", s["activator_consensus_ge3of4"])
        for name, v in s.items():
            if isinstance(v, dict) and "n_contacts_4p5A" in v:
                print(name, "n", v["n_contacts_4p5A"],
                      "core", v["core_recall"], "missing", v["core_missing"],
                      "consensus", v["consensus_recall"],
                      "hbond", v["hbond_like"])
                print("   contacts", v["contacts"])


if __name__ == "__main__":
    main()
