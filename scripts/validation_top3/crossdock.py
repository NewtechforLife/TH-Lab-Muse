#!/usr/bin/env python3
"""Top-3 hypothesis additional validation: cross-docking to alternative
receptor structures + BCL-2 selectivity counter-screen.

Structures (chosen after RCSB verification 2026-12-16):
  AMPK ADaM site: 6C9H (alpha1/beta/gamma + R34 hydroxamic-acid activator,
    2.65 A), 6B1U (alpha2/beta/gamma + CG7 imidazopyridine activator,
    2.77 A). Original screen used 4CFE (alpha2 + compound 991, 3.02 A).
  BCL-xL BH3 groove: 4TUH (compound 38H, 1.8 A). Original: 4QVX (2.1 A).
  BCL-2 BH3 groove (selectivity counter-screen): 6O0K (venetoclax, 1.62 A).

Protocol mirrors original screens: receptor = ATOM records of chains
contacting the crystal ligand (AMPK alpha+beta), mk_prepare_receptor
--allow_bad_res, box center = crystal ligand centroid, AMPK 20 A box,
BCL-xL/BCL-2 26 A box (user-approved size for BCL-xL; venetoclax span
exceeds 20 A), exhaustiveness 8, 9 poses, seed 42 (recorded; original
screens used Vina default seeding).

Gate: redock crystal ligand (crystal conformer input, bond orders from
RCSB chemcomp SMILES template). Strict pass = top-pose symmetry-corrected
RMSD <= 2.0 A. Structures failing the gate are excluded from
interpretation per task instruction.

Stages: prep | dock | analyze   (checkpointed, resumable)
Run from ~/workspace/longevity-screening/ with venv/bin/python.
"""
import json
import os
import subprocess
import sys
import time
import urllib.request

import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem, Descriptors
from spyrmsd import rmsd as spyrmsd_rmsd
from vina import Vina

ROOT = os.path.expanduser("~/workspace/longevity-screening")
BASE = os.path.join(ROOT, "validation_top3")
VENV_BIN = os.path.join(ROOT, "venv", "bin")

STRUCTURES = {
    "6C9H": dict(target="AMPK", chains=("A", "B"), lig="R34", lig_chain="A",
                 lig_resseq=601, box=20.0, resolution=2.65,
                 note="alpha1 (original 4CFE is alpha2); R34 = hydroxamic "
                      "acid analog of compound 991 at ADaM site"),
    "6B1U": dict(target="AMPK", chains=("C", "D"), lig="CG7", lig_chain="C",
                 lig_resseq=602, box=20.0, resolution=2.77,
                 note="alpha2; CG7 imidazopyridine activator at ADaM site; "
                      "second heterotrimer (C/D/E) used, CG7 single copy"),
    "4TUH": dict(target="BCL-xL", chains=("A",), lig="38H", lig_chain="A",
                 lig_resseq=301, box=26.0, resolution=1.8,
                 note="BCL-xL + compound 10 (38H) in BH3 groove"),
    "6O0K": dict(target="BCL-2", chains=("A",), lig="LBM", lig_chain="A",
                 lig_resseq=301, box=26.0, resolution=1.62,
                 note="BCL-2 + venetoclax (LBM, altloc A) in BH3 groove"),
}

# compound -> existing prepared pdbqt (same inputs as original screens)
COMPOUNDS = {
    "ozanimod": "ampk/expansion/lib/chembl3707246.pdbqt",
    "srt1720": "ampk/lib/srt1720.pdbqt",
    "compound_991": "ampk/lib/compound_991.pdbqt",
    "a-769662": "ampk/lib/a-769662.pdbqt",
    "netarsudil": "ampk/expansion/lib/chembl4594250.pdbqt",
    "a-1155463": "bcl2/lib/a-1155463.pdbqt",
    "venetoclax": "bcl2/lib/venetoclax.pdbqt",
}

DOCK_PLAN = {
    "6C9H": ["ozanimod", "srt1720", "compound_991", "a-769662"],
    "6B1U": ["ozanimod", "srt1720", "compound_991", "a-769662"],
    "4TUH": ["netarsudil", "a-1155463", "venetoclax"],
    "6O0K": ["netarsudil", "a-1155463", "venetoclax"],
}

TYPE_TO_ELEMENT = {
    "C": "C", "A": "C", "CG0": "C", "G0": "C", "OA": "O", "OS": "O",
    "N": "N", "NA": "N", "NS": "N", "HD": "H", "H": "H", "F": "F",
    "Cl": "Cl", "Br": "Br", "I": "I", "S": "S", "SA": "S", "P": "P",
}


def chemcomp_smiles(comp_id):
    url = f"https://data.rcsb.org/rest/v1/core/chemcomp/{comp_id}"
    d = json.load(urllib.request.urlopen(url, timeout=30))
    for desc in d.get("pdbx_chem_comp_descriptor", []):
        if desc.get("type") == "SMILES_CANONICAL":
            return desc["descriptor"], d["chem_comp"].get("formula")
    raise RuntimeError(f"no SMILES for {comp_id}")


def prep_structure(pid, cfg):
    outdir = os.path.join(BASE, "data", pid)
    os.makedirs(outdir, exist_ok=True)
    meta_path = os.path.join(outdir, "meta.json")
    if os.path.exists(meta_path):
        print(pid, "already prepared")
        return json.load(open(meta_path))
    src = os.path.join(BASE, "data", pid + ".pdb")
    rec, lig = [], []
    for line in open(src):
        alt = line[16] if len(line) > 16 else " "
        if alt not in (" ", "A"):
            continue
        if line.startswith("ATOM") and line[21] in cfg["chains"]:
            rec.append(line)
        if (line.startswith("HETATM")
                and line[17:20].strip() == cfg["lig"]
                and line[21] == cfg["lig_chain"]
                and int(line[22:26]) == cfg["lig_resseq"]):
            lig.append(line)
    assert lig, f"{pid}: crystal ligand not found"
    with open(os.path.join(outdir, "receptor.pdb"), "w") as fh:
        fh.writelines(rec)
    lig_pdb = os.path.join(outdir, "crystal_ligand.pdb")
    with open(lig_pdb, "w") as fh:
        fh.writelines(lig)
    coords = [(float(l[30:38]), float(l[38:46]), float(l[46:54]))
              for l in lig]
    center = [sum(c[i] for c in coords) / len(coords) for i in range(3)]
    span = [max(c[i] for c in coords) - min(c[i] for c in coords)
            for i in range(3)]
    smiles, formula = chemcomp_smiles(cfg["lig"])
    template = Chem.MolFromSmiles(smiles)
    pdb_mol = Chem.MolFromPDBFile(lig_pdb, removeHs=False, sanitize=False)
    mol = AllChem.AssignBondOrdersFromTemplate(template, pdb_mol)
    Chem.SanitizeMol(mol)
    mol = Chem.AddHs(mol)
    sdf = os.path.join(outdir, "crystal_ligand.sdf")
    w = Chem.SDWriter(sdf)
    w.write(mol)
    w.close()
    for cmd in (
        [os.path.join(VENV_BIN, "mk_prepare_ligand.py"), "-i", sdf,
         "-o", os.path.join(outdir, "crystal_ligand.pdbqt")],
        [os.path.join(VENV_BIN, "mk_prepare_receptor.py"),
         "-i", os.path.join(outdir, "receptor.pdb"),
         "-o", os.path.join(outdir, "receptor"),
         "-p", os.path.join(outdir, "receptor.pdbqt"),
         "-j", os.path.join(outdir, "receptor.json"), "--allow_bad_res",
         "--default_altloc", "A"],
    ):
        proc = subprocess.run(cmd, capture_output=True, text=True)
        if proc.returncode != 0:
            print(proc.stdout[-2000:], proc.stderr[-2000:])
            raise SystemExit(f"{pid} prep failed: {cmd[0]}")
    meta = dict(pdb=pid, **{k: cfg[k] for k in
                            ("target", "lig", "box", "resolution", "note")},
                chains=list(cfg["chains"]),
                receptor_atoms=len(rec), ligand_heavy_atoms=len(lig),
                ligand_smiles=smiles, ligand_formula=formula,
                box_center=[round(c, 3) for c in center],
                ligand_span=[round(s, 2) for s in span])
    json.dump(meta, open(meta_path, "w"), indent=1)
    print(pid, "prepared; center", meta["box_center"], "span", meta["ligand_span"],
          "lig heavy", len(lig))
    return meta


def dock_one(pid, cfg, name, ligand_pdbqt):
    outdir = os.path.join(BASE, "results", "crossdock", pid, name)
    os.makedirs(outdir, exist_ok=True)
    res_path = os.path.join(outdir, "result.json")
    if os.path.exists(res_path):
        return json.load(open(res_path))
    meta = json.load(open(os.path.join(BASE, "data", pid, "meta.json")))
    t0 = time.time()
    v = Vina(seed=42, verbosity=0)
    v.set_receptor(os.path.join(BASE, "data", pid, "receptor.pdbqt"))
    v.set_ligand_from_file(ligand_pdbqt)
    v.compute_vina_maps(center=meta["box_center"],
                        box_size=[cfg["box"]] * 3)
    v.dock(exhaustiveness=8, n_poses=9)
    energies = v.energies(n_poses=9)
    poses_path = os.path.join(outdir, "poses.pdbqt")
    v.write_poses(poses_path, n_poses=9, overwrite=True)
    affs = [float(e[0]) for e in energies]
    res = dict(structure=pid, compound=name, status="ok",
               top_affinity=affs[0], pose_affinities=affs,
               dock_seconds=round(time.time() - t0, 1))
    json.dump(res, open(res_path, "w"), indent=1)
    print(pid, name, "top", affs[0], f"{res['dock_seconds']}s", flush=True)
    return res


def parse_pdbqt_atoms_from_lines(lines):
    atoms = []
    for line in lines:
        if line.startswith(("ATOM", "HETATM")):
            atoms.append((TYPE_TO_ELEMENT[line.split()[-1]],
                          float(line[30:38]), float(line[38:46]),
                          float(line[46:54])))
    return atoms


def gate_rmsd(pid):
    """Symmetry-corrected RMSD of gate poses vs crystal ligand."""
    ddir = os.path.join(BASE, "data", pid)
    crystal = []
    for line in open(os.path.join(ddir, "crystal_ligand.pdb")):
        if line.startswith("HETATM"):
            elem = (line[76:78].strip() or line[12:16].strip()[0]).capitalize()
            if elem != "H":
                crystal.append((elem, float(line[30:38]),
                                float(line[38:46]), float(line[46:54])))
    crystal_xyz = np.array([[a[1], a[2], a[3]] for a in crystal])
    crystal_elems = [a[0] for a in crystal]
    inp = parse_pdbqt_atoms_from_lines(
        open(os.path.join(ddir, "crystal_ligand.pdbqt")).readlines())
    kept, perm = [], []
    for i, (elem, x, y, z) in enumerate(inp):
        if elem == "H":
            continue
        d = np.sqrt(((crystal_xyz - [x, y, z]) ** 2).sum(axis=1))
        d = np.where(np.array([e == elem for e in crystal_elems]), d, np.inf)
        j = int(np.argmin(d))
        assert d[j] < 0.05, f"{pid} input pdbqt mismatch {d[j]}"
        if j in perm:
            continue
        kept.append(i)
        perm.append(j)
    assert len(perm) == len(crystal), (pid, len(perm), len(crystal))
    ref = Chem.MolFromMolFile(os.path.join(ddir, "crystal_ligand.sdf"),
                              removeHs=True, sanitize=True)
    assert ref.GetNumAtoms() == len(crystal)
    adj = np.zeros((len(crystal), len(crystal)), dtype=int)
    for b in ref.GetBonds():
        adj[b.GetBeginAtomIdx(), b.GetEndAtomIdx()] = 1
        adj[b.GetEndAtomIdx(), b.GetBeginAtomIdx()] = 1
    atomic_nums = np.array([a.GetAtomicNum() for a in ref.GetAtoms()])
    # ref SDF atom order == crystal PDB order (template assignment keeps it)
    poses, current = [], []
    for line in open(os.path.join(BASE, "results", "crossdock", pid,
                                  "gate", "poses.pdbqt")):
        if line.startswith("MODEL"):
            current = []
        elif line.startswith("ENDMDL"):
            poses.append(current)
        elif line.startswith(("ATOM", "HETATM")):
            current.append(line)
    rmsds = []
    for lines in poses:
        atoms = parse_pdbqt_atoms_from_lines(lines)
        xyz = np.zeros_like(crystal_xyz)
        for pdbqt_idx, crystal_idx in zip(kept, perm):
            xyz[crystal_idx] = atoms[pdbqt_idx][1:]
        r = spyrmsd_rmsd.symmrmsd(crystal_xyz, xyz, atomic_nums, atomic_nums,
                                  adj, adj)
        rmsds.append(round(float(r), 3))
    return rmsds


def main():
    stage = sys.argv[1]
    if stage == "prep":
        for pid, cfg in STRUCTURES.items():
            prep_structure(pid, cfg)
    elif stage == "dock":
        for pid, cfg in STRUCTURES.items():
            prep_structure(pid, cfg)
            dock_one(pid, cfg, "gate",
                     os.path.join(BASE, "data", pid, "crystal_ligand.pdbqt"))
            for name in DOCK_PLAN[pid]:
                dock_one(pid, cfg, name, os.path.join(ROOT, COMPOUNDS[name]))
    elif stage == "analyze":
        out = {}
        for pid, cfg in STRUCTURES.items():
            meta = json.load(open(os.path.join(BASE, "data", pid, "meta.json")))
            gate = json.load(open(os.path.join(
                BASE, "results", "crossdock", pid, "gate", "result.json")))
            rmsds = gate_rmsd(pid)
            entry = dict(meta=meta, gate_top_affinity=gate["top_affinity"],
                         gate_pose_rmsds=rmsds,
                         gate_top_rmsd=rmsds[0], gate_best_rmsd=min(rmsds),
                         gate_strict_pass=bool(rmsds[0] <= 2.0),
                         compounds={})
            for name in DOCK_PLAN[pid]:
                r = json.load(open(os.path.join(
                    BASE, "results", "crossdock", pid, name, "result.json")))
                entry["compounds"][name] = r["top_affinity"]
            out[pid] = entry
            print(pid, "gate top RMSD", rmsds[0], "best", min(rmsds),
                  "pass", entry["gate_strict_pass"], entry["compounds"])
        json.dump(out, open(os.path.join(BASE, "results",
                                         "crossdock.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
