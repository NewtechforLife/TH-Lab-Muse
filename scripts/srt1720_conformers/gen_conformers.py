#!/usr/bin/env python3
"""Generate 20 diverse SRT1720 free-base conformers.

Protocol follows the earlier supplementary multi-conformer work, with a larger
pool: ETKDGv3 embedding, MMFF94 minimization, then greedy lowest-energy-first
selection requiring heavy-atom RMSD > 1.0 A from every conformer already kept.
"""
import json
import os
import subprocess

import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem, rdMolDescriptors

ROOT = os.path.expanduser("~/workspace/longevity-screening")
OUT = os.path.join(ROOT, "srt1720_conformers", "lib")
VENV_BIN = os.path.join(ROOT, "venv", "bin")
N_REQUESTED = 500
N_KEEP = 20
RMSD_CUTOFF = 1.0
SEED = 20261212


def kabsch_rmsd(xyz, ref):
    c1 = xyz - xyz.mean(0)
    c2 = ref - ref.mean(0)
    h = c1.T @ c2
    u, _, vt = np.linalg.svd(h)
    d = np.sign(np.linalg.det(vt.T @ u.T))
    rot = vt.T @ np.diag([1, 1, d]) @ u.T
    aligned = c1 @ rot.T
    return float(np.sqrt(((aligned - c2) ** 2).sum(1).mean()))


def main():
    os.makedirs(OUT, exist_ok=True)
    original_path = os.path.join(ROOT, "phase3", "lib", "srt1720.sdf")
    original = Chem.SDMolSupplier(original_path, removeHs=False)[0]
    assert original is not None
    smiles = Chem.MolToSmiles(Chem.RemoveHs(original))
    formula = rdMolDescriptors.CalcMolFormula(original)
    assert formula == "C25H23N7OS", formula

    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    params = AllChem.ETKDGv3()
    params.randomSeed = SEED
    params.numThreads = 0
    params.useRandomCoords = True
    params.pruneRmsThresh = 0.25
    cids = list(AllChem.EmbedMultipleConfs(mol, N_REQUESTED, params))
    assert len(cids) >= N_KEEP
    print(f"embedded {len(cids)} conformers", flush=True)

    props = AllChem.MMFFGetMoleculeProperties(mol, mmffVariant="MMFF94")
    assert props is not None, "MMFF94 parameters unavailable"
    opt = AllChem.MMFFOptimizeMoleculeConfs(
        mol, numThreads=0, maxIters=500, mmffVariant="MMFF94")
    energies = np.array([x[1] for x in opt], dtype=float)
    converged = [int(x[0]) for x in opt]

    heavy = Chem.RemoveHs(mol)
    n = heavy.GetNumConformers()
    condensed = np.array(AllChem.GetConformerRMSMatrix(heavy), dtype=float)
    dist = np.zeros((n, n), dtype=float)
    idx = 0
    for i in range(n):
        for j in range(i + 1, n):
            dist[i, j] = dist[j, i] = condensed[idx]
            idx += 1

    # Conformer IDs are 0..n-1 here; use positions in the embedded list.
    order = list(np.argsort(energies))
    kept = []
    for i in order:
        if all(dist[i, k] > RMSD_CUTOFF for k in kept):
            kept.append(int(i))
        if len(kept) == N_KEEP:
            break
    assert len(kept) == N_KEEP, f"only {len(kept)} conformers passed RMSD cutoff"

    orig_heavy = Chem.RemoveHs(original)
    assert orig_heavy.GetNumAtoms() == heavy.GetNumAtoms()
    orig_xyz = np.array([list(orig_heavy.GetConformer().GetAtomPosition(i))
                         for i in range(orig_heavy.GetNumAtoms())], dtype=float)

    pair = dist[np.ix_(kept, kept)][np.triu_indices(N_KEEP, 1)]
    pool_pair = condensed
    records = []
    for out_i, pos in enumerate(kept):
        cid = cids[pos]
        conf = heavy.GetConformer(cid)
        xyz = np.array([list(conf.GetAtomPosition(j))
                        for j in range(heavy.GetNumAtoms())], dtype=float)
        sdf = os.path.join(OUT, f"srt1720_c{out_i:02d}.sdf")
        pdbqt = os.path.join(OUT, f"srt1720_c{out_i:02d}.pdbqt")
        writer = Chem.SDWriter(sdf)
        writer.SetKekulize(True)
        writer.write(mol, confId=cid)
        writer.close()
        proc = subprocess.run(
            [os.path.join(VENV_BIN, "mk_prepare_ligand.py"),
             "-i", sdf, "-o", pdbqt],
            capture_output=True, text=True)
        if proc.returncode != 0 or not os.path.exists(pdbqt):
            raise RuntimeError(
                f"Meeko failed for conformer {out_i}:\n{proc.stdout}\n{proc.stderr}")
        records.append({
            "index": out_i,
            "slug": f"srt1720_c{out_i:02d}",
            "source_conformer_id": int(cid),
            "mmff94_energy_kcal_mol": float(energies[pos]),
            "relative_energy_kcal_mol": float(energies[pos] - energies.min()),
            "mmff_converged_code": converged[pos],
            "rmsd_to_original_library_conformer_A": kabsch_rmsd(xyz, orig_xyz),
            "sdf": os.path.relpath(sdf, ROOT),
            "pdbqt": os.path.relpath(pdbqt, ROOT),
        })
        print(f"c{out_i:02d}: E={energies[pos]:.2f} "
              f"dE={energies[pos]-energies.min():.2f} "
              f"RMSD_orig={records[-1]['rmsd_to_original_library_conformer_A']:.2f}",
              flush=True)

    def stats(values):
        values = np.asarray(values, dtype=float)
        return {
            "min": float(values.min()),
            "q1": float(np.percentile(values, 25)),
            "median": float(np.median(values)),
            "mean": float(values.mean()),
            "q3": float(np.percentile(values, 75)),
            "max": float(values.max()),
            "sd_population": float(values.std(ddof=0)),
        }

    report = {
        "compound": "SRT1720 free base",
        "formula": formula,
        "smiles_from_original_library": smiles,
        "original_sdf": os.path.relpath(original_path, ROOT),
        "method": {
            "embedding": "RDKit ETKDGv3, useRandomCoords=True, pruneRmsThresh=0.25 A",
            "random_seed": SEED,
            "requested_conformers": N_REQUESTED,
            "embedded_conformers": len(cids),
            "minimization": "MMFF94, maxIters=500",
            "selection": "greedy lowest-energy-first; heavy-atom RMSD > 1.0 A to all kept",
            "kept_conformers": N_KEEP,
        },
        "pool_energy_kcal_mol": stats(energies),
        "pool_pairwise_heavy_atom_rmsd_A": stats(pool_pair),
        "selected_energy_kcal_mol": stats([r["mmff94_energy_kcal_mol"] for r in records]),
        "selected_relative_energy_kcal_mol": stats(
            [r["relative_energy_kcal_mol"] for r in records]),
        "selected_pairwise_heavy_atom_rmsd_A": stats(pair),
        "conformers": records,
    }
    with open(os.path.join(OUT, "conformers.json"), "w") as fh:
        json.dump(report, fh, indent=2)
    print("selected pairwise RMSD:", report["selected_pairwise_heavy_atom_rmsd_A"])
    print("wrote", os.path.join(OUT, "conformers.json"))


if __name__ == "__main__":
    main()
