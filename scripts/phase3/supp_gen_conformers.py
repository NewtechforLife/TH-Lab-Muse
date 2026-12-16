#!/usr/bin/env python3
"""Supplementary: multi-conformer generation for 5 compounds.

For each slug, read the library SDF (same protonation/tautomer as phase 3),
generate 60 ETKDGv3 conformers, MMFF-minimize (UFF fallback), then greedily
pick up to 5 diverse conformers (RMSD > 1.0 A to all previously kept,
lowest-energy first). Writes supp_lib/<slug>_c<i>.sdf + .pdbqt (Meeko)
and supp_lib/conformers.json (energies, cluster sizes, RMSD to the
original phase-3 conformer).

Run from phase3/ with the venv python.
"""
import json
import os
import subprocess
import sys

import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem, rdMolAlign

VENV_BIN = os.path.expanduser("~/workspace/longevity-screening/venv/bin")
SLUGS = ["srt1720", "cb30865", "ursolic_acid", "np-a1-r", "nat"]
N_GEN = 60
RMSD_CUTOFF = 1.0
N_KEEP = 5


def mol_from_sdf(path):
    suppl = Chem.SDMolSupplier(path, removeHs=False)
    m = suppl[0]
    assert m is not None
    return m


def main():
    os.makedirs("supp_lib", exist_ok=True)
    report = {}
    for slug in SLUGS:
        lib_mol = mol_from_sdf(f"lib/{slug}.sdf")
        smi = Chem.MolToSmiles(Chem.RemoveHs(lib_mol))
        mol = Chem.MolFromSmiles(smi)
        mol = Chem.AddHs(mol)
        params = AllChem.ETKDGv3()
        params.randomSeed = 42
        params.numThreads = 1
        params.useRandomCoords = True
        cids = list(AllChem.EmbedMultipleConfs(mol, N_GEN, params))
        print(f"{slug}: embedded {len(cids)} conformers", flush=True)
        energies = []
        for cid in cids:
            try:
                props = AllChem.MMFFGetMoleculeProperties(mol, mmffVariant="MMFF94")
                if props is not None:
                    ff = AllChem.MMFFGetMoleculeForceField(mol, props, confId=cid)
                    e = ff.CalcEnergy()
                    AllChem.MMFFOptimizeMolecule(mol, confId=cid, maxIters=500)
                    e = ff.CalcEnergy()
                else:
                    raise ValueError("no MMFF")
            except Exception:
                ff = AllChem.UFFGetMoleculeForceField(mol, confId=cid)
                e = ff.CalcEnergy()
                AllChem.UFFOptimizeMolecule(mol, confId=cid, maxIters=500)
                e = ff.CalcEnergy()
            energies.append((cid, e))
        energies.sort(key=lambda t: t[1])
        # greedy diversity selection on heavy atoms
        heavy = Chem.RemoveHs(mol)
        # align all confs to first (lowest energy) for RMSD matrix stability
        kept = []
        kept_cids = []
        rms = AllChem.GetConformerRMSMatrix(heavy)
        # GetConformerRMSMatrix returns condensed upper-triangle list
        n = heavy.GetNumConformers()
        def rmsd_between(i, j):
            if i == j:
                return 0.0
            a, b = (i, j) if i < j else (j, i)
            idx = n * a - a * (a + 1) // 2 + (b - a - 1)
            return rms[idx]
        # map: order in energies list -> conformer id
        order = [cid for cid, _ in energies]
        for cid in order:
            if all(rmsd_between(cid, k) > RMSD_CUTOFF for k in kept_cids):
                kept_cids.append(cid)
                kept.append(cid)
            if len(kept_cids) >= N_KEEP:
                break
        # RMSD of each kept conformer to the original library conformer
        orig = Chem.RemoveHs(lib_mol)
        orig_xyz = np.array([list(orig.GetConformer().GetAtomPosition(i))
                             for i in range(orig.GetNumAtoms())])
        info = []
        for i, cid in enumerate(kept_cids):
            # align kept conformer onto original by atom order (same mol)
            conf = heavy.GetConformer(cid)
            xyz = np.array([list(conf.GetAtomPosition(j))
                            for j in range(heavy.GetNumAtoms())])
            # Kabsch (row vectors: aligned = c1 @ R_col.T)
            c1 = xyz - xyz.mean(0)
            c2 = orig_xyz - orig_xyz.mean(0)
            h = c1.T @ c2
            u, _, vt = np.linalg.svd(h)
            d = np.sign(np.linalg.det(vt.T @ u.T))
            rot_col = vt.T @ np.diag([1, 1, d]) @ u.T
            aligned = c1 @ rot_col.T
            r = float(np.sqrt(((aligned - c2) ** 2).sum(1).mean()))
            e = dict(energies)[cid]
            info.append({"conf": i, "cid": int(cid), "energy": round(e, 2),
                         "rmsd_to_original": round(r, 2)})
            # write SDF (with Hs) + PDBQT
            sub = Chem.Mol(mol)
            # keep only this conformer: write via SDWriter with confId
            w = Chem.SDWriter(f"supp_lib/{slug}_c{i}.sdf")
            w.SetKekulize(True)
            w.write(mol, confId=cid)
            w.close()
            proc = subprocess.run(
                [os.path.join(VENV_BIN, "mk_prepare_ligand.py"),
                 "-i", f"supp_lib/{slug}_c{i}.sdf",
                 "-o", f"supp_lib/{slug}_c{i}.pdbqt"],
                capture_output=True, text=True)
            assert proc.returncode == 0 and os.path.exists(
                f"supp_lib/{slug}_c{i}.pdbqt"), \
                f"Meeko failed for {slug}_c{i}:\n{proc.stdout}\n{proc.stderr}"
        report[slug] = {"n_generated": len(cids),
                        "n_clusters_kept": len(kept_cids),
                        "conformers": info}
        print(f"{slug}: kept {len(kept_cids)} diverse conformers "
              f"(energies {[c['energy'] for c in info]})", flush=True)
    with open("supp_lib/conformers.json", "w") as fh:
        json.dump(report, fh, indent=2)
    print("wrote supp_lib/conformers.json")


if __name__ == "__main__":
    main()
