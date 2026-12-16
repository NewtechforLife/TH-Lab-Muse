#!/usr/bin/env python3
"""Audit remediation item 6: MM-GBSA reproducibility.

One job per process invocation (fresh interpreter each repeat, so hash-seed /
threading / cache effects are included):
  mmgbsa_repro.py <target> <pose_relpath> <min_steps> <label>
Appends one JSON record to results/mmgbsa_repro.json.

Jobs run (see report):
  bclxl netarsudil pose, min_steps 20, x5
  ampk  srt1720 pose,    min_steps 20, x3
  ampk  ozanimod pose,   min_steps 20, x3
  mtor  pp242 pose,      min_steps 20, x2 and min_steps 200, x1
        (original mtor.json has no min_steps field and predates the field;
         scripts/mm_gbsa.py default is 200, later runs used 20)
"""
import hashlib
import json
import os
import sys
import time

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "scripts"))
import mm_gbsa as mg  # noqa: E402

TARGETS = {
    "ampk": ("ampk/data/4CFE/receptor.pdb", [476.900, 42.270, 987.993]),
    "bclxl": ("bcl2/data/4QVX/receptor.pdb", [-19.186, 3.783, 5.752]),
    "mtor": ("mtor/data/4JT5/receptor.pdb", [51.856, -0.015, -49.146]),
}


def main():
    target, pose_rel, min_steps, label = sys.argv[1], sys.argv[2], \
        int(sys.argv[3]), sys.argv[4]
    receptor_rel, center = TARGETS[target]
    if center is None:
        center = mg.TARGETS[target]["box_center"]
        receptor_rel = mg.TARGETS[target]["receptor_pdb"]
    t0 = time.time()
    rec_topo, rec_pos, removed = mg.prep_receptor(
        os.path.join(ROOT, receptor_rel), center, {})
    mol, smiles = mg.ligand_positions_from_pose(
        os.path.join(ROOT, pose_rel), 1)
    off, used = mg.off_molecule(mol, "mmff94")
    charges = [float(c.magnitude) for c in off.partial_charges]
    mm = mg.Mmgbsa(charge_method="mmff94", max_min_steps=min_steps)
    dg, info = mm.dG(rec_topo, rec_pos, off, off.conformers[0])
    rec = {
        "label": label, "target": target, "pose": pose_rel,
        "min_steps": min_steps, "dG_kcal": round(dg, 2),
        "charge_method": used, "removed_residues": removed,
        "receptor_atoms": rec_topo.getNumAtoms(),
        "ligand_atoms": off.n_atoms,
        "ligand_charge_sum": round(sum(charges), 4),
        "ligand_charges_sha256": hashlib.sha256(
            json.dumps([round(c, 6) for c in charges]).encode()
        ).hexdigest()[:16],
        "wall_seconds": round(time.time() - t0, 1),
        **info,
    }
    out = os.path.join(ROOT, "audit_remediation", "results",
                       "mmgbsa_repro.json")
    records = json.load(open(out)) if os.path.exists(out) else []
    records.append(rec)
    with open(out, "w") as fh:
        json.dump(records, fh, indent=1, ensure_ascii=False)
    print(label, target, "min", min_steps, "dG", rec["dG_kcal"],
          "E_c", rec["E_complex_kcal"], "E_r", rec["E_receptor_kcal"],
          "E_l", rec["E_ligand_kcal"], "wall", rec["wall_seconds"],
          flush=True)


if __name__ == "__main__":
    main()
