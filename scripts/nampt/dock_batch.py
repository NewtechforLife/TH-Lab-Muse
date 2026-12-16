#!/usr/bin/env python3
"""Batch-dock the pilot library into the NAMPT FK866 pocket.

Same protocol as phase 1: box 20x20x20 A on the FK866 centroid,
exhaustiveness 8, 9 poses. Sequential (VM is slow); logs per-compound
timing. Writes results/screen/<name>/poses.pdbqt + energies.json and a
summary results/screen/summary.json.
"""
import json
import os
import subprocess
import sys
import time

VENV_PY = os.path.expanduser("~/workspace/longevity-screening/venv/bin/python")

with open("data/library.json") as fh:
    library = json.load(fh)

summary = []
for entry in library:
    name = entry["name"]
    ligand = f"lib/{name}.pdbqt"
    out_dir = f"results/screen/{name}"
    t0 = time.time()
    proc = subprocess.run(
        [VENV_PY, "scripts/dock.py", "data/receptor.pdbqt", ligand,
         "data/box_center.txt", out_dir],
        capture_output=True, text=True)
    dt = time.time() - t0
    if proc.returncode != 0:
        print(f"{name}: DOCK FAILED ({dt:.0f}s)\n{proc.stdout}\n{proc.stderr}")
        summary.append({"name": name, "status": "failed", "seconds": round(dt, 1)})
        continue
    with open(os.path.join(out_dir, "energies.json")) as fh:
        energies = json.load(fh)
    top = energies[0]["affinity"]
    print(f"{name}: top affinity {top:.2f} kcal/mol ({dt:.0f}s)")
    summary.append({"name": name, "role": entry["role"], "cid": entry["cid"],
                    "top_affinity": top, "seconds": round(dt, 1),
                    "poses": energies, "status": "ok"})

with open("results/screen/summary.json", "w") as fh:
    json.dump(summary, fh, indent=2)
n_ok = sum(1 for s in summary if s["status"] == "ok")
print(f"docked {n_ok}/{len(library)}")
