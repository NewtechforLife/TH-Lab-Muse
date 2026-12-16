#!/usr/bin/env python3
"""Resume the pilot screen for compounds missing results.

Docks each missing compound with the phase-1 protocol (box 20x20x20 A,
exhaustiveness 8, 9 poses), in the order given on the command line.
Progress is printed with flush=True so the log shows live progress even
if the run is interrupted. Per-compound results are written by dock.py
itself (results/screen/<name>/energies.json).
Usage: python scripts/dock_resume.py metformin resveratrol ...
"""
import json
import os
import subprocess
import sys
import time

VENV_PY = os.path.expanduser("~/workspace/longevity-screening/venv/bin/python")

for name in sys.argv[1:]:
    ligand = f"lib/{name}.pdbqt"
    out_dir = f"results/screen/{name}"
    if os.path.exists(os.path.join(out_dir, "energies.json")):
        print(f"{name}: already done, skipping", flush=True)
        continue
    t0 = time.time()
    proc = subprocess.run(
        [VENV_PY, "scripts/dock.py", "data/receptor.pdbqt", ligand,
         "data/box_center.txt", out_dir],
        capture_output=True, text=True)
    dt = time.time() - t0
    if proc.returncode != 0:
        print(f"{name}: DOCK FAILED ({dt:.0f}s)", flush=True)
        print(proc.stdout, flush=True)
        print(proc.stderr, flush=True)
        continue
    with open(os.path.join(out_dir, "energies.json")) as fh:
        energies = json.load(fh)
    print(f"{name}: top affinity {energies[0]['affinity']:.2f} kcal/mol "
          f"({len(energies)} poses, {dt:.0f}s)", flush=True)
print("resume done", flush=True)
