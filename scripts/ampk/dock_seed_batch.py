#!/usr/bin/env python3
"""Batch seed-robustness docking for AMPK (checkpointed, resumable).

Docks each compound with each seed in SEEDS (explicit Vina seeds).
Same protocol as the screen: box 20x20x20 A, exhaustiveness 8, 9 poses.
Per-compound-seed timeout 1200 s (same as the screen). Checkpoint: a
compound-seed pair with energies.json + matching run.json is skipped
on resume.

Usage (run from ampk/):
  nohup python scripts/dock_seed_batch.py > results/seed_robustness.log 2>&1 &
Writes results/seed_robustness/<slug>/seed_<N>/{poses.pdbqt,energies.json,run.json}
and results/seed_robustness/summary.json after every run.
"""
import json
import os
import subprocess
import sys
import time

VENV_PY = os.path.expanduser("~/workspace/longevity-screening/venv/bin/python")
COMPOUNDS = ["compound_991", "mk-8722", "pf-739", "a-769662",
             "genistein", "apigenin", "srt1720"]
SEEDS = [11, 23, 47, 101, 202]
TIMEOUT = 1200
OUT_ROOT = "results/seed_robustness"


def main():
    with open("lib/library.json") as fh:
        library = json.load(fh)
    by_slug = {e["slug"]: e for e in library}
    os.makedirs(OUT_ROOT, exist_ok=True)
    summary_path = os.path.join(OUT_ROOT, "summary.json")
    summary = []
    if os.path.exists(summary_path):
        with open(summary_path) as fh:
            summary = json.load(fh)
    done = {(s["slug"], s["seed"]): s for s in summary}

    for slug in COMPOUNDS:
        entry = by_slug[slug]
        for seed in SEEDS:
            key = (slug, seed)
            out_dir = os.path.join(OUT_ROOT, slug, f"seed_{seed}")
            if key in done and done[key].get("status") == "ok":
                print(f"{slug} seed {seed}: already ok, skipping", flush=True)
                continue
            run_json = os.path.join(out_dir, "run.json")
            energies_json = os.path.join(out_dir, "energies.json")
            if os.path.exists(energies_json) and os.path.exists(run_json):
                with open(run_json) as fh:
                    rj = json.load(fh)
                if rj.get("seed") == seed:
                    with open(energies_json) as fh:
                        energies = json.load(fh)
                    done[key] = {"name": entry["name"], "slug": slug,
                                 "seed": seed, "top_affinity": energies[0]["affinity"],
                                 "poses": energies, "status": "ok",
                                 "seconds": rj.get("seconds"), "note": "recovered"}
                    summary = [done[k] for k in sorted(done)]
                    with open(summary_path, "w") as fh:
                        json.dump(summary, fh, indent=2)
                    print(f"{slug} seed {seed}: recovered top {energies[0]['affinity']:.2f}", flush=True)
                    continue
            ligand = os.path.join("lib", f"{slug}.pdbqt")
            t0 = time.time()
            try:
                proc = subprocess.run(
                    [VENV_PY, "scripts/dock_seed.py",
                     "data/4CFE/receptor.pdbqt", ligand,
                     "data/4CFE/box_center.txt", out_dir,
                     "--seed", str(seed)],
                    capture_output=True, text=True, timeout=TIMEOUT)
                dt = time.time() - t0
                if proc.returncode != 0:
                    print(f"{slug} seed {seed}: DOCK FAILED ({dt:.0f}s)", flush=True)
                    print(proc.stdout[-1500:], flush=True)
                    print(proc.stderr[-1500:], flush=True)
                    done[key] = {"name": entry["name"], "slug": slug, "seed": seed,
                                 "status": "failed", "seconds": round(dt, 1)}
                else:
                    with open(energies_json) as fh:
                        energies = json.load(fh)
                    print(f"{slug} seed {seed}: top {energies[0]['affinity']:.2f} "
                          f"({len(energies)} poses, {dt:.0f}s)", flush=True)
                    done[key] = {"name": entry["name"], "slug": slug, "seed": seed,
                                 "top_affinity": energies[0]["affinity"],
                                 "poses": energies, "status": "ok",
                                 "seconds": round(dt, 1)}
            except subprocess.TimeoutExpired:
                dt = time.time() - t0
                print(f"{slug} seed {seed}: TIMEOUT after {dt:.0f}s", flush=True)
                done[key] = {"name": entry["name"], "slug": slug, "seed": seed,
                             "status": "timeout", "seconds": round(dt, 1)}
            summary = [done[k] for k in sorted(done)]
            with open(summary_path, "w") as fh:
                json.dump(summary, fh, indent=2)
    n_ok = sum(1 for s in summary if s["status"] == "ok")
    print(f"seed batch done: {n_ok}/{len(COMPOUNDS) * len(SEEDS)} ok", flush=True)


if __name__ == "__main__":
    main()
