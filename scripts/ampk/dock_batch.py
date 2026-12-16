#!/usr/bin/env python3
"""Batch-dock the mTOR library (checkpointed, resumable).

Same protocol as phases 1-2: box 20x20x20 A, exhaustiveness 8, 9 poses.
Sequential (VM is slow). Per-compound timeout 1200 s (20 min): a compound
that does not finish in time is recorded as 'timeout' (cf. rapamycin in
phase 2) and the run continues; the protocol is NOT changed.
Checkpoints: dock.py writes results/<out_root>/<slug>/energies.json per
compound; already-done compounds are skipped on resume.

Usage (run from mtor/):
  python scripts/dock_batch.py <receptor.pdbqt> <box_center.txt> <out_root> \\
      [--timeout 1200] [slug1 slug2 ...]
With no slugs, docks every entry in lib/library.json missing a result.
Writes <out_root>/summary.json after every compound.
"""
import argparse
import json
import os
import subprocess
import sys
import time

VENV_PY = os.path.expanduser("~/workspace/longevity-screening/venv/bin/python")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("receptor")
    ap.add_argument("box")
    ap.add_argument("out_root")
    ap.add_argument("--timeout", type=int, default=1200)
    ap.add_argument("slugs", nargs="*")
    args = ap.parse_args()

    with open("lib/library.json") as fh:
        library = json.load(fh)
    by_slug = {e["slug"]: e for e in library}
    todo = args.slugs if args.slugs else [e["slug"] for e in library]
    for s in todo:
        assert s in by_slug, f"unknown slug {s}"

    os.makedirs(args.out_root, exist_ok=True)
    summary_path = os.path.join(args.out_root, "summary.json")
    summary = []
    if os.path.exists(summary_path):
        with open(summary_path) as fh:
            summary = json.load(fh)
    done = {s["slug"]: s for s in summary}

    for slug in todo:
        entry = by_slug[slug]
        out_dir = os.path.join(args.out_root, slug)
        if slug in done and done[slug].get("status") in ("ok", "timeout"):
            # "timeout" is a recorded outcome, not a missing result:
            # rapamycin already timed out in phase 2 AND in this run
            # (1200 s limit, protocol unchanged), so re-running it on
            # resume would only burn another 20 min.
            print(f"{slug}: already {done[slug]['status']}, skipping",
                  flush=True)
            continue
        if os.path.exists(os.path.join(out_dir, "energies.json")):
            with open(os.path.join(out_dir, "energies.json")) as fh:
                energies = json.load(fh)
            rec = {"name": entry["name"], "slug": slug, "role": entry["role"],
                   "top_affinity": energies[0]["affinity"], "poses": energies,
                   "status": "ok", "seconds": None, "note": "recovered"}
            done[slug] = rec
            summary = [done[s] for s in todo if s in done]
            with open(summary_path, "w") as fh:
                json.dump(summary, fh, indent=2)
            print(f"{slug}: recovered top {energies[0]['affinity']:.2f}", flush=True)
            continue
        ligand = os.path.join("lib", f"{slug}.pdbqt")
        t0 = time.time()
        try:
            proc = subprocess.run(
                [VENV_PY, "../nampt/scripts/dock.py", args.receptor, ligand,
                 args.box, out_dir],
                capture_output=True, text=True, timeout=args.timeout)
            dt = time.time() - t0
            if proc.returncode != 0:
                print(f"{slug}: DOCK FAILED ({dt:.0f}s)", flush=True)
                print(proc.stdout[-2000:], flush=True)
                print(proc.stderr[-2000:], flush=True)
                done[slug] = {"name": entry["name"], "slug": slug,
                              "role": entry["role"], "status": "failed",
                              "seconds": round(dt, 1)}
            else:
                with open(os.path.join(out_dir, "energies.json")) as fh:
                    energies = json.load(fh)
                top = energies[0]["affinity"]
                print(f"{slug}: top affinity {top:.2f} kcal/mol "
                      f"({len(energies)} poses, {dt:.0f}s)", flush=True)
                done[slug] = {"name": entry["name"], "slug": slug,
                              "role": entry["role"], "top_affinity": top,
                              "poses": energies, "status": "ok",
                              "seconds": round(dt, 1)}
        except subprocess.TimeoutExpired:
            dt = time.time() - t0
            print(f"{slug}: TIMEOUT after {dt:.0f}s (recorded incomplete)",
                  flush=True)
            done[slug] = {"name": entry["name"], "slug": slug,
                          "role": entry["role"], "status": "timeout",
                          "seconds": round(dt, 1)}
        summary = [done[s] for s in todo if s in done]
        with open(summary_path, "w") as fh:
            json.dump(summary, fh, indent=2)
    n_ok = sum(1 for s in summary if s["status"] == "ok")
    print(f"docked {n_ok}/{len(todo)} (ok)", flush=True)


if __name__ == "__main__":
    main()
