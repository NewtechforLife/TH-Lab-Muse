#!/usr/bin/env python3
"""Supplementary generic batch docker (checkpointed, resumable).

Same protocol as phases 1-3 (dock.py). Reads a manifest JSON list of
{"slug", "ligand"} entries and docks each into the given receptor/box.
Per-entry energies.json checkpoint; already-done entries are skipped.
Writes <out_root>/summary.json after every entry.

Usage (run from phase3/):
  python scripts/supp_dock.py <receptor.pdbqt> <box_center.txt> <out_root> \\
      <manifest.json> [--exhaustiveness N] [--timeout SEC]
Manifest entries: {"slug": ..., "ligand": "path/to.pdbqt", "role": ...}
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
    ap.add_argument("manifest")
    ap.add_argument("--exhaustiveness", type=int, default=8)
    ap.add_argument("--timeout", type=int, default=1200)
    args = ap.parse_args()

    with open(args.manifest) as fh:
        manifest = json.load(fh)
    os.makedirs(args.out_root, exist_ok=True)
    summary_path = os.path.join(args.out_root, "summary.json")
    summary = []
    if os.path.exists(summary_path):
        with open(summary_path) as fh:
            summary = json.load(fh)
    done = {s["slug"]: s for s in summary}

    for entry in manifest:
        slug = entry["slug"]
        out_dir = os.path.join(args.out_root, slug)
        if slug in done and done[slug].get("status") == "ok":
            print(f"{slug}: already done, skipping", flush=True)
            continue
        if os.path.exists(os.path.join(out_dir, "energies.json")):
            with open(os.path.join(out_dir, "energies.json")) as fh:
                energies = json.load(fh)
            done[slug] = {"slug": slug, "name": entry.get("name", slug),
                          "role": entry.get("role"),
                          "top_affinity": energies[0]["affinity"],
                          "poses": energies, "status": "ok",
                          "seconds": None, "note": "recovered"}
            summary = [done[e["slug"]] for e in manifest
                       if e["slug"] in done]
            with open(summary_path, "w") as fh:
                json.dump(summary, fh, indent=2)
            print(f"{slug}: recovered top {energies[0]['affinity']:.2f}",
                  flush=True)
            continue
        t0 = time.time()
        try:
            proc = subprocess.run(
                [VENV_PY, "../nampt/scripts/dock.py", args.receptor,
                 entry["ligand"], args.box, out_dir,
                 "--exhaustiveness", str(args.exhaustiveness)],
                capture_output=True, text=True, timeout=args.timeout)
            dt = time.time() - t0
            if proc.returncode != 0:
                print(f"{slug}: DOCK FAILED ({dt:.0f}s)", flush=True)
                print(proc.stdout[-1500:], flush=True)
                print(proc.stderr[-1500:], flush=True)
                done[slug] = {"slug": slug, "name": entry.get("name", slug),
                              "role": entry.get("role"), "status": "failed",
                              "seconds": round(dt, 1)}
            else:
                with open(os.path.join(out_dir, "energies.json")) as fh:
                    energies = json.load(fh)
                top = energies[0]["affinity"]
                print(f"{slug}: top affinity {top:.2f} kcal/mol "
                      f"({len(energies)} poses, {dt:.0f}s)", flush=True)
                done[slug] = {"slug": slug, "name": entry.get("name", slug),
                              "role": entry.get("role"), "top_affinity": top,
                              "poses": energies, "status": "ok",
                              "seconds": round(dt, 1)}
        except subprocess.TimeoutExpired:
            dt = time.time() - t0
            print(f"{slug}: TIMEOUT after {dt:.0f}s (recorded incomplete)",
                  flush=True)
            done[slug] = {"slug": slug, "name": entry.get("name", slug),
                          "role": entry.get("role"), "status": "timeout",
                          "seconds": round(dt, 1)}
        summary = [done[e["slug"]] for e in manifest if e["slug"] in done]
        with open(summary_path, "w") as fh:
            json.dump(summary, fh, indent=2)
    n_ok = sum(1 for s in summary if s["status"] == "ok")
    print(f"docked {n_ok}/{len(manifest)} (ok)", flush=True)


if __name__ == "__main__":
    main()
