#!/usr/bin/env python3
"""Batch-dock BCL-xL / SIRT1 decoys (checkpointed, resumable).

Same protocol as each target's screening:
  BCL-xL (4QVX): 26 A box (user-approved exception; ligand long axis
                 20.64 A), exhaustiveness 8, 9 poses.
  SIRT1  (4ZZJ): 20 A box, exhaustiveness 8, 9 poses.
Sequential. Per-compound timeout 1200 s (precedent): a compound that
does not finish is recorded as 'timeout' and the run continues; the
protocol is NOT changed. Checkpoints: <out_root>/<slug>/energies.json
per compound, written by dock.py immediately; summary.json rewritten
after every compound; already-done compounds are skipped on resume.

Usage (run from longevity-screening/):
  venv/bin/python decoy/dock_decoys_bclxl_sirt1.py <bclxl|sirt1> \
      <receptor.pdbqt> <box_center.txt> <out_root> --box-size 26|20 \
      [--timeout 1200] [slug1 slug2 ...]
Reads decoy/lib_<target>/library.json.
"""
import argparse
import json
import os
import subprocess
import time

VENV_PY = os.path.expanduser("~/workspace/longevity-screening/venv/bin/python")
DOCK_PY = os.path.expanduser("~/workspace/longevity-screening/nampt/scripts/dock.py")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("target", choices=["bclxl", "sirt1"])
    ap.add_argument("receptor")
    ap.add_argument("box")
    ap.add_argument("out_root")
    ap.add_argument("--box-size", type=float, required=True)
    ap.add_argument("--timeout", type=int, default=1200)
    ap.add_argument("slugs", nargs="*")
    args = ap.parse_args()

    libdir = os.path.join("decoy", f"lib_{args.target}")
    with open(os.path.join(libdir, "library.json")) as fh:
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

    def save():
        with open(summary_path, "w") as fh:
            json.dump([done[s] for s in todo if s in done], fh, indent=2)

    for slug in todo:
        entry = by_slug[slug]
        out_dir = os.path.join(args.out_root, slug)
        if slug in done and done[slug].get("status") == "ok":
            print(f"{slug}: already done, skipping", flush=True)
            continue
        if os.path.exists(os.path.join(out_dir, "energies.json")):
            with open(os.path.join(out_dir, "energies.json")) as fh:
                energies = json.load(fh)
            done[slug] = {"name": entry["name"], "slug": slug,
                          "role": entry["role"],
                          "parent_active": entry["parent_active"],
                          "top_affinity": energies[0]["affinity"],
                          "poses": energies, "status": "ok",
                          "seconds": None, "note": "recovered"}
            save()
            print(f"{slug}: recovered top {energies[0]['affinity']:.2f}", flush=True)
            continue
        ligand = os.path.join(libdir, f"{slug}.pdbqt")
        t0 = time.time()
        try:
            proc = subprocess.run(
                [VENV_PY, DOCK_PY, args.receptor, ligand, args.box, out_dir,
                 "--box-size", str(args.box_size)],
                capture_output=True, text=True, timeout=args.timeout)
            dt = time.time() - t0
            if proc.returncode != 0:
                print(f"{slug}: DOCK FAILED ({dt:.0f}s)", flush=True)
                print(proc.stdout[-2000:], flush=True)
                print(proc.stderr[-2000:], flush=True)
                done[slug] = {"name": entry["name"], "slug": slug,
                              "role": entry["role"],
                              "parent_active": entry["parent_active"],
                              "status": "failed", "seconds": round(dt, 1)}
            else:
                with open(os.path.join(out_dir, "energies.json")) as fh:
                    energies = json.load(fh)
                top = energies[0]["affinity"]
                print(f"{slug}: top affinity {top:.2f} kcal/mol "
                      f"({len(energies)} poses, {dt:.0f}s)", flush=True)
                done[slug] = {"name": entry["name"], "slug": slug,
                              "role": entry["role"],
                              "parent_active": entry["parent_active"],
                              "top_affinity": top, "poses": energies,
                              "status": "ok", "seconds": round(dt, 1)}
        except subprocess.TimeoutExpired:
            dt = time.time() - t0
            print(f"{slug}: TIMEOUT after {dt:.0f}s (recorded incomplete)",
                  flush=True)
            done[slug] = {"name": entry["name"], "slug": slug,
                          "role": entry["role"],
                          "parent_active": entry["parent_active"],
                          "status": "timeout", "seconds": round(dt, 1)}
        save()
    n_ok = sum(1 for s in todo if done.get(s, {}).get("status") == "ok")
    print(f"docked {n_ok}/{len(todo)} (ok)", flush=True)


if __name__ == "__main__":
    main()
