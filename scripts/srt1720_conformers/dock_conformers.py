#!/usr/bin/env python3
"""Dock 20 SRT1720 conformers into NAMPT/mTOR/AMPK receptors.

Checkpointed/resumable: each conformer-target pair gets
results/<target>/<slug>/energies.json + poses.pdbqt immediately after docking;
existing complete pairs are skipped. Protocol matches the screens via
nampt/scripts/dock.py: Vina, 20 A cubic box, exhaustiveness 8, 9 poses.
"""
import argparse
import json
import os
import subprocess
import time

ROOT = os.path.expanduser("~/workspace/longevity-screening")
BASE = os.path.join(ROOT, "srt1720_conformers")
VENV_PY = os.path.join(ROOT, "venv", "bin", "python")
TIMEOUT = 1200

TARGETS = {
    "nampt_8dsc_v3": {
        "receptor": "phase3/data/8DSC/receptor_v3.pdbqt",
        "box": "phase3/data/8DSC/box_center.txt",
    },
    "mtor_4jt5": {
        "receptor": "mtor/data/4JT5/receptor.pdbqt",
        "box": "mtor/data/4JT5/box_center.txt",
    },
    "ampk_4cfe": {
        "receptor": "ampk/data/4CFE/receptor.pdbqt",
        "box": "ampk/data/4CFE/box_center.txt",
    },
}


def complete(out_dir):
    energies = os.path.join(out_dir, "energies.json")
    poses = os.path.join(out_dir, "poses.pdbqt")
    if not (os.path.exists(energies) and os.path.exists(poses)):
        return None
    try:
        data = json.load(open(energies))
    except Exception:
        return None
    if not data or os.path.getsize(poses) == 0:
        return None
    return data


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--target", choices=sorted(TARGETS), default=None,
                    help="dock only this target (for parallel runs)")
    args = ap.parse_args()
    targets = {args.target: TARGETS[args.target]} if args.target else TARGETS
    manifest = json.load(open(os.path.join(BASE, "lib", "conformers.json")))
    conformers = manifest["conformers"]
    summary_name = f"summary_{args.target}.json" if args.target else "summary.json"
    summary_path = os.path.join(BASE, "results", summary_name)
    os.makedirs(os.path.dirname(summary_path), exist_ok=True)
    summary = {}
    if os.path.exists(summary_path):
        try:
            summary = json.load(open(summary_path))
        except Exception:
            summary = {}

    total = len(targets) * len(conformers)
    done_count = 0
    for target, cfg in targets.items():
        receptor = os.path.join(ROOT, cfg["receptor"])
        box = os.path.join(ROOT, cfg["box"])
        assert os.path.exists(receptor), receptor
        assert os.path.exists(box), box
        summary.setdefault(target, {})
        for conf in conformers:
            slug = conf["slug"]
            ligand = os.path.join(ROOT, conf["pdbqt"])
            out_dir = os.path.join(BASE, "results", target, slug)
            energies = complete(out_dir)
            if energies is not None:
                summary[target][slug] = {
                    "status": "ok", "top_affinity": energies[0]["affinity"],
                    "n_poses": len(energies), "note": "checkpoint"}
                done_count += 1
                print(f"[{done_count}/{total}] {target} {slug}: checkpoint "
                      f"top {energies[0]['affinity']:.3f}", flush=True)
                with open(summary_path, "w") as fh:
                    json.dump(summary, fh, indent=2)
                continue

            os.makedirs(out_dir, exist_ok=True)
            t0 = time.time()
            try:
                proc = subprocess.run(
                    [VENV_PY, os.path.join(ROOT, "nampt", "scripts", "dock.py"),
                     receptor, ligand, box, out_dir],
                    cwd=ROOT, capture_output=True, text=True, timeout=TIMEOUT)
                dt = time.time() - t0
                energies = complete(out_dir)
                if proc.returncode != 0 or energies is None:
                    summary[target][slug] = {
                        "status": "failed", "seconds": round(dt, 1),
                        "stdout_tail": proc.stdout[-2000:],
                        "stderr_tail": proc.stderr[-2000:]}
                    print(f"{target} {slug}: FAILED ({dt:.0f}s)", flush=True)
                    print(proc.stdout[-2000:], proc.stderr[-2000:], flush=True)
                else:
                    summary[target][slug] = {
                        "status": "ok", "top_affinity": energies[0]["affinity"],
                        "n_poses": len(energies), "seconds": round(dt, 1)}
                    done_count += 1
                    print(f"[{done_count}/{total}] {target} {slug}: "
                          f"top {energies[0]['affinity']:.3f} "
                          f"({len(energies)} poses, {dt:.0f}s)", flush=True)
            except subprocess.TimeoutExpired:
                dt = time.time() - t0
                summary[target][slug] = {"status": "timeout",
                                         "seconds": round(dt, 1)}
                print(f"{target} {slug}: TIMEOUT ({dt:.0f}s)", flush=True)
            with open(summary_path, "w") as fh:
                json.dump(summary, fh, indent=2)

    ok = sum(1 for t in summary.values() for x in t.values()
             if x.get("status") == "ok")
    print(f"completed {ok}/{total}")
    if ok != total:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
