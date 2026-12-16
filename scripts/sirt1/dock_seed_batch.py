#!/usr/bin/env python3
"""SIRT1 seed-robustness docking (checkpointed, resumable).

Consensus candidates (17alpha-estradiol, ursolic acid, DHEA, simvastatin,
dasatinib) + controls (4TQ, SRT1720, SRT2104) x seeds 11/23/47/101/202
= 40 dockings, library inputs, same protocol as the screen (Vina,
exhaustiveness 8, 9 poses, 20 A box, 4ZZJ receptor). Plus, as a
supplement, the gate input (crystal conformer, data/4TQ.pdbqt) x 5 seeds
so gate reproduction is measured under the exact gate conditions
(cf. BCL-xL / AMPK precedent).

Checkpoints: results/seed_robustness/<slug>/seed<N>/energies.json;
finished runs are skipped on resume. summary.json rewritten after
every run. Per-run timeout 1200 s, recorded as 'timeout', protocol
unchanged.

Usage (run from sirt1/): python scripts/dock_seed_batch.py
"""
import json
import os
import subprocess
import time

VENV_PY = os.path.expanduser("~/workspace/longevity-screening/venv/bin/python")
RECEPTOR = "data/4ZZJ/receptor.pdbqt"
BOX = "data/4ZZJ/box_center.txt"
OUT_ROOT = "results/seed_robustness"
SEEDS = [11, 23, 47, 101, 202]
COMPOUNDS = [
    ("17alpha-estradiol", "lib/17alpha-estradiol.pdbqt"),
    ("ursolic_acid", "lib/ursolic_acid.pdbqt"),
    ("dehydroepiandrosterone", "lib/dehydroepiandrosterone.pdbqt"),
    ("simvastatin", "lib/simvastatin.pdbqt"),
    ("dasatinib", "lib/dasatinib.pdbqt"),
    ("4tq", "lib/4tq.pdbqt"),
    ("srt1720", "lib/srt1720.pdbqt"),
    ("srt2104", "lib/srt2104.pdbqt"),
    # supplement: exact gate input (crystal conformer)
    ("gate_input_4tq", "data/4TQ.pdbqt"),
]
TIMEOUT = 1200


def main():
    os.makedirs(OUT_ROOT, exist_ok=True)
    summary_path = os.path.join(OUT_ROOT, "summary.json")
    done = {}
    if os.path.exists(summary_path):
        with open(summary_path) as fh:
            for rec in json.load(fh):
                done[(rec["slug"], rec["seed"])] = rec

    def save():
        recs = [done[k] for k in sorted(done)]
        with open(summary_path, "w") as fh:
            json.dump(recs, fh, indent=2)

    for seed in SEEDS:
        for slug, ligand in COMPOUNDS:
            out_dir = os.path.join(OUT_ROOT, slug, f"seed{seed}")
            energies_path = os.path.join(out_dir, "energies.json")
            if (slug, seed) in done and done[(slug, seed)]["status"] in (
                    "ok", "timeout"):
                print(f"{slug} seed{seed}: already "
                      f"{done[(slug, seed)]['status']}, skipping",
                      flush=True)
                continue
            if os.path.exists(energies_path):
                with open(energies_path) as fh:
                    energies = json.load(fh)
                done[(slug, seed)] = {
                    "slug": slug, "seed": seed, "status": "ok",
                    "top_affinity": energies[0]["affinity"],
                    "poses": energies, "seconds": None, "note": "recovered"}
                save()
                print(f"{slug} seed{seed}: recovered top "
                      f"{energies[0]['affinity']:.3f}", flush=True)
                continue
            t0 = time.time()
            try:
                proc = subprocess.run(
                    [VENV_PY, "../ampk/scripts/dock_seed.py", RECEPTOR, ligand,
                     BOX, out_dir, "--seed", str(seed), "--box-size", "20"],
                    capture_output=True, text=True, timeout=TIMEOUT)
                dt = time.time() - t0
                if proc.returncode != 0:
                    print(f"{slug} seed{seed}: DOCK FAILED ({dt:.0f}s)",
                          flush=True)
                    print(proc.stdout[-2000:], flush=True)
                    print(proc.stderr[-2000:], flush=True)
                    done[(slug, seed)] = {"slug": slug, "seed": seed,
                                          "status": "failed",
                                          "seconds": round(dt, 1)}
                else:
                    with open(energies_path) as fh:
                        energies = json.load(fh)
                    top = energies[0]["affinity"]
                    print(f"{slug} seed{seed}: top {top:.3f} kcal/mol "
                          f"({len(energies)} poses, {dt:.0f}s)", flush=True)
                    done[(slug, seed)] = {
                        "slug": slug, "seed": seed, "status": "ok",
                        "top_affinity": top, "poses": energies,
                        "seconds": round(dt, 1)}
            except subprocess.TimeoutExpired:
                dt = time.time() - t0
                print(f"{slug} seed{seed}: TIMEOUT after {dt:.0f}s",
                      flush=True)
                done[(slug, seed)] = {"slug": slug, "seed": seed,
                                      "status": "timeout",
                                      "seconds": round(dt, 1)}
            save()
    n_ok = sum(1 for r in done.values() if r["status"] == "ok")
    print(f"done {n_ok}/{len(SEEDS) * len(COMPOUNDS)} ok", flush=True)


if __name__ == "__main__":
    main()
