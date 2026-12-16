#!/usr/bin/env python3
"""Consensus analysis: Vina (dock energies) vs Vinardo (rescored) rankings.

Reads results/rescoring/{nampt,mtor}_vinardo.json and prints:
  - Spearman rho between Vina top affinity and Vinardo top score (all ok).
  - Vina top-10 vs Vinardo top-10 overlap.
  - Named candidates: Vina rank vs Vinardo rank.
  - Biggest rank disagreements.
  - Pose-rank stability for the full set (9 poses rescored): does Vina's
    pose 1 stay top under Vinardo? Spearman per compound across poses.
  - Method check: Vina score() vs dock energies (top pose).
"""
import json
import os
import sys

from scipy.stats import spearmanr

ROOT = os.path.expanduser("~/workspace/longevity-screening")
os.chdir(ROOT)

NAMED = {
    "nampt": ["srt1720", "ursolic_acid", "cb30865", "np-a1-r", "nat"],
    "mtor": ["srt1720", "dasatinib", "genistein", "pp242", "bez235",
             "torin1", "torin2"],
}


def rank_map(items, key):
    order = sorted(items, key=lambda x: x[key])
    return {x["slug"]: i + 1 for i, x in enumerate(order)}


def main():
    out = []
    for target in ("nampt", "mtor"):
        with open(f"results/rescoring/{target}_vinardo.json") as fh:
            data = json.load(fh)["compounds"]
        items = sorted(data.values(), key=lambda x: x["vina_top"])
        n = len(items)
        out.append(f"## {target.upper()} (n={n})")
        rho, p = spearmanr([x["vina_top"] for x in items],
                           [x["vinardo_top"] for x in items])
        out.append(f"Spearman rho (Vina top vs Vinardo top): {rho:.3f} (p={p:.2e})")
        vr = rank_map(items, "vinardo_top")
        vtop10 = {x["slug"] for x in items[:10]}
        ntop10 = {s for s in vr if vr[s] <= 10}
        out.append(f"Vina top-10 in Vinardo top-10: {len(vtop10 & ntop10)}/10 "
                   f"-> {sorted(vtop10 & ntop10)}")
        out.append("Vinardo top-10 (Vina rank in parens):")
        for s in sorted(ntop10, key=lambda s: vr[s]):
            vrank = items.index(next(x for x in items if x["slug"] == s)) + 1
            out.append(f"  {vr[s]:2d}. {s:28s} vinardo "
                       f"{data[s]['vinardo_top']:.2f} (vina rank {vrank}, "
                       f"{data[s]['vina_top']:.2f})")
        out.append("Named candidates:")
        for s in NAMED[target]:
            c = data[s]
            vrank = items.index(next(x for x in items if x["slug"] == s)) + 1
            out.append(f"  {s:15s} vina rank {vrank:2d} ({c['vina_top']:.2f}) "
                       f"-> vinardo rank {vr[s]:2d} ({c['vinardo_top']:.2f})")
        # biggest rank disagreements
        shifts = []
        for x in items:
            vrank = items.index(x) + 1
            shifts.append((abs(vrank - vr[x["slug"]]), x["slug"], vrank,
                           vr[x["slug"]], x["vina_top"], x["vinardo_top"]))
        shifts.sort(reverse=True)
        out.append("Largest rank shifts (|d|>=10):")
        for d, s, a, b, va, vb in shifts:
            if d >= 10:
                out.append(f"  {s:28s} vina {a:2d} ({va:.2f}) -> "
                           f"vinardo {b:2d} ({vb:.2f})  d={d}")
        # pose-rank stability (full set only)
        out.append("Pose-rank stability (full set, Vina pose order vs Vinardo):")
        for x in items:
            if not x["full"]:
                continue
            v_energies = x["vina_energies"]
            vn = [p["total"] for p in x["vinardo_scores"]]
            vn_rank_of_v1 = sorted(range(len(vn)), key=lambda i: vn[i]).index(0) + 1
            best_vn_pose = min(range(len(vn)), key=lambda i: vn[i]) + 1
            rho_p, _ = spearmanr(v_energies, vn)
            out.append(f"  {x['slug']:15s} n={len(vn)} vinardo-rank of Vina "
                       f"pose1: {vn_rank_of_v1}, best Vinardo pose: "
                       f"{best_vn_pose}, per-pose rho={rho_p:.2f}")
        # method check: vina score() vs dock energies, top pose
        diffs = [abs(x["vina_score_top"] - x["vina_top"]) for x in items]
        out.append(f"Method check |vina score() - dock energy| top pose: "
                   f"max {max(diffs):.3f}, mean {sum(diffs)/len(diffs):.3f}")
        out.append("")
    print("\n".join(out))
    with open("results/rescoring/consensus_analysis.txt", "w") as fh:
        fh.write("\n".join(out) + "\n")


if __name__ == "__main__":
    main()
