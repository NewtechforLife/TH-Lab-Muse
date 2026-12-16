#!/usr/bin/env python3
"""Compare MM-GBSA dG rankings with Vina and Vinardo rankings.

Reads results/mm_gbsa/<target>.json, the screen summaries (Vina) and
results/rescoring/<target>_vinardo.json (Vinardo top-pose total).
Prints a rank table and Spearman correlations; updates
results/mm_gbsa/consensus.json (entries for targets not analysed in this
run are preserved).

Usage: python scripts/analyze_mm_gbsa.py [target ...]
       (default: nampt mtor bclxl sirt1)
Consensus = top-5 in all three scores within the rescored subset.
Outlier flag: most-negative MM-GBSA value separated from the next by
>=15 kcal/mol (precedent: atorvastatin -70.50, genistein -63.90).
"""
import json
import os
import sys

ROOT = os.path.expanduser("~/workspace/longevity-screening")


def spearman(a, b):
    """Spearman rho for two equal-length lists (no ties handling beyond average ranks)."""
    from scipy.stats import spearmanr

    r, _ = spearmanr(a, b)
    return float(r)


def ranks(values, reverse=False):
    """1 = best. Lower (more negative) is better for all three scores."""
    order = sorted(range(len(values)), key=lambda i: values[i], reverse=reverse)
    r = [0] * len(values)
    for pos, idx in enumerate(order, start=1):
        r[idx] = pos
    return r


def load_target(target):
    mm_path = os.path.join(ROOT, "results", "mm_gbsa", f"{target}.json")
    mm = {d["slug"]: d for d in json.load(open(mm_path)) if "dG_kcal" in d}
    summ_path = {
        "nampt": "phase3/results/screen_8DSC/summary_full.json",
        "mtor": "mtor/results/screen_4JT5/summary_full.json",
        "bclxl": "bcl2/results/screen_4QVX/summary.json",
        "sirt1": "sirt1/results/screen_4ZZJ/summary.json",
        "ampk": "ampk/results/screen_4CFE/summary.json",
    }[target]
    s = json.load(open(os.path.join(ROOT, summ_path)))
    items = s if isinstance(s, list) else s.get("results") or []
    vina = {i["slug"]: i.get("top_affinity") for i in items if i.get("status") == "ok"}
    vin = json.load(open(os.path.join(ROOT, f"results/rescoring/{target}_vinardo.json")))
    comps = vin["compounds"]
    vinardo = {}
    for slug, c in comps.items():
        # vinardo_top = top-pose Vinardo total (vina_scores is the Vina sf)
        if c.get("vinardo_top") is not None:
            vinardo[slug] = c["vinardo_top"]
    return mm, vina, vinardo


def main():
    targets = sys.argv[1:] or ["nampt", "mtor", "bclxl", "sirt1"]
    consensus_path = os.path.join(ROOT, "results", "mm_gbsa", "consensus.json")
    out = {}
    if os.path.exists(consensus_path):
        out = json.load(open(consensus_path))
    for target in targets:
        mm, vina, vinardo = load_target(target)
        slugs = sorted(mm.keys())
        rows = []
        for slug in slugs:
            rows.append({
                "slug": slug,
                "name": mm[slug].get("name", slug),
                "vina": vina.get(slug),
                "vinardo": vinardo.get(slug),
                "mmgbsa": mm[slug]["dG_kcal"],
            })
        # ranks (1 = best = most negative)
        for key in ("vina", "vinardo", "mmgbsa"):
            vals = [r[key] for r in rows]
            rk = ranks(vals)
            for r, v in zip(rows, rk):
                r[key + "_rank"] = v
        # Spearman on compounds having all three scores
        comp = [r for r in rows if r["vina"] is not None and r["vinardo"] is not None]
        rho_v_m = spearman([r["vina"] for r in comp], [r["mmgbsa"] for r in comp])
        rho_vn_m = spearman([r["vinardo"] for r in comp], [r["mmgbsa"] for r in comp])
        rho_v_vn = spearman([r["vina"] for r in comp], [r["vinardo"] for r in comp])
        # consensus: rank in top 5 by all three (among rescored set)
        n = len(rows)
        consensus = [r["slug"] for r in rows
                     if r["vina_rank"] <= 5 and r["vinardo_rank"] <= 5 and r["mmgbsa_rank"] <= 5]
        # outlier: extreme most-negative value with a large gap to the next
        by_mm = sorted(rows, key=lambda x: x["mmgbsa"])
        outliers = []
        if len(by_mm) >= 2 and by_mm[1]["mmgbsa"] - by_mm[0]["mmgbsa"] >= 15.0:
            outliers.append(by_mm[0]["slug"])
        for r in rows:
            r["mmgbsa_outlier"] = r["slug"] in outliers
        print(f"\n=== {target.upper()} (n={n} rescored) ===")
        print(f"{'slug':16s} {'Vina':>7s} {'r':>2s} {'Vinardo':>8s} {'r':>2s} {'MM-GBSA':>8s} {'r':>2s}")
        for r in sorted(rows, key=lambda x: x["mmgbsa"]):
            print(f"{r['slug']:16s} {r['vina']:7.2f} {r['vina_rank']:2d} "
                  f"{r['vinardo']:8.2f} {r['vinardo_rank']:2d} {r['mmgbsa']:8.2f} {r['mmgbsa_rank']:2d}")
        print(f"Spearman rho: Vina-MMGBSA {rho_v_m:.3f} | Vinardo-MMGBSA {rho_vn_m:.3f} | Vina-Vinardo {rho_v_vn:.3f}")
        print(f"Consensus (top-5 in all three): {consensus or 'none'}")
        print(f"MM-GBSA outliers (gap>=15 to next): {outliers or 'none'}")
        out[target] = {
            "rows": rows,
            "spearman": {"vina_mmgbsa": round(rho_v_m, 3),
                         "vinardo_mmgbsa": round(rho_vn_m, 3),
                         "vina_vinardo": round(rho_v_vn, 3)},
            "consensus_top5": consensus,
            "mmgbsa_outliers": outliers,
        }
    with open(consensus_path, "w") as fh:
        json.dump(out, fh, indent=1, ensure_ascii=False)
    print("\nwrote results/mm_gbsa/consensus.json")


if __name__ == "__main__":
    main()
