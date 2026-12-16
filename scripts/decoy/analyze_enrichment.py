#!/usr/bin/env python3
"""Enrichment analysis: ROC AUC, EF1%/EF5%/EF10%, active rank distribution.

Inputs (run from longevity-screening/):
  - decoy/results_<target>/summary.json (decoy top affinities)
  - phase3/results/screen_8DSC/summary_full.json (NAMPT actives + library)
  - mtor/results/screen_4JT5/summary_full.json (mTOR actives + library)
  - decoy/actives.json (active definitions)
  - results/rescoring/nampt_vinardo.json, mtor_vinardo.json (optional Vinardo)

Method: rank ALL compounds (actives + decoys) by Vina top affinity
(descending strength = more negative first). ROC AUC from rank positions;
EFx% = (actives in top x% / total actives) / x%. Also reports the rank
percentile of each active and of each consensus candidate.
Consensus candidates (rescoring 2026-12-11):
  NAMPT: CB30865, losartan, STF-118804
  mTOR: dasatinib, genistein, BEZ235, Torin2
Usage:
  python decoy/analyze_enrichment.py [--vinardo]
Writes decoy/enrichment.json (and prints a summary table).
"""
import argparse
import json
import math

CONSENSUS = {
    "nampt": ["CB30865", "losartan", "STF-118804"],
    "mtor": ["dasatinib", "genistein", "BEZ235", "Torin2"],
}
# Vina top affinities of the library compounds come from the screen summaries.
SCREEN = {
    "nampt": "phase3/results/screen_8DSC/summary_full.json",
    "mtor": "mtor/results/screen_4JT5/summary_full.json",
}
VINARDO = {
    "nampt": "results/rescoring/nampt_vinardo.json",
    "mtor": "results/rescoring/mtor_vinardo.json",
}


def roc_auc(labels):
    # labels: list of 1 (active) / 0 (decoy) in ranked order (best first).
    n_pos = sum(labels)
    n_neg = len(labels) - n_pos
    if n_pos == 0 or n_neg == 0:
        return float("nan")
    # Mann-Whitney U with tie handling (average ranks)
    tp = fp = 0
    auc_num = 0.0
    i = 0
    ranks = []
    order = sorted(range(len(labels)), key=lambda k: labels[k])
    # simpler: walk ranked list, accumulate
    # Use rank-based AUC: assign average rank to ties by score groups is
    # done by caller; here labels are already in rank order with ties broken
    # arbitrarily, so use the standard trapezoid on the ROC curve.
    tpr = [0.0]
    fpr = [0.0]
    for lab in labels:
        if lab == 1:
            tp += 1
        else:
            fp += 1
        tpr.append(tp / n_pos)
        fpr.append(fp / n_neg)
    auc = 0.0
    for j in range(1, len(fpr)):
        auc += (fpr[j] - fpr[j - 1]) * (tpr[j] + tpr[j - 1]) / 2
    return auc


def ef(labels, frac):
    n = len(labels)
    k = max(1, int(round(n * frac)))
    top = labels[:k]
    hits = sum(top)
    n_pos = sum(labels)
    return (hits / n_pos) / frac if n_pos else float("nan"), hits, k


def analyze(target, use_vinardo=False):
    with open("decoy/actives.json") as fh:
        actives = json.load(fh)[target]
    active_names = [a["name"] for a in actives]
    with open(SCREEN[target]) as fh:
        screen = json.load(fh)
    items = screen if isinstance(screen, list) else screen.get("results", [])
    lib_scores = {}
    for it in items:
        if it.get("status") == "ok":
            lib_scores[it["name"]] = it["top_affinity"]
    # Vinardo top scores (optional, for the top-ranked subset only)
    vinardo = {}
    if use_vinardo:
        with open(VINARDO[target]) as fh:
            vd = json.load(fh)
        for slug, rec in vd["compounds"].items():
            if rec.get("done"):
                vinardo[rec["name"]] = rec["vinardo_top"]

    with open(f"decoy/results_{target}/summary.json") as fh:
        decoy_summary = json.load(fh)
    decoy_scores = {}
    for it in decoy_summary:
        if it.get("status") == "ok":
            decoy_scores[it["slug"]] = it["top_affinity"]
    missing = [it["slug"] for it in decoy_summary if it.get("status") != "ok"]

    # ranked list: (score, label, name)
    ranked = []
    for name in active_names:
        if name in lib_scores:
            ranked.append((lib_scores[name], 1, name))
        else:
            print(f"  WARNING: active {name} has no screen score")
    for slug, sc in decoy_scores.items():
        ranked.append((sc, 0, slug))
    ranked.sort(key=lambda x: x[0])  # more negative = better
    labels = [r[1] for r in ranked]
    n = len(ranked)
    n_pos = sum(labels)
    auc = roc_auc(labels)
    ef1, h1, k1 = ef(labels, 0.01)
    ef5, h5, k5 = ef(labels, 0.05)
    ef10, h10, k10 = ef(labels, 0.10)

    def pct(rank):
        return round(100.0 * rank / n, 1)

    active_ranks = {}
    for i, (sc, lab, name) in enumerate(ranked, 1):
        if lab == 1:
            active_ranks[name] = {"rank": i, "of": n, "percentile": pct(i),
                                  "score": sc}
    cons = {}
    for name in CONSENSUS[target]:
        if name in lib_scores:
            # rank the candidate by insertion into the actives+decoys ranking
            # (consensus candidates are library compounds, not actives)
            sc = lib_scores[name]
            r = 1 + sum(1 for x in ranked if x[0] < sc)
            cons[name] = {"rank": r, "of": n + 1,
                          "percentile": round(100.0 * r / (n + 1), 1),
                          "score": sc}
            if use_vinardo and name in vinardo:
                cons[name]["vinardo_top"] = vinardo[name]
    return {
        "target": target,
        "n_total": n, "n_actives": n_pos, "n_decoys": n - n_pos,
        "decoys_missing": missing,
        "auc": round(auc, 3),
        "ef1": round(ef1, 2), "ef1_hits": h1, "ef1_k": k1,
        "ef5": round(ef5, 2), "ef5_hits": h5, "ef5_k": k5,
        "ef10": round(ef10, 2), "ef10_hits": h10, "ef10_k": k10,
        "active_ranks": active_ranks,
        "consensus_ranks": cons,
        "use_vinardo": use_vinardo,
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--vinardo", action="store_true")
    args = ap.parse_args()
    out = {}
    for target in ("nampt", "mtor"):
        res = analyze(target, use_vinardo=args.vinardo)
        out[target] = res
        print(f"== {target.upper()} ==  n={res['n_total']} "
              f"(actives {res['n_actives']}, decoys {res['n_decoys']})")
        print(f"  AUC={res['auc']}  EF1%={res['ef1']} ({res['ef1_hits']}/{res['ef1_k']})"
              f"  EF5%={res['ef5']} ({res['ef5_hits']}/{res['ef5_k']})"
              f"  EF10%={res['ef10']} ({res['ef10_hits']}/{res['ef10_k']})")
        for name, r in res["active_ranks"].items():
            print(f"  active {name}: rank {r['rank']}/{r['of']} "
                  f"({r['percentile']}%), score {r['score']}")
        for name, r in res["consensus_ranks"].items():
            print(f"  consensus {name}: rank {r['rank']}/{r['of']} "
                  f"({r['percentile']}%), score {r['score']}")
        if res["decoys_missing"]:
            print(f"  missing/failed decoys: {len(res['decoys_missing'])}")
    with open("decoy/enrichment.json", "w") as fh:
        json.dump(out, fh, indent=2, ensure_ascii=False)
    print("wrote decoy/enrichment.json")


if __name__ == "__main__":
    main()
