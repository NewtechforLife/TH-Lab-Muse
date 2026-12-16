#!/usr/bin/env python3
"""Enrichment analysis for AMPK (4CFE) decoy test.

Same method as analyze_enrichment.py (NAMPT/mTOR): rank actives+decoys
by Vina top affinity (more negative = better), ROC AUC (trapezoid),
EFx% = (actives in top x% / total actives) / x% with k = round(n*x%).
Active scores come from the existing screening ranking.json (no
re-docking). Consensus candidates are inserted into the ranking
(rank = 1 + # compounds scoring strictly better; of n+1), as before.

Consensus candidates: apigenin, genistein, SRT1720. 17alpha-estradiol
(Vinardo consensus, pocket consistency 2/9), GSK621 and salicylic acid
(weak activators) are reported as reference only, not actives. Also reports decoy score median/range and the top-10 list.

Writes decoy/enrichment_ampk.json. Run from longevity-screening/.

Sensitivity analysis: if stereoisomer duplicates of the same
constitution are present among decoys, "collapsed" keeps only the
best-scoring decoy per constitution (precedent method).
"""
import json
import statistics

from rdkit import Chem, RDLogger
RDLogger.DisableLog("rdApp.*")

CONSENSUS = {
    "ampk": ["apigenin", "genistein", "SRT1720"],
}
SCREEN = {
    "ampk": "ampk/results/screen_4CFE/ranking.json",
}
# 17alpha-estradiol: Vinardo consensus but pocket consistency 2/9; reference.
REFERENCE_ONLY = {"ampk": ["17alpha-estradiol", "GSK621", "salicylic acid"]}


def roc_auc(labels):
    n_pos = sum(labels)
    n_neg = len(labels) - n_pos
    tp = fp = 0
    tpr, fpr = [0.0], [0.0]
    for lab in labels:
        if lab == 1:
            tp += 1
        else:
            fp += 1
        tpr.append(tp / n_pos)
        fpr.append(fp / n_neg)
    return sum((fpr[j] - fpr[j - 1]) * (tpr[j] + tpr[j - 1]) / 2
               for j in range(1, len(fpr)))


def ef(labels, frac):
    n = len(labels)
    k = max(1, int(round(n * frac)))
    hits = sum(labels[:k])
    return (hits / sum(labels)) / frac, hits, k


def analyze(target):
    with open("decoy/actives_ampk.json") as fh:
        actives = json.load(fh)[target]
    active_names = [a["name"] for a in actives]
    with open(SCREEN[target]) as fh:
        screen = json.load(fh)
    lib_scores = {it["name"]: it["top_affinity"] for it in screen
                  if it.get("status", "ok") == "ok"}

    with open(f"decoy/results_{target}/summary.json") as fh:
        decoy_summary = json.load(fh)
    decoy_scores = {it["slug"]: it["top_affinity"] for it in decoy_summary
                    if it.get("status") == "ok"}
    missing = [it["slug"] for it in decoy_summary if it.get("status") != "ok"]
    with open(f"decoy/lib_{target}/prep_report.json") as fh:
        prep = json.load(fh)
    prep_failed = [r["slug"] for r in prep if r.get("status") != "ok"]

    ranked = []
    for name in active_names:
        assert name in lib_scores, f"active {name} has no screen score"
        ranked.append((lib_scores[name], 1, name))
    for slug, sc in decoy_scores.items():
        ranked.append((sc, 0, slug))
    ranked.sort(key=lambda x: x[0])
    labels = [r[1] for r in ranked]
    n, n_pos = len(ranked), sum(labels)
    auc = roc_auc(labels)
    ef1, h1, k1 = ef(labels, 0.01)
    ef5, h5, k5 = ef(labels, 0.05)
    ef10, h10, k10 = ef(labels, 0.10)

    def insertion(name):
        sc = lib_scores[name]
        r = 1 + sum(1 for x in ranked if x[0] < sc)
        return {"rank": r, "of": n + 1,
                "percentile": round(100.0 * r / (n + 1), 1), "score": sc}

    active_ranks = {}
    for i, (sc, lab, name) in enumerate(ranked, 1):
        if lab == 1:
            active_ranks[name] = {"rank": i, "of": n,
                                  "percentile": round(100.0 * i / n, 1),
                                  "score": sc}
    dscores = sorted(decoy_scores.values())
    # collapsed sensitivity: best decoy per constitution (stereo-stripped)
    with open(f"decoy/{target}_decoys.json") as fh:
        decoy_defs = {d["slug"]: d for d in json.load(fh)}
    best = {}
    for slug, sc in decoy_scores.items():
        mol = Chem.MolFromSmiles(decoy_defs[slug]["smiles"])
        Chem.RemoveStereochemistry(mol)
        key = Chem.MolToSmiles(mol)
        if key not in best or sc < best[key][0]:
            best[key] = (sc, slug)
    cranked = sorted([(lib_scores[n], 1, n) for n in active_names]
                     + [(sc, 0, slug) for sc, slug in best.values()],
                     key=lambda x: x[0])
    clabels = [r[1] for r in cranked]
    c_auc = roc_auc(clabels)
    c_ef = {f"ef{int(f * 100)}": round(ef(clabels, f)[0], 2)
            for f in (0.01, 0.05, 0.10)}
    collapsed = {"n_total": len(cranked), "n_decoys": len(best),
                 "auc": round(c_auc, 3), **c_ef,
                 "active_ranks": {name: i for i, (_, lab, name)
                                  in enumerate(cranked, 1) if lab == 1}}
    return {
        "target": target,
        "n_total": n, "n_actives": n_pos, "n_decoys": n - n_pos,
        "decoys_missing": missing, "prep_failed": prep_failed,
        "auc": round(auc, 3),
        "ef1": round(ef1, 2), "ef1_hits": h1, "ef1_k": k1,
        "ef5": round(ef5, 2), "ef5_hits": h5, "ef5_k": k5,
        "ef10": round(ef10, 2), "ef10_hits": h10, "ef10_k": k10,
        "active_ranks": active_ranks,
        "consensus_ranks": {name: insertion(name)
                            for name in CONSENSUS[target]},
        "reference_only_ranks": {name: insertion(name)
                                 for name in REFERENCE_ONLY[target]},
        "decoy_score_median": round(statistics.median(dscores), 3),
        "decoy_score_best": dscores[0], "decoy_score_worst": dscores[-1],
        "top10": [{"rank": i, "name": name, "label": "active" if lab else "decoy",
                   "score": sc}
                  for i, (sc, lab, name) in enumerate(ranked[:10], 1)],
        "collapsed_stereoisomers": collapsed,
    }


def main():
    out = {}
    for target in ("ampk",):
        res = analyze(target)
        out[target] = res
        print(f"== {target.upper()} ==  n={res['n_total']} "
              f"(actives {res['n_actives']}, decoys {res['n_decoys']})")
        print(f"  AUC={res['auc']}  EF1%={res['ef1']} ({res['ef1_hits']}/{res['ef1_k']})"
              f"  EF5%={res['ef5']} ({res['ef5_hits']}/{res['ef5_k']})"
              f"  EF10%={res['ef10']} ({res['ef10_hits']}/{res['ef10_k']})")
        print(f"  decoy median {res['decoy_score_median']} "
              f"best {res['decoy_score_best']} worst {res['decoy_score_worst']}")
        for name, r in res["active_ranks"].items():
            print(f"  active {name}: rank {r['rank']}/{r['of']} "
                  f"({r['percentile']}%), score {r['score']}")
        for name, r in res["consensus_ranks"].items():
            print(f"  consensus {name}: rank {r['rank']}/{r['of']} "
                  f"({r['percentile']}%), score {r['score']}")
        for name, r in res["reference_only_ranks"].items():
            print(f"  reference-only {name}: rank {r['rank']}/{r['of']} "
                  f"({r['percentile']}%), score {r['score']}")
        print("  top10:", ", ".join(
            f"{t['rank']}.{t['name']}({t['label']},{t['score']})"
            for t in res["top10"]))
        c = res["collapsed_stereoisomers"]
        print(f"  collapsed (stereoisomers merged): n={c['n_total']} "
              f"AUC={c['auc']} EF1%={c['ef1']} EF5%={c['ef5']} "
              f"EF10%={c['ef10']} active ranks {c['active_ranks']}")
        if res["decoys_missing"] or res["prep_failed"]:
            print(f"  missing decoys: {res['decoys_missing']} "
                  f"prep failed: {res['prep_failed']}")
    with open("decoy/enrichment_ampk.json", "w") as fh:
        json.dump(out, fh, indent=2, ensure_ascii=False)
    print("wrote decoy/enrichment_ampk.json")


if __name__ == "__main__":
    main()
