#!/usr/bin/env python3
"""Audit remediation items 1 and 5.

1) Property-residual rankings for the five approved-drug expansion screens.
   Primary model per target, fitted on expansion compounds only:
       Vina score ~ MW + logP
   Sensitivity model:
       Vina score ~ MW + logP + TPSA + HBD + HBA + rotatable bonds
   Residual = observed - predicted; more negative is better than the
   property-only expectation.  OLS is primary; Huber robust regression is
   reported as a sensitivity analysis for the primary feature set.

5) Stratified bootstrap 95% CIs for the five decoy AUCs, plus
   leave-one-active-out and crystal-ligand-excluded AUCs.

All descriptors are recomputed from the stored SMILES with RDKit so that
existing-library compounds (which lack MW/logP in some ranking files) are
treated identically to expansion compounds.
"""
import json
import os
from itertools import combinations

import numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem import Crippen, Descriptors, Lipinski, rdMolDescriptors
from scipy import stats

RDLogger.DisableLog("rdApp.*")
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
OUT = os.path.join(ROOT, "audit_remediation", "results")
os.makedirs(OUT, exist_ok=True)

TARGET_FILES = {
    "ampk": "ampk/expansion/results/analysis.json",
    "bclxl": "bcl2/expansion/results/analysis.json",
    "mtor": "mtor/expansion/results/analysis.json",
    "nampt": "phase3/expansion/results/analysis.json",
    "sirt1": "sirt1/expansion/results/analysis.json",
}
CANDIDATES = {
    "ozanimod": "chembl3707246",
    "SRT1720": "srt1720",
    "netarsudil": "chembl4594250",
    "compound 991": "compound_991",
    "A-1155463": "a-1155463",
    "ponatinib": "chembl1171837",
}
PRIMARY = ["mw", "logp"]
EXTENDED = ["mw", "logp", "tpsa", "hbd", "hba", "rotb"]


def descriptors(smiles):
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return None
    return {
        "mw": Descriptors.MolWt(mol),
        "logp": Crippen.MolLogP(mol),
        "tpsa": rdMolDescriptors.CalcTPSA(mol),
        "hbd": Lipinski.NumHDonors(mol),
        "hba": Lipinski.NumHAcceptors(mol),
        "rotb": Lipinski.NumRotatableBonds(mol),
        "heavy_atoms": mol.GetNumHeavyAtoms(),
        "formal_charge": Chem.GetFormalCharge(mol),
        "fraction_csp3": Lipinski.FractionCSP3(mol),
        "aromatic_rings": Lipinski.NumAromaticRings(mol),
    }


def design(rows, features):
    return np.column_stack(
        [np.ones(len(rows))] + [np.array([r[f] for r in rows], float)
                                for f in features])


def ols(X, y):
    beta, *_ = np.linalg.lstsq(X, y, rcond=None)
    return beta


def huber(X, y, delta=1.345, iters=100):
    """IRLS Huber regression with MAD scale; deterministic."""
    beta = ols(X, y)
    for _ in range(iters):
        resid = y - X @ beta
        scale = 1.4826 * np.median(np.abs(resid - np.median(resid)))
        if scale <= 0:
            break
        u = resid / (delta * scale)
        w = 1.0 / np.maximum(1.0, np.abs(u))
        Xw = X * np.sqrt(w)[:, None]
        yw = y * np.sqrt(w)
        new_beta = ols(Xw, yw)
        if np.max(np.abs(new_beta - beta)) < 1e-10:
            beta = new_beta
            break
        beta = new_beta
    return beta


def ranks(values):
    """Competition-style rank, 1 = smallest; ties share the best rank."""
    order = np.argsort(values, kind="stable")
    out = np.empty(len(values), dtype=int)
    sorted_vals = np.asarray(values)[order]
    current = 1
    for i, idx in enumerate(order):
        if i and sorted_vals[i] != sorted_vals[i - 1]:
            current = i + 1
        out[idx] = current
    return out


def load_target(target):
    with open(os.path.join(ROOT, TARGET_FILES[target])) as fh:
        data = json.load(fh)
    rows = []
    for entry in data["ranking"]:
        desc = descriptors(entry["smiles"])
        if desc is None:
            continue
        row = {
            "name": entry.get("name"),
            "slug": entry.get("slug"),
            "origin": entry.get("origin"),
            "role": entry.get("role"),
            "chembl_id": entry.get("chembl_id"),
            "smiles": entry["smiles"],
            "score": float(entry["top_affinity"]),
            "raw_rank": int(entry["combined_rank"]),
            **desc,
        }
        row["ligand_efficiency"] = -row["score"] / row["heavy_atoms"]
        rows.append(row)
    return rows


def residual_analysis():
    all_rows = {t: load_target(t) for t in TARGET_FILES}
    result = {"targets": {}, "cross_target": {}, "candidates": {}}

    for target, rows in all_rows.items():
        expansion = [r for r in rows if r["origin"] == "expansion"]
        y_exp = np.array([r["score"] for r in expansion])
        models = {}
        for label, features, fitter in [
                ("primary_ols", PRIMARY, ols),
                ("primary_huber", PRIMARY, huber),
                ("extended_ols", EXTENDED, ols)]:
            X_exp = design(expansion, features)
            beta = fitter(X_exp, y_exp)
            pred_exp = X_exp @ beta
            resid_exp = y_exp - pred_exp
            ss_res = float(np.sum(resid_exp ** 2))
            ss_tot = float(np.sum((y_exp - y_exp.mean()) ** 2))
            X_all = design(rows, features)
            resid_all = np.array([r["score"] for r in rows]) - X_all @ beta
            rank_all = ranks(resid_all)
            rank_exp_only = ranks(resid_exp)
            exp_index = {id(r): i for i, r in enumerate(expansion)}
            for i, row in enumerate(rows):
                row[f"residual_{label}"] = float(resid_all[i])
                row[f"residual_rank_{label}"] = int(rank_all[i])
                row[f"residual_rank_expansion_only_{label}"] = (
                    int(rank_exp_only[exp_index[id(row)]])
                    if id(row) in exp_index else None)
            models[label] = {
                "features": features,
                "fit_n_expansion": len(expansion),
                "intercept": float(beta[0]),
                "coefficients": {f: float(b) for f, b in zip(features, beta[1:])},
                "r2_expansion": 1.0 - ss_res / ss_tot,
                "residual_sd_expansion": float(np.std(resid_exp, ddof=len(beta))),
            }
        le_rank = ranks([-r["ligand_efficiency"] for r in rows])
        for i, row in enumerate(rows):
            row["le_rank"] = int(le_rank[i])
        top_raw = sorted(rows, key=lambda r: r["score"])[:20]
        top_resid = sorted(rows, key=lambda r: r["residual_primary_ols"])[:20]
        result["targets"][target] = {
            "n_combined": len(rows),
            "n_expansion": len(expansion),
            "models": models,
            "score_property_spearman_expansion": {
                f: float(stats.spearmanr([r[f] for r in expansion],
                                         y_exp).statistic)
                for f in ["mw", "logp", "tpsa", "hbd", "hba", "rotb",
                          "heavy_atoms"]},
            "top20_raw": [
                {"rank": r["raw_rank"], "name": r["name"], "slug": r["slug"],
                 "score": r["score"], "mw": round(r["mw"], 1),
                 "logp": round(r["logp"], 2),
                 "residual_rank": r["residual_rank_primary_ols"],
                 "le": round(r["ligand_efficiency"], 3),
                 "le_rank": r["le_rank"]} for r in top_raw],
            "top20_residual_primary_ols": [
                {"residual_rank": r["residual_rank_primary_ols"],
                 "name": r["name"], "slug": r["slug"],
                 "raw_rank": r["raw_rank"], "score": r["score"],
                 "residual": round(r["residual_primary_ols"], 3),
                 "mw": round(r["mw"], 1), "logp": round(r["logp"], 2),
                 "le": round(r["ligand_efficiency"], 3),
                 "le_rank": r["le_rank"]} for r in top_resid],
        }

    # Cross-target correlations on compounds present as expansion entries in
    # every target (matched by slug, which is the ChEMBL-derived id).
    common = None
    by_slug = {}
    for target, rows in all_rows.items():
        by_slug[target] = {r["slug"]: r for r in rows
                           if r["origin"] == "expansion"}
        slugs = set(by_slug[target])
        common = slugs if common is None else common & slugs
    common = sorted(common)
    result["cross_target"]["n_common_expansion"] = len(common)
    result["cross_target"]["spearman_raw"] = {}
    result["cross_target"]["spearman_residual_primary_ols"] = {}
    for a, b in combinations(sorted(TARGET_FILES), 2):
        key = f"{a}-{b}"
        result["cross_target"]["spearman_raw"][key] = float(stats.spearmanr(
            [by_slug[a][s]["score"] for s in common],
            [by_slug[b][s]["score"] for s in common]).statistic)
        result["cross_target"]["spearman_residual_primary_ols"][key] = float(
            stats.spearmanr(
                [by_slug[a][s]["residual_primary_ols"] for s in common],
                [by_slug[b][s]["residual_primary_ols"] for s in common]
            ).statistic)

    # Top-decile overlap among common expansion compounds, raw vs residual.
    for label, field in [("raw", "score"),
                         ("residual_primary_ols", "residual_primary_ols")]:
        top_sets = []
        for target in sorted(TARGET_FILES):
            ordered = sorted(common, key=lambda s: by_slug[target][s][field])
            top_sets.append(set(ordered[:int(np.ceil(0.1 * len(common)))]))
        counts = {s: sum(s in ts for ts in top_sets) for s in common}
        result["cross_target"][f"top_decile_overlap_{label}"] = {
            "decile_size": int(np.ceil(0.1 * len(common))),
            "n_in_at_least_3_targets": int(sum(v >= 3 for v in counts.values())),
            "n_in_all_5_targets": int(sum(v == 5 for v in counts.values())),
        }

    for label, slug in CANDIDATES.items():
        result["candidates"][label] = {}
        for target, rows in all_rows.items():
            match = [r for r in rows if r["slug"] == slug]
            if not match:
                result["candidates"][label][target] = None
                continue
            r = match[0]
            result["candidates"][label][target] = {
                "name": r["name"], "origin": r["origin"],
                "score": r["score"], "raw_rank": r["raw_rank"],
                "n_combined": len(rows),
                "mw": round(r["mw"], 1), "logp": round(r["logp"], 2),
                "heavy_atoms": r["heavy_atoms"],
                "ligand_efficiency": round(r["ligand_efficiency"], 3),
                "le_rank": r["le_rank"],
                "residual_primary_ols": round(r["residual_primary_ols"], 3),
                "residual_rank_primary_ols": r["residual_rank_primary_ols"],
                "residual_rank_primary_huber":
                    r["residual_rank_primary_huber"],
                "residual_rank_extended_ols":
                    r["residual_rank_extended_ols"],
                "residual_rank_expansion_only_primary_ols":
                    r["residual_rank_expansion_only_primary_ols"],
            }
    return result


# ---------------------------------------------------------------- AUC part
DECOY = {
    "nampt": ("decoy/enrichment.json", "nampt", "NP-A1-R"),
    "mtor": ("decoy/enrichment.json", "mtor", "PP242"),
    "bclxl": ("decoy/enrichment_bclxl_sirt1.json", "bclxl", "A-1155463"),
    "sirt1": ("decoy/enrichment_bclxl_sirt1.json", "sirt1", "4TQ"),
    "ampk": ("decoy/enrichment_ampk.json", "ampk", "compound 991"),
}


def auc(actives, decoys):
    """P(active scores better than decoy); lower score is better."""
    wins = 0.0
    for a in actives:
        wins += np.sum(a < decoys) + 0.5 * np.sum(a == decoys)
    return wins / (len(actives) * len(decoys))


def bootstrap_ci(actives, decoys, n_boot=20000, seed=20261216):
    rng = np.random.default_rng(seed)
    actives = np.asarray(actives, float)
    decoys = np.asarray(decoys, float)
    vals = np.empty(n_boot)
    for i in range(n_boot):
        a = rng.choice(actives, size=len(actives), replace=True)
        d = rng.choice(decoys, size=len(decoys), replace=True)
        vals[i] = auc(a, d)
    return {
        "n_bootstrap": n_boot,
        "seed": seed,
        "ci95_percentile": [float(np.percentile(vals, 2.5)),
                            float(np.percentile(vals, 97.5))],
        "bootstrap_median": float(np.median(vals)),
        "fraction_at_or_below_0.5": float(np.mean(vals <= 0.5)),
    }


def auc_analysis():
    result = {}
    for target, (path, key, crystal) in DECOY.items():
        with open(os.path.join(ROOT, path)) as fh:
            entry = json.load(fh)[key]
        active_scores = {name: v["score"]
                         for name, v in entry["active_ranks"].items()}
        with open(os.path.join(ROOT, "decoy", f"results_{target}",
                               "summary.json")) as fh:
            decoys = np.array([d["top_affinity"] for d in json.load(fh)
                               if d.get("status") == "ok"], float)
        actives = np.array(list(active_scores.values()), float)
        loo = {}
        for name in active_scores:
            rest = np.array([s for n, s in active_scores.items() if n != name])
            loo[name] = float(auc(rest, decoys)) if len(rest) else None
        no_crystal = np.array([s for n, s in active_scores.items()
                               if n != crystal], float)
        result[target] = {
            "n_actives": int(len(actives)),
            "n_decoys": int(len(decoys)),
            "active_scores": active_scores,
            "auc_recomputed": float(auc(actives, decoys)),
            "auc_archived": entry["auc"],
            "bootstrap": bootstrap_ci(actives, decoys),
            "leave_one_active_out_auc": loo,
            "crystal_ligand": crystal,
            "auc_without_crystal_ligand": float(auc(no_crystal, decoys)),
            "bootstrap_without_crystal_ligand":
                bootstrap_ci(no_crystal, decoys),
            "ef1_archived": entry.get("ef1"),
            "ef1_k": entry.get("ef1_k"),
        }
    return result


def main():
    residual = residual_analysis()
    with open(os.path.join(OUT, "residual_analysis.json"), "w") as fh:
        json.dump(residual, fh, indent=1, ensure_ascii=False)
    auc_result = auc_analysis()
    with open(os.path.join(OUT, "auc_bootstrap.json"), "w") as fh:
        json.dump(auc_result, fh, indent=1, ensure_ascii=False)

    print("=== models (primary OLS, expansion fit) ===")
    for t, d in residual["targets"].items():
        m = d["models"]["primary_ols"]
        print(t, "n", d["n_combined"], "exp", d["n_expansion"],
              "R2", round(m["r2_expansion"], 3),
              "coef", {k: round(v, 5) for k, v in m["coefficients"].items()},
              "resid_sd", round(m["residual_sd_expansion"], 3))
    print("\n=== cross-target Spearman raw / residual ===")
    for k in residual["cross_target"]["spearman_raw"]:
        print(k, round(residual["cross_target"]["spearman_raw"][k], 3),
              round(residual["cross_target"]
                    ["spearman_residual_primary_ols"][k], 3))
    print("common", residual["cross_target"]["n_common_expansion"],
          residual["cross_target"]["top_decile_overlap_raw"],
          residual["cross_target"]["top_decile_overlap_residual_primary_ols"])
    print("\n=== candidates ===")
    for label, per in residual["candidates"].items():
        print(label)
        for t, v in per.items():
            if v:
                print(" ", t, "raw", v["raw_rank"], "/", v["n_combined"],
                      "resid", v["residual_rank_primary_ols"],
                      "huber", v["residual_rank_primary_huber"],
                      "ext", v["residual_rank_extended_ols"],
                      "LE", v["ligand_efficiency"], "LErank", v["le_rank"])
    print("\n=== AUC bootstrap ===")
    for t, d in auc_result.items():
        print(t, "auc", round(d["auc_recomputed"], 3),
              "archived", d["auc_archived"],
              "CI", [round(x, 3) for x in d["bootstrap"]["ci95_percentile"]],
              "no_crystal", round(d["auc_without_crystal_ligand"], 3),
              "CI", [round(x, 3) for x in
                     d["bootstrap_without_crystal_ligand"]["ci95_percentile"]],
              "LOO", {k: round(v, 3) for k, v in
                      d["leave_one_active_out_auc"].items()})


if __name__ == "__main__":
    main()
