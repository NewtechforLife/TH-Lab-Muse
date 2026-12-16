#!/usr/bin/env python3
"""Decoy-distribution percentiles + deeper ADMET descriptors for top-3.

Decoy percentiles: candidate top scores (original screens) vs the existing
decoy score distributions (decoy/results_ampk/summary.json n=78,
decoy/results_bclxl/summary.json n=58). Decoys were property-matched to
known actives, not to these candidates: reference values only, size bias
noted. Percentile = % of (decoys + candidate) scoring better-or-equal
position from top, same convention as enrichment reports
(rank/(n+1)*100).

ADMET: RDKit descriptors + ESOL solubility estimate (Delaney 2004
equation implemented directly) + PAINS/Brenk alerts (RDKit FilterCatalog)
+ simple CYP/hERG structural heuristics are NOT reliable predictors;
instead report known pharmacology-relevant properties (ionization at
pH 7.4 by functional group, logD estimate via logP correction is skipped)
and flag that CYP inhibition / hERG cannot be predicted with tools
available here. No fake predictions.
"""
import json
import math
import os

from rdkit import Chem
from rdkit.Chem import Crippen, Descriptors, Lipinski, QED, rdMolDescriptors
from rdkit.Chem.FilterCatalog import FilterCatalog, FilterCatalogParams

ROOT = os.path.expanduser("~/workspace/longevity-screening")
BASE = os.path.join(ROOT, "validation_top3")

CANDIDATES = {
    "ozanimod": dict(smiles="CC(C)Oc1ccc(-c2nc(-c3cccc4c3CC[C@@H]4NCCO)no2)cc1C#N",
                     target="AMPK", score=-9.887),
    "srt1720": dict(smiles="C1CN(CCN1)CC2=CSC3=NC(=CN23)C4=CC=CC=C4NC(=O)C5=NC6=CC=CC=C6N=C5",
                    target="AMPK", score=-8.998),
    "netarsudil": dict(smiles="Cc1ccc(C(=O)OCc2ccc([C@@H](CN)C(=O)Nc3ccc4cnccc4c3)cc2)c(C)c1",
                       target="BCL-xL", score=-12.564),
}


def decoy_scores(target):
    path = os.path.join(ROOT, "decoy",
                        "results_ampk" if target == "AMPK" else "results_bclxl",
                        "summary.json")
    rows = json.load(open(path))
    return sorted(r["top_affinity"] for r in rows
                  if r.get("top_affinity") is not None)


def esol_logS(mol):
    # Delaney 2004: logS = 0.16 -0.63*logP -0.0062*MW +0.066*RB -0.74*AP
    logp = Crippen.MolLogP(mol)
    mw = Descriptors.MolWt(mol)
    rb = Lipinski.NumRotatableBonds(mol)
    arom = sum(1 for a in mol.GetAtoms() if a.GetIsAromatic())
    ap = arom / mol.GetNumHeavyAtoms()
    return 0.16 - 0.63 * logp - 0.0062 * mw + 0.066 * rb - 0.74 * ap


def alerts(mol, catalog):
    params = FilterCatalogParams()
    params.AddCatalog(catalog)
    fc = FilterCatalog(params)
    return sorted({e.GetDescription() for e in fc.GetMatches(mol)})


def main():
    out = {}
    for name, cfg in CANDIDATES.items():
        scores = decoy_scores(cfg["target"])
        better = sum(1 for s in scores if s < cfg["score"])
        pct = (better + 1) / (len(scores) + 1) * 100
        mol = Chem.MolFromSmiles(cfg["smiles"])
        entry = dict(
            target=cfg["target"], score=cfg["score"],
            n_decoys=len(scores), decoys_better=better,
            percentile_from_top=round(pct, 1),
            decoy_median=scores[len(scores) // 2],
            decoy_best=scores[0],
            mw=round(Descriptors.MolWt(mol), 1),
            logp=round(Crippen.MolLogP(mol), 2),
            tpsa=round(rdMolDescriptors.CalcTPSA(mol), 1),
            hbd=Lipinski.NumHDonors(mol), hba=Lipinski.NumHAcceptors(mol),
            rotb=Lipinski.NumRotatableBonds(mol),
            aromatic_rings=Lipinski.NumAromaticRings(mol),
            fraction_csp3=round(Lipinski.FractionCSP3(mol), 2),
            qed=round(QED.qed(mol), 3),
            lipinski_violations=sum([
                Descriptors.MolWt(mol) > 500, Crippen.MolLogP(mol) > 5,
                Lipinski.NumHDonors(mol) > 5, Lipinski.NumHAcceptors(mol) > 10]),
            esol_logS=round(esol_logS(mol), 2),
            pains=alerts(mol, FilterCatalogParams.FilterCatalogs.PAINS),
            brenk=alerts(mol, FilterCatalogParams.FilterCatalogs.BRENK),
        )
        entry["esol_mg_per_ml"] = round(
            10 ** entry["esol_logS"] * entry["mw"], 4)
        out[name] = entry
        print(name, entry)
    json.dump(out, open(os.path.join(BASE, "results",
                                     "decoy_admet.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
