#!/usr/bin/env python3
"""ADMET triage for the longevity-screening project (Phase 3 prep).

Computes Lipinski descriptors (MW, logP, H-bond donors/acceptors, TPSA,
rotatable bonds), Lipinski violation count, and QED for a list of SMILES.

Usage:
    python scripts/admet_triage.py --input data/phase3_library.csv [--output results/admet.csv]
    python scripts/admet_triage.py --smiles "CCO" --name ethanol
    python scripts/admet_triage.py --input data/phase3_library.csv --output results/admet.csv

Input CSV must have columns: name, smiles (extra columns are ignored).
Output is printed as a table and, with --output, written as CSV.
"""
import argparse
import csv
import sys

from rdkit import Chem
from rdkit.Chem import Crippen, Descriptors, Lipinski
from rdkit.Chem.QED import qed

FIELDS = [
    "name",
    "mw",
    "logp",
    "hbd",
    "hba",
    "tpsa",
    "rotb",
    "qed",
    "lipinski_violations",
    "smiles",
    "error",
]


def triage(name, smiles):
    """Return a dict of descriptors for one compound."""
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return {"name": name, "smiles": smiles, "error": "invalid SMILES"}
    mw = Descriptors.MolWt(mol)
    logp = Crippen.MolLogP(mol)
    hbd = Lipinski.NumHDonors(mol)
    hba = Lipinski.NumHAcceptors(mol)
    tpsa = Descriptors.TPSA(mol)
    rotb = Lipinski.NumRotatableBonds(mol)
    q = qed(mol)
    violations = sum([mw > 500, logp > 5, hbd > 5, hba > 10])
    return {
        "name": name,
        "mw": round(mw, 2),
        "logp": round(logp, 2),
        "hbd": hbd,
        "hba": hba,
        "tpsa": round(tpsa, 2),
        "rotb": rotb,
        "qed": round(q, 3),
        "lipinski_violations": violations,
        "smiles": smiles,
        "error": "",
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", help="CSV with name,smiles columns")
    parser.add_argument("--output", help="Write results to this CSV")
    parser.add_argument("--smiles", help="Single SMILES to triage")
    parser.add_argument("--name", default="compound", help="Name for --smiles")
    args = parser.parse_args()

    rows = []
    if args.smiles:
        rows.append((args.name, args.smiles))
    if args.input:
        with open(args.input, newline="") as f:
            reader = csv.DictReader(f)
            if "name" not in reader.fieldnames or "smiles" not in reader.fieldnames:
                sys.exit("input CSV must have 'name' and 'smiles' columns")
            for r in reader:
                rows.append((r["name"], r["smiles"]))
    if not rows:
        parser.error("give --smiles or --input")

    results = [triage(name, smi) for name, smi in rows]

    writer = csv.DictWriter(sys.stdout, fieldnames=FIELDS)
    writer.writeheader()
    for r in results:
        writer.writerow({k: r.get(k, "") for k in FIELDS})

    if args.output:
        with open(args.output, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=FIELDS)
            w.writeheader()
            for r in results:
                w.writerow({k: r.get(k, "") for k in FIELDS})
        print(f"wrote {args.output}", file=sys.stderr)


if __name__ == "__main__":
    main()
