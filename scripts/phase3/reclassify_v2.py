#!/usr/bin/env python3
"""Apply the recalibrated (v2) NAMPT rear-channel classification.

Outcome of the recalibration analysis (scripts/recalibrate_classifier.py):
9 features were tested against ground truth (NAT crystal pose = known
activator, NP-A1-R crystal pose = known activator; KPT-9274/OT-82/GNE-618/
atorvastatin docked poses = known inhibitors). NONE separates NAT from the
known inhibitors -- NAT is closer to NAM than the inhibitors on every
NAM-based metric (NAM min 2.75-2.79 A vs 3.04-3.22 A; overlap, ring
distance, Phe193A, Tyr18B, centroid distances all overlap or invert).
Therefore the old rule's premise is wrong, not just its threshold: in the
NAM-present receptor every pose sits in the rear channel next to NAM, so
"NAM proximity" cannot mean "nucleobase-pocket occupancy". No threshold
recalibration can fix it; any rule fitted to separate NAT alone (n=1)
would be overfitting (e.g. an H-bond rule would also flip NMN, a
non-activator metabolite).

v2 rule (descriptive geometry only, NO functional claim):
  - "NAM-distal" (NAM min >= 4.0 A): pose does not approach NAM; consistent
    with the NP-A1-R-like activator mode. 4.0 A is kept because the data has
    a natural gap there (3.71 -> 4.05 A).
  - "NAM-proximal, unresolved" (NAM min < 4.0 A): pose approaches NAM; this
    region contains BOTH the known activator NAT and known inhibitors, so no
    functional classification is possible from this rule.
The old functional labels "activator-candidate" / "inhibitor-like" are
WITHDRAWN. Candidate selection still uses the NAM-distal pool (28) ranked
by score + cross-validation + ADMET; NAM-proximal compounds are NOT
excluded -- they are unresolved and need a different discriminator
(e.g. docking without NAM in the receptor, which is new docking and is
out of scope here).

Run from phase3/ with the venv python. Writes
results/screen_8DSC/reclassification_v2.json and prints the comparison.
"""
import json

OLD_TO_NEW = {
    "activator-candidate": "NAM-distal",
    "inhibitor-like": "NAM-proximal (unresolved)",
}


def classify(nam_min_dist):
    return "NAM-distal" if nam_min_dist >= 4.0 else "NAM-proximal (unresolved)"


def main():
    v2 = json.load(open("results/screen_8DSC/contacts_v2.json"))
    rows = []
    for e in v2["compounds"]:
        if e.get("status") != "ok":
            rows.append({"name": e["name"], "slug": e["slug"],
                         "role": e.get("role"), "status": e.get("status"),
                         "old_classification": e.get("old_classification"),
                         "new_classification": "not-docked"})
            continue
        new = classify(e["nam_min_dist"])
        rows.append({"name": e["name"], "slug": e["slug"],
                     "role": e.get("role"), "status": "ok",
                     "top_affinity": e.get("top_affinity"),
                     "nam_min_dist": e["nam_min_dist"],
                     "old_classification": e["old_classification"],
                     "new_classification": new})
    n_distal = sum(1 for r in rows if r["new_classification"] == "NAM-distal")
    n_prox = sum(1 for r in rows
                 if r["new_classification"] == "NAM-proximal (unresolved)")
    print(f"main screen 52: NAM-distal {n_distal}, "
          f"NAM-proximal (unresolved) {n_prox}")

    # multi-conformer evidence (top 3 + 2 references, 25 poses)
    mc = json.load(open("results/supplementary/multiconf_contacts.json"))
    mc_rows = []
    for e in mc:
        new = classify(e["nam_min_dist"])
        mc_rows.append({"name": e["name"], "slug": e["slug"],
                        "top_affinity": e.get("top_affinity"),
                        "nam_min_dist": e["nam_min_dist"],
                        "old_classification": e["classification"],
                        "new_classification": new})
    print("\nmulti-conformer reclassification:")
    for base in ("srt1720", "cb30865", "ursolic_acid", "np-a1-r", "nat"):
        sub = [r for r in mc_rows if r["slug"].startswith(base)]
        print(f"  {base}: " + ", ".join(
            f"{r['nam_min_dist']:.2f}->{r['new_classification']}"
            for r in sub))

    out = {
        "rule_v2": ("NAM-distal if NAM min >= 4.0 A; "
                    "NAM-proximal (unresolved) if NAM min < 4.0 A. "
                    "Descriptive geometry only; old functional labels "
                    "activator-candidate/inhibitor-like WITHDRAWN. "
                    "Basis: 9 features tested, none separates known "
                    "activator NAT from known inhibitors; see "
                    "nampt_rear_channel_summary.md §12."),
        "ground_truth": v2["ground_truth"],
        "counts": {"NAM-distal": n_distal,
                   "NAM-proximal (unresolved)": n_prox},
        "compounds": rows,
        "multiconf": mc_rows,
    }
    with open("results/screen_8DSC/reclassification_v2.json", "w") as fh:
        json.dump(out, fh, ensure_ascii=False, indent=1)
    print("\nwrote results/screen_8DSC/reclassification_v2.json")

    # old vs new comparison: sets are identical (4.0 A boundary kept, data has
    # a natural gap 3.71 -> 4.05 A); only the MEANING of the labels changed.
    n_relabelled = sum(1 for r in rows if r.get("status") == "ok" and
                       r["old_classification"] != r["new_classification"])
    print(f"\ncompounds relabelled: {n_relabelled} of 52 "
          f"(sets identical: 28 old activator-candidate -> NAM-distal; "
          f"24 old inhibitor-like -> NAM-proximal (unresolved)). "
          f"Changed is the interpretation, not the membership.")


if __name__ == "__main__":
    main()
