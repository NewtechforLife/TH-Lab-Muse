#!/usr/bin/env python3
"""Audit remediation items 2 and 4.

Redock main candidates + references in (a) the neutral form used in the
original screens and (b) the estimated dominant species at pH 7.4, each at
exhaustiveness 8 and 32, seed 42, 9 poses.  Both forms are prepared with the
identical ETKDGv3(seed 42)/MMFF-UFF/Meeko pipeline so the only difference is
the protonation state.

Dominant-species assignments (see report for sources and uncertainty):
  ozanimod   secondary amine pKa 8.96 (lit.) / 7.90 (vendor) -> +1
  SRT1720    piperazine secondary amine, no lit. pKa found -> +1 (estimate)
  compound 991 carboxylic acid -> carboxylate -1
  A-769662   thienopyridone enol, vendor predicted pKa 4.50 -> -1 (uncertain)
  MK-8722    no ionisable centre near pH 7.4 -> neutral only
  netarsudil primary (aminomethyl) amine -> +1; isoquinoline neutral
  A-1155463  carboxylate -1 + dimethylammonium +1 -> zwitterion, net 0
  WEHI-539   carboxylate -1 + benzylammonium +1 -> zwitterion, net 0

RDKit has no pKa predictor; transforms are explicit SMARTS edits, verified
by formal charge.  Vina's scoring function has no explicit electrostatic
term: formal charge affects results only through atom typing / H-bond
donor-acceptor assignment, so this test bounds, but does not fully capture,
the protonation effect.
"""
import json
import os
import subprocess
import time

from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem

RDLogger.DisableLog("rdApp.*")
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
BASE = os.path.join(ROOT, "audit_remediation")
LIB = os.path.join(BASE, "lib")
DOCK = os.path.join(BASE, "docking")
os.makedirs(LIB, exist_ok=True)
os.makedirs(DOCK, exist_ok=True)

TARGETS = {
    "ampk": {"receptor": "ampk/data/4CFE/receptor.pdbqt",
             "center": [476.900, 42.270, 987.993], "box": 20.0},
    "bclxl": {"receptor": "bcl2/data/4QVX/receptor.pdbqt",
              "center": [-19.186, 3.783, 5.752], "box": 26.0},
}

# neutral SMILES copied from the screening ranking files / decoy actives
COMPOUNDS = [
    # key, target, role, neutral SMILES, transforms, expected charged net charge
    ("ozanimod", "ampk", "main_candidate",
     "CC(C)Oc1ccc(-c2nc(-c3cccc4c3CC[C@@H]4NCCO)no2)cc1C#N",
     ["secondary_amine"], 1),
    ("srt1720", "ampk", "main_candidate",
     "C1CN(CCN1)CC2=CSC3=NC(=CN23)C4=CC=CC=C4NC(=O)C5=NC6=CC=CC=C6N=C5",
     ["secondary_amine"], 1),
    ("compound_991", "ampk", "reference_activator",
     "Cc1ccc(Oc2nc3cc(-c4ccc5c(ccn5C)c4)c(Cl)cc3[nH]2)cc1C(=O)O",
     ["carboxylate"], -1),
    ("a-769662", "ampk", "reference_activator",
     "C1=CC=C(C(=C1)C2=CC=C(C=C2)C3=CSC4=C3C(=C(C(=O)N4)C#N)O)O",
     ["enolate"], -1),
    ("mk-8722", "ampk", "reference_activator",
     "C1[C@H]([C@@H]2[C@H](O1)[C@@H](CO2)OC3=NC4=NC(=C(C=C4N3)Cl)"
     "C5=CC=C(C=C5)C6=CC=CC=C6)O",
     [], 0),
    ("netarsudil", "bclxl", "main_candidate",
     "Cc1ccc(C(=O)OCc2ccc([C@@H](CN)C(=O)Nc3ccc4cnccc4c3)cc2)c(C)c1",
     ["primary_amine"], 1),
    ("a-1155463", "bclxl", "reference_inhibitor",
     "CN(C)CC#CC1=CC(=C(C=C1)OCCCC2=C(N=C(S2)N3CCC4=C(C3)C(=CC=C4)"
     "C(=O)NC5=NC6=CC=CC=C6S5)C(=O)O)F",
     ["carboxylate", "dimethylamine"], 0),
    ("wehi-539", "bclxl", "reference_inhibitor",
     "C1CC2=C(C=C(C=C2)C3=NC(=C(S3)CCCOC4=CC=C(C=C4)CN)C(=O)O)"
     "/C(=N/NC5=NC6=CC=CC=C6S5)/C1",
     ["carboxylate", "primary_amine"], 0),
]

# name -> (list of (locator SMARTS, index of atom to charge), formal charge)
TRANSFORMS = {
    "secondary_amine": ([("[CH][NH][CH2]", 1), ("[CH2][NH][CH2]", 1)], 1),
    "primary_amine": ([("[CH2][NH2]", 1)], 1),
    "dimethylamine": ([("[CH3][N]([CH3])[CH2]", 1)], 1),
    "carboxylate": ([("[CX3](=O)[OX2H]", 2)], -1),
    "enolate": ([("[OX2H][c][c](C#N)", 0)], -1),
}


def apply_transforms(smiles, names):
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise RuntimeError(f"bad SMILES {smiles}")
    for name in names:
        locators, charge = TRANSFORMS[name]
        match = None
        for smarts, idx in locators:
            patt = Chem.MolFromSmarts(smarts)
            match = mol.GetSubstructMatch(patt)
            if match:
                atom = mol.GetAtomWithIdx(match[idx])
                break
        if not match:
            raise RuntimeError(f"transform {name} did not match {smiles}")
        atom.SetFormalCharge(charge)
        atom.SetNumExplicitHs(0)
        Chem.SanitizeMol(mol)
    return Chem.MolToSmiles(mol)


EXH32_KEYS = {"ozanimod", "srt1720", "netarsudil", "compound_991"}
# a-1155463 exh32 aborted after >12 min for one docking (47 heavy atoms,
# 26 A box); exh8 only, recorded as incomplete in the report

ARCHIVED = {  # original screen top scores (neutral, exhaustiveness 8)
    "ozanimod": -9.887, "srt1720": -8.998, "compound_991": -11.026,
    "a-769662": -9.414, "mk-8722": -10.910, "netarsudil": -12.564,
    "a-1155463": -13.404, "wehi-539": -12.303,
}


def prep(smiles, slug):
    sdf = os.path.join(LIB, slug + ".sdf")
    pdbqt = os.path.join(LIB, slug + ".pdbqt")
    if os.path.exists(pdbqt) and os.path.getsize(pdbqt) > 0:
        return pdbqt
    mol = Chem.MolFromSmiles(smiles)
    mol = Chem.AddHs(mol)
    ok = False
    for seed in (42, 1, 7, 123):
        p = AllChem.ETKDGv3()
        p.randomSeed = seed
        p.numThreads = 1
        p.useRandomCoords = True
        if AllChem.EmbedMolecule(mol, p) == 0:
            ok = True
            break
    if not ok:
        raise RuntimeError(f"embed failed {slug}")
    try:
        if AllChem.MMFFGetMoleculeProperties(mol) is None:
            raise ValueError
        AllChem.MMFFOptimizeMolecule(mol, maxIters=500)
    except Exception:
        AllChem.UFFOptimizeMolecule(mol, maxIters=500)
    w = Chem.SDWriter(sdf)
    w.write(mol)
    w.close()
    r = subprocess.run(
        [os.path.join(ROOT, "venv/bin/mk_prepare_ligand.py"),
         "-i", sdf, "-o", pdbqt], capture_output=True, text=True, timeout=300)
    if r.returncode != 0 or not os.path.exists(pdbqt):
        raise RuntimeError(f"meeko failed {slug}: {(r.stdout + r.stderr)[-400:]}")
    return pdbqt


def dock(target, ligand_pdbqt, exhaustiveness, out_dir):
    from vina import Vina
    os.makedirs(out_dir, exist_ok=True)
    cfg = TARGETS[target]
    t0 = time.time()
    v = Vina(sf_name="vina", seed=42, verbosity=0)
    v.set_receptor(os.path.join(ROOT, cfg["receptor"]))
    v.set_ligand_from_file(ligand_pdbqt)
    v.compute_vina_maps(center=cfg["center"], box_size=[cfg["box"]] * 3)
    v.dock(exhaustiveness=exhaustiveness, n_poses=9)
    energies = v.energies(n_poses=9)
    poses = os.path.join(out_dir, "poses.pdbqt")
    v.write_poses(poses, n_poses=9, overwrite=True)
    return {"top_affinity": float(energies[0][0]),
            "pose_affinities": [float(e[0]) for e in energies],
            "poses_path": os.path.relpath(poses, ROOT),
            "dock_seconds": round(time.time() - t0, 1)}


def main():
    out_path = os.path.join(BASE, "results", "protonation_exhaustiveness.json")
    results = []
    if os.path.exists(out_path):
        results = json.load(open(out_path))
    done = {(r["key"], r["form"], r["exhaustiveness"]) for r in results
            if r.get("status") == "ok"}
    for key, target, role, neutral, transforms, expected_charge in COMPOUNDS:
        forms = [("neutral", neutral, 0)]
        if transforms:
            charged = apply_transforms(neutral, transforms)
            charge = Chem.GetFormalCharge(Chem.MolFromSmiles(charged))
            assert charge == expected_charge, (key, charged, charge)
            forms.append(("ph74", charged, charge))
        for form, smiles, charge in forms:
            slug = f"{key}_{form}"
            pdbqt = prep(smiles, slug)
            # exhaustiveness 32 for main candidates + primary references;
            # secondary references (a-769662, mk-8722, wehi-539) at 8 only
            # (each exh32 docking takes ~200 s on this VM)
            exh_list = (8, 32) if key in EXH32_KEYS else (8,)
            for exh in exh_list:
                if (key, form, exh) in done:
                    print(key, form, exh, "cached", flush=True)
                    continue
                out_dir = os.path.join(DOCK, target, slug, f"exh{exh}")
                try:
                    rec = dock(target, pdbqt, exh, out_dir)
                    rec.update(status="ok")
                except Exception as e:  # noqa: BLE001
                    rec = {"status": "failed", "error": str(e)[:500]}
                rec.update(key=key, target=target, role=role, form=form,
                           smiles=smiles, formal_charge=charge,
                           exhaustiveness=exh, seed=42,
                           archived_neutral_exh8=ARCHIVED[key])
                results = [r for r in results
                           if (r["key"], r["form"], r["exhaustiveness"])
                           != (key, form, exh)]
                results.append(rec)
                with open(out_path, "w") as fh:
                    json.dump(results, fh, indent=1, ensure_ascii=False)
                print(key, form, "exh", exh, rec.get("status"),
                      rec.get("top_affinity"), rec.get("dock_seconds"),
                      flush=True)
    print("\n=== summary ===")
    for key, target, role, *_ in COMPOUNDS:
        row = [r for r in results if r["key"] == key]
        cells = {(r["form"], r["exhaustiveness"]): r.get("top_affinity")
                 for r in row}
        print(key, target, "archived", ARCHIVED[key],
              "neutral8", cells.get(("neutral", 8)),
              "neutral32", cells.get(("neutral", 32)),
              "ph74_8", cells.get(("ph74", 8)),
              "ph74_32", cells.get(("ph74", 32)))


if __name__ == "__main__":
    main()
