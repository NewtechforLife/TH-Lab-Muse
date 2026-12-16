#!/usr/bin/env python3
"""Combine existing 47 + expansion results; pose consistency, ADMET, Vinardo
for top entries, flavonoid/polyphenol flags. Run from longevity-screening/."""
import json, os, math, sys, tempfile
ROOT=os.path.expanduser("~/workspace/longevity-screening"); EXP=os.path.join(ROOT,"ampk/expansion")
sys.path.insert(0,os.path.join(ROOT,"scripts"))
from admet_triage import triage
CENTER=[476.900,42.270,987.993]
def pose_centroids(pdbqt):
    poses=[]; cur=[]
    for line in open(pdbqt):
        if line.startswith("MODEL"): cur=[]
        elif line.startswith("ENDMDL"):
            if cur: poses.append(cur)
            cur=[]
        elif line.startswith(("ATOM","HETATM")):
            try: cur.append([float(line[30:38]),float(line[38:46]),float(line[46:54])])
            except ValueError:
                p=line.split(); cur.append([float(p[6]),float(p[7]),float(p[8])])
    if cur and not poses: poses.append(cur)
    cents=[]
    for atoms in poses:
        cents.append([sum(a[i] for a in atoms)/len(atoms) for i in range(3)])
    return cents
def consistency(pdbqt):
    cents=pose_centroids(pdbqt)
    dists=[math.dist(c,CENTER) for c in cents]
    within=sum(1 for d in dists if d<=5.0)
    return {"n_poses_file":len(cents),"poses_within_5A":f"{within}/{len(cents)}",
            "top_pose_centroid_dist":round(dists[0],3) if dists else None}
# existing
existing=json.load(open(os.path.join(ROOT,"ampk/results/screen_4CFE/ranking.json")))
lib={e["slug"]:e for e in json.load(open(os.path.join(ROOT,"ampk/lib/library.json")))}
rows=[]
for e in existing:
    rows.append({"name":e["name"],"slug":e["slug"],"origin":"existing47","role":e.get("role"),
                 "top_affinity":e["top_affinity"],"smiles":lib[e["slug"]]["isomeric_smiles"],
                 "poses_path":os.path.join(ROOT,"ampk/results/screen_4CFE",e["slug"],"poses.pdbqt")})
# expansion
sel=json.load(open(os.path.join(EXP,"data/library_selected.json")))["compounds"]
sel_by={c["slug"]:c for c in sel}
status_counts={}
for c in sel:
    p=os.path.join(EXP,"results/screen",c["slug"],"result.json")
    if not os.path.exists(p): status_counts["missing"]=status_counts.get("missing",0)+1; continue
    r=json.load(open(p)); status_counts[r["status"]]=status_counts.get(r["status"],0)+1
    if r["status"]!="ok": continue
    rows.append({"name":c["name"],"slug":c["slug"],"origin":"expansion","role":"approved_drug",
                 "chembl_id":c["chembl_id"],"top_affinity":r["top_affinity"],"smiles":c["smiles"],
                 "mw":c["mw"],"logp":c["logp"],"rotb":c["rotb"],"inchikey":c["inchikey"],
                 "poses_path":os.path.join(EXP,"results/screen",c["slug"],"poses.pdbqt")})
rows.sort(key=lambda x:x["top_affinity"])
for i,r in enumerate(rows,1): r["combined_rank"]=i
# detail for top 40 + named references
named={"compound_991","mk-8722","pf-739","a-769662","srt1720","apigenin","genistein"}
detail=[r for r in rows if r["combined_rank"]<=40 or r["slug"] in named]
# flavonoid / polyphenol flags
from rdkit import Chem
from rdkit.Chem import Descriptors
FLAV=[Chem.MolFromSmarts(s) for s in [
 "O=c1cc(-c2ccccc2)oc2ccccc12",      # flavone core approx
 "O=c1c(O)c(-c2ccccc2)oc2ccccc12",   # flavonol
 "O=c1coc(-c2ccccc2)c2ccccc12",      # isoflavone approx
 "O=C(/C=C/c1ccccc1)c1ccccc1",       # chalcone
]]
PHENOL=Chem.MolFromSmarts("c[OH]")
for r in detail:
    r.update(consistency(r["poses_path"]))
    ad=triage(r["name"],r["smiles"]); r["admet"]={k:ad[k] for k in ("mw","logp","hbd","hba","tpsa","rotb","qed","lipinski_violations")}
    m=Chem.MolFromSmiles(r["smiles"])
    r["flavonoid_like"]=bool(m and any(m.HasSubstructMatch(p) for p in FLAV if p))
    r["phenol_oh_count"]=len(m.GetSubstructMatches(PHENOL)) if m else 0
    r["polyphenol_caution"]=bool(r["flavonoid_like"] or r["phenol_oh_count"]>=3)
# Vinardo rescore top poses of detail set (same method as rescore_vinardo.py)
from vina import Vina
sys.path.insert(0,ROOT)
from scripts.rescore_vinardo import split_poses
scorers={}
for sf in ("vina","vinardo"):
    v=Vina(sf_name=sf,verbosity=0); v.set_receptor(os.path.join(ROOT,"ampk/data/4CFE/receptor.pdbqt"))
    v.compute_vina_maps(center=CENTER,box_size=[20]*3); scorers[sf]=v
with tempfile.TemporaryDirectory() as tmp:
    for r in detail:
        pf=split_poses(r["poses_path"],os.path.join(tmp,r["slug"]))
        for sf in ("vina","vinardo"):
            scores=[]
            for f in pf:
                scorers[sf].set_ligand_from_file(f); arr=scorers[sf].score()
                scores.append(round(float(arr[0]),3))
            r[f"{sf}_rescore_all_poses"]=scores
        r["vinardo_top_pose"]=r["vinardo_rescore_all_poses"][0]
        r["vinardo_best_pose"]=min(r["vinardo_rescore_all_poses"])
# vinardo rank within detail set
for i,r in enumerate(sorted(detail,key=lambda x:x["vinardo_top_pose"]),1): r["vinardo_rank_in_detail"]=i
out={"status_counts_expansion":status_counts,"n_combined_ok":len(rows),
     "n_expansion_selected":len(sel),"ranking":[{k:v for k,v in r.items() if k!="poses_path"} for r in rows],
     "detail_top40_plus_refs":[{k:v for k,v in r.items() if k!="poses_path"} for r in detail]}
json.dump(out,open(os.path.join(EXP,"results/analysis.json"),"w"),indent=1)
print(status_counts,"combined ok",len(rows))
for r in rows[:30]:
    print(r["combined_rank"],r["origin"],r["name"],r["top_affinity"])
print("named:")
for r in rows:
    if r["slug"] in named: print(r["combined_rank"],r["name"],r["top_affinity"])
