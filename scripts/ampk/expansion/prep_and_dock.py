#!/usr/bin/env python3
"""Prep (ETKDGv3/MMFF-UFF/Meeko, same as ampk/scripts/prep_library.py) and
dock (nampt/scripts/dock.py: 20A box, exhaustiveness 8, 9 poses) expansion
compounds. Checkpointed per compound; resumable; parallel workers optional.
Usage: prep_and_dock.py --library data/library_selected.json --workers 1 [--limit N] [--only slug,...]
Run from ampk/expansion/."""
import argparse, json, os, subprocess, sys, time, concurrent.futures
ROOT=os.path.expanduser("~/workspace/longevity-screening")
EXP=os.path.join(ROOT,"ampk/expansion")
VENV_PY=os.path.join(ROOT,"venv/bin/python")
RECEPTOR=os.path.join(ROOT,"ampk/data/4CFE/receptor.pdbqt")
BOX=os.path.join(ROOT,"ampk/data/4CFE/box_center.txt")

def prep_one(entry):
    slug=entry["slug"]; sdf=os.path.join(EXP,"lib",slug+".sdf"); pdbqt=os.path.join(EXP,"lib",slug+".pdbqt")
    if os.path.exists(pdbqt) and os.path.getsize(pdbqt)>0:
        return {"slug":slug,"prep_status":"ok_cached","prep_seconds":0}
    t0=time.time()
    code=f'''
import os
from rdkit import Chem
from rdkit.Chem import AllChem
smi={entry["smiles"]!r}; out={sdf!r}
mol=Chem.MolFromSmiles(smi)
if mol is None: raise SystemExit("bad_smiles")
mol=Chem.AddHs(mol); ok=False
for seed in (42,1,7,123):
    p=AllChem.ETKDGv3(); p.randomSeed=seed; p.numThreads=1; p.useRandomCoords=True
    if AllChem.EmbedMolecule(mol,p)==0: ok=True; break
if not ok: raise SystemExit("embed_failed")
try:
    props=AllChem.MMFFGetMoleculeProperties(mol)
    if props is None: raise ValueError
    AllChem.MMFFOptimizeMolecule(mol,maxIters=500)
except Exception:
    AllChem.UFFOptimizeMolecule(mol,maxIters=500)
w=Chem.SDWriter(out); w.write(mol); w.close()
'''
    try:
        r=subprocess.run([VENV_PY,"-c",code],capture_output=True,text=True,timeout=300)
        if r.returncode!=0:
            return {"slug":slug,"prep_status":"prep_failed","prep_seconds":round(time.time()-t0,1),"error":(r.stdout+r.stderr)[-500:]}
        r=subprocess.run([os.path.join(ROOT,"venv/bin/mk_prepare_ligand.py"),"-i",sdf,"-o",pdbqt],capture_output=True,text=True,timeout=300)
        if r.returncode!=0 or not os.path.exists(pdbqt):
            return {"slug":slug,"prep_status":"meeko_failed","prep_seconds":round(time.time()-t0,1),"error":(r.stdout+r.stderr)[-500:]}
    except subprocess.TimeoutExpired:
        return {"slug":slug,"prep_status":"prep_timeout","prep_seconds":round(time.time()-t0,1)}
    return {"slug":slug,"prep_status":"ok","prep_seconds":round(time.time()-t0,1)}

def dock_one(entry,timeout=1200):
    slug=entry["slug"]; out_dir=os.path.join(EXP,"results/screen",slug)
    os.makedirs(out_dir,exist_ok=True)
    result_path=os.path.join(out_dir,"result.json")
    if os.path.exists(result_path):
        try:
            r=json.load(open(result_path))
            if r.get("status") in ("ok","timeout","prep_failed","meeko_failed","prep_timeout","failed"):
                return r
        except Exception: pass
    prep=prep_one(entry)
    if prep["prep_status"] not in ("ok","ok_cached"):
        rec={**{k:entry.get(k) for k in ("name","slug","chembl_id","smiles","inchikey","mw","logp","rotb")},
             "status":prep["prep_status"],"prep_seconds":prep["prep_seconds"],"error":prep.get("error","")}
        json.dump(rec,open(result_path,"w"),indent=1); return rec
    ligand=os.path.join(EXP,"lib",slug+".pdbqt"); t0=time.time()
    try:
        proc=subprocess.run([VENV_PY,os.path.join(ROOT,"nampt/scripts/dock.py"),RECEPTOR,ligand,BOX,out_dir],
                            capture_output=True,text=True,timeout=timeout)
        dt=time.time()-t0
        if proc.returncode!=0:
            rec={"status":"failed","error":(proc.stdout+proc.stderr)[-1000:]}
        else:
            energies=json.load(open(os.path.join(out_dir,"energies.json")))
            rec={"status":"ok","top_affinity":energies[0]["affinity"],"poses":energies,"n_poses":len(energies)}
    except subprocess.TimeoutExpired:
        dt=time.time()-t0; rec={"status":"timeout"}
    rec={**{k:entry.get(k) for k in ("name","slug","chembl_id","smiles","inchikey","mw","logp","rotb")},
         **rec,"prep_seconds":prep["prep_seconds"],"dock_seconds":round(dt,1)}
    json.dump(rec,open(result_path,"w"),indent=1)
    return rec

def main():
    ap=argparse.ArgumentParser(); ap.add_argument("--library",required=True)
    ap.add_argument("--workers",type=int,default=1); ap.add_argument("--timeout",type=int,default=1200)
    ap.add_argument("--only",default=""); ap.add_argument("--summary",default=os.path.join(EXP,"results/screen_summary.json"))
    args=ap.parse_args()
    data=json.load(open(args.library)); compounds=data["compounds"] if isinstance(data,dict) else data
    if args.only:
        keep=set(args.only.split(",")); compounds=[c for c in compounds if c["slug"] in keep]
    os.makedirs(os.path.join(EXP,"lib"),exist_ok=True); os.makedirs(os.path.join(EXP,"results/screen"),exist_ok=True)
    done=0; t_start=time.time(); results=[]
    # load existing results for summary completeness
    def write_summary():
        allres=[]
        for c in compounds:
            p=os.path.join(EXP,"results/screen",c["slug"],"result.json")
            if os.path.exists(p):
                try: allres.append(json.load(open(p)))
                except Exception: pass
        json.dump(allres,open(args.summary,"w"),indent=1)
        return allres
    if args.workers<=1:
        for c in compounds:
            r=dock_one(c,args.timeout); done+=1
            print(f"[{done}/{len(compounds)}] {r['slug']} {r.get('name')} {r['status']} top={r.get('top_affinity')} dock={r.get('dock_seconds')}s elapsed={time.time()-t_start:.0f}s",flush=True)
            if done%10==0: write_summary()
    else:
        with concurrent.futures.ThreadPoolExecutor(max_workers=args.workers) as ex:
            futs={ex.submit(dock_one,c,args.timeout):c for c in compounds}
            for fut in concurrent.futures.as_completed(futs):
                r=fut.result(); done+=1
                print(f"[{done}/{len(compounds)}] {r['slug']} {r.get('name')} {r['status']} top={r.get('top_affinity')} dock={r.get('dock_seconds')}s elapsed={time.time()-t_start:.0f}s",flush=True)
                if done%10==0: write_summary()
    allres=write_summary()
    from collections import Counter
    print("DONE",Counter(r["status"] for r in allres),"elapsed",round(time.time()-t_start),flush=True)
if __name__=="__main__": main()
