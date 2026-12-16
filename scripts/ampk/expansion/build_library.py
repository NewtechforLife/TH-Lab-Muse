#!/usr/bin/env python3
import json, os, re, csv, collections
from rdkit import Chem, RDLogger
from rdkit.Chem import Descriptors, Crippen, Lipinski, rdMolDescriptors
from rdkit.Chem.MolStandardize import rdMolStandardize
RDLogger.DisableLog('rdApp.*')
ROOT=os.path.expanduser("~/workspace/longevity-screening")
raw=json.load(open(f"{ROOT}/ampk/expansion/data/chembl_approved_raw.json"))
existing=json.load(open(f"{ROOT}/ampk/lib/library.json"))
def parent_mol(smi):
    m=Chem.MolFromSmiles(smi)
    if m is None: return None
    try:
        m=rdMolStandardize.FragmentParent(m)
        m=rdMolStandardize.Uncharger().uncharge(m)
    except Exception:
        # largest fragment fallback
        frags=Chem.GetMolFrags(m,asMols=True)
        m=max(frags,key=lambda x:x.GetNumHeavyAtoms())
    try:
        Chem.SanitizeMol(m)
    except Exception:
        return None
    return m
def inchikey(m):
    try: return Chem.MolToInchiKey(m)
    except Exception: return None
ex_const=set(); ex_full=set()
for e in existing:
    m=parent_mol(e["isomeric_smiles"])
    if m:
        ik=inchikey(m)
        if ik: ex_full.add(ik); ex_const.add(ik.split("-")[0])
stats=collections.Counter(); cand={}
for r in raw:
    stats['raw']+=1
    smi=r.get("canonical_smiles")
    if not smi: stats['no_smiles']+=1; continue
    m=parent_mol(smi)
    if m is None or m.GetNumHeavyAtoms()==0: stats['parse_fail']+=1; continue
    # exclude metals / inorganic: require carbon and only common organic elements
    elems={a.GetSymbol() for a in m.GetAtoms()}
    if 'C' not in elems or not elems.issubset({'C','H','N','O','S','P','F','Cl','Br','I','B','Se'}):
        stats['nonorganic']+=1; continue
    mw=Descriptors.MolWt(m); logp=Crippen.MolLogP(m)
    hbd=Lipinski.NumHDonors(m); hba=Lipinski.NumHAcceptors(m)
    viol=sum([mw>500,logp>5,hbd>5,hba>10])
    if not (200<=mw<=600): stats['mw']+=1; continue
    if logp>5.5: stats['logp']+=1; continue
    if viol>1: stats['lipinski']+=1; continue
    ik=inchikey(m)
    if not ik: stats['no_inchikey']+=1; continue
    if ik.split("-")[0] in ex_const: stats['existing47']+=1; continue
    if ik in cand:
        stats['dup_parent']+=1
        cand[ik]['alt_chembl_ids'].append(r['chembl_id'])
        if not cand[ik]['name'] and r.get('pref_name'): cand[ik]['name']=r['pref_name']
        continue
    name=r.get('pref_name') or r['chembl_id']
    cand[ik]={
      "name":name,"chembl_id":r['chembl_id'],"alt_chembl_ids":[],
      "parent_chembl_id":r.get('parent_chembl_id'),
      "smiles":Chem.MolToSmiles(m,isomericSmiles=True),
      "inchikey":ik,"mw":round(mw,2),"logp":round(logp,2),"hbd":hbd,"hba":hba,
      "tpsa":round(rdMolDescriptors.CalcTPSA(m),2),
      "rotb":Lipinski.NumRotatableBonds(m),
      "heavy_atoms":m.GetNumHeavyAtoms(),
      "formula":rdMolDescriptors.CalcMolFormula(m),
      "lipinski_violations":viol,"max_phase":4,"role":"approved_drug_expansion",
      "source":"ChEMBL max_phase=4, salt-normalized parent",
    }
    stats['kept']+=1
items=sorted(cand.values(),key=lambda x:(x['name'].lower(),x['chembl_id']))
# slugs unique chembl based to avoid name collisions
for i,e in enumerate(items,1):
    e['slug']=e['chembl_id'].lower()
    e['index']=i
out=f"{ROOT}/ampk/expansion/data/library_filtered.json"
json.dump({"stats":dict(stats),"existing_constitution_keys":len(ex_const),"compounds":items},open(out,"w"),indent=1)
with open(f"{ROOT}/ampk/expansion/data/library_filtered.csv","w",newline="") as f:
    w=csv.DictWriter(f,fieldnames=["slug","name","chembl_id","smiles","inchikey","mw","logp","hbd","hba","tpsa","rotb","heavy_atoms","formula","lipinski_violations"])
    w.writeheader()
    for e in items: w.writerow({k:e[k] for k in w.fieldnames})
print(stats)
print("kept",len(items))
print("rotb median/max",sorted(x['rotb'] for x in items)[len(items)//2],max(x['rotb'] for x in items))
print(items[:3])
