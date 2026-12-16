#!/usr/bin/env python3
import json, time, urllib.request, urllib.parse, os
BASE="https://www.ebi.ac.uk/chembl/api/data/molecule.json"
out=os.path.expanduser("~/workspace/longevity-screening/ampk/expansion/data/chembl_approved_raw.json")
if os.path.exists(out):
    print("exists",out); raise SystemExit
mols=[]; offset=0; limit=1000
while True:
    q=urllib.parse.urlencode({"max_phase":4,"limit":limit,"offset":offset})
    url=f"{BASE}?{q}"
    for i in range(3):
        try:
            with urllib.request.urlopen(url,timeout=60) as r: d=json.load(r)
            break
        except Exception as e:
            print("retry",e); time.sleep(5)
    batch=d["molecules"]; total=d["page_meta"]["total_count"]
    print(offset,len(batch),total,flush=True)
    for m in batch:
        st=m.get("molecule_structures") or {}
        mols.append({
          "chembl_id":m.get("molecule_chembl_id"),"pref_name":m.get("pref_name"),
          "max_phase":m.get("max_phase"),"molecule_type":m.get("molecule_type"),
          "canonical_smiles":st.get("canonical_smiles"),
          "standard_inchi_key":st.get("standard_inchi_key"),
          "parent_chembl_id":(m.get("molecule_hierarchy") or {}).get("parent_chembl_id"),
          "properties":m.get("molecule_properties"),
        })
    offset+=len(batch)
    if offset>=total or not batch: break
    time.sleep(0.5)
json.dump(mols,open(out,"w"),indent=1)
print("saved",len(mols),out)
