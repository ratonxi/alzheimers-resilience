"""Censo público de ChEMBL para P-gp y BCRP. Se descargan dianas completas, sin enviar listas."""
from pathlib import Path
import pandas as pd,numpy as np,json
ROOT='https://www.ebi.ac.uk/chembl/api/data/'
TARGETS={'CHEMBL4302':('ABCB1',15774),'CHEMBL5393':('ABCG2',5193)}
def fetch():
 from origenes import public
 for tid,(g,n)in TARGETS.items():
  offset=0
  while offset<n:
   cols='activity_id,assay_chembl_id,assay_description,assay_type,bao_label,canonical_smiles,data_validity_comment,document_chembl_id,molecule_chembl_id,parent_molecule_chembl_id,potential_duplicate,standard_relation,standard_type,standard_units,standard_value,activity_comment,standard_text_value'
   url=f'activity.json?target_chembl_id={tid}&limit=1000&offset={offset}&order_by=activity_id&only={cols}'
   p=public(f'R71_abc_{tid}_{offset}.json',ROOT+url,wait=90)
   q=json.loads(p.read_bytes())
   assert q['page_meta']['total_count']==n and q['page_meta']['offset']==offset
   print(tid,offset,len(q['activities']),flush=True)
   assert q['activities']
   offset+=len(q['activities'])
  assert offset==n
def load(src):
 rows=[]
 for t,(g,n)in TARGETS.items():
  v=[]
  for p in sorted(src.glob('R71_abc_'+t+'_*.json'),key=lambda p:int(p.stem.split('_')[-1])):
   w=json.loads(p.read_bytes())
   assert len(v)==w['page_meta']['offset']
   v.extend(w['activities'])
  d=pd.DataFrame(v)
  assert len(d)==n and d.activity_id.is_unique and d.activity_id.is_monotonic_increasing
  rows.append(d.assign(diana_abc=g))
 return pd.concat(rows,ignore_index=True)
if __name__=='__main__':
 from origenes import F
 fetch()
 d=load(F)
 print(d.groupby('diana_abc').molecule_chembl_id.nunique())
