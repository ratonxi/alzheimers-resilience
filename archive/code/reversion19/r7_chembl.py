"""Censo, comprobación del tipo de ensayo y procedencia. No realiza optimización ni predice exposición."""
from pathlib import Path
import numpy as np,pandas as pd,json,re,sys
from rdkit import Chem, rdBase
from rdkit.Chem import Descriptors
ROOT='https://www.ebi.ac.uk/chembl/api/data/'
def fetch():
 from origenes import public
 def get(name,link):
  return json.loads(public('R7_'+name+'.json',ROOT+link).read_text('utf8'))
 print(get('ChEMBLstatus','status.json')['chembl_db_version'])
 for t in ['CHEMBL1804','CHEMBL1853']:
  tt=get('tipo_'+t,'target/'+t+'.json')
  assert tt['organism']=='Homo sapiens'
  offset=0
  while True:
   w=get(f'actividad_{t}_{offset}',f'activity.json?target_chembl_id={t}&pchembl_value__gte=7.0&limit=500&offset={offset}&only=molecule_chembl_id,molecule_pref_name,canonical_smiles,standard_type,standard_value,pchembl_value,assay_type,assay_chembl_id,assay_description,bao_label,standard_relation')
   print(t,offset,len(w['activities']),flush=True)
   if not w['page_meta'].get('next'):break
   offset+=500
   assert offset<10000
def census(src,out):
 rows=[];methods=[];reports=[]
 for t,label in [('CHEMBL1804','SSTR2'),('CHEMBL1853','SSTR4')]:
  data=[]
  for p in sorted(src.glob('R7_actividad_'+t+'_*.json'),key=lambda p:int(p.stem.split('_')[-1])):
   w=json.loads(p.read_text('utf8'))
   assert len(data)==int(w['page_meta']['offset'])
   data.extend(w['activities'])
  assert len(data)==int(w['page_meta']['total_count'])
  a=pd.DataFrame(data)
  a['id']=a.molecule_chembl_id
  mw={}
  for u in a.canonical_smiles.dropna().unique():
   m=Chem.MolFromSmiles(u)
   if m is not None:mw[u]=Descriptors.MolWt(m)
  a['menor']=a.canonical_smiles.map(mw).le(600.)
  a['aff']=a.standard_type.isin(['Kd','Ki','IC50','Ki(app)'])
  a['ec']=a.standard_type.eq('EC50')
  a['func']=a.assay_type.eq('F')
  a['agon']=a.assay_description.str.contains(r'\bagonis[tms]|agonistic|agonism',case=False,na=False)
  a['contra']=a.assay_description.str.contains('antagon|inverse agon',case=False,na=False)
  a['paso']=a.assay_description.str.contains(r'brain.plasma|efflux|MDCK|P.glycoprotein|blood.brain|Kp,?uu',case=False,na=False)
  for n,b in [('dos_paginas',a.iloc[:1000]),('completo',a)]:
   c=b[b.menor];g=c.groupby('id')[['aff','ec','func','agon','contra','paso']].max()
   rows.append(dict(receptor=label,target=t,lote=n,registros=len(b),moleculas=b.id.nunique(),registros_pm600=len(c),moleculas_pm600=len(g),con_EC50=g.ec.sum(),con_F=g.func.sum(),con_afinidad_sin_EC50=(g.aff&~g.ec).sum(),con_mencion_agonista=g.agon.sum(),mencion_antagonista=g.contra.sum(),mencion_barrera=g.paso.sum(),rdkit=rdBase.rdkitVersion))
   for (m,j),v in c.groupby(['standard_type','assay_type']):
    methods.append(dict(receptor=label,lote=n,tipo=m,categoria=j,filas=len(v),moleculas=v.id.nunique()))
  for j in ['CHEMBL4863622','CHEMBL5584151','CHEMBL5563332','CHEMBL4451852']:
   sel=a[a.id.eq(j)]
   reports.append(dict(receptor=label,id_equipo=j,filas=len(sel),ec=sel.ec.sum(),funcional=sel.func.sum(),agon=sel.agon.sum(),paso=sel.paso.sum(),primeras_dos_paginas=a.iloc[:1000].id.eq(j).sum()))
 for name,d in [('recuento',rows),('metodos',methods),('equipo',reports)]:
  pd.DataFrame(d).to_csv(out/('r7_chembl_'+name+'.tsv'),sep='\t',index=False)
if __name__=='__main__':
 if '--descargar'in sys.argv:fetch()
 census(Path('fuentes'),Path('res'))
