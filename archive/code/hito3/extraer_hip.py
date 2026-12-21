from pathlib import Path
import numpy as np,pandas as pd,gzip,csv,hashlib
from tejido import pre,post
P=Path(__file__).resolve().parent
raw=P.parent/'hito';out=P/'entrada'
def geo_meta(f):
 with gzip.open(raw/f,'rt',errors='ignore') as g:
  rows={}
  for l in g:
   if l.startswith('!series_matrix_table_begin'):break
   if l.startswith('!Sample_'):
    a=next(csv.reader([l],delimiter='\t'));k=a[0];r=a[1:]
    if k=='!Sample_characteristics_ch1':
     k=r[0].split(': ')[0];r=[v.split(': ',1)[-1] for v in r]
    rows[k]=r
 return pd.DataFrame(rows).set_index('!Sample_geo_accession')
def annot():
 with gzip.open(raw/'GPL96.gz','rt',errors='ignore') as a:
  for l in a:
   if l.startswith('!platform_table_begin'):break
  p=pd.read_csv(a,sep='\t',usecols=[0,2],dtype=str).dropna()
 p=p[p['Gene symbol'].str.fullmatch(r'[A-Za-z0-9][A-Za-z0-9.-]*')]
 return p.set_index('ID')['Gene symbol']
def prepare():
 arr=np.load(raw/'entrada'/'arn.npz')
 g=arr['genes'].astype(str)
 k=pd.read_csv(out/'kentucky.csv')
 km=geo_meta('GSE1297.gz')
 for c,target in [('mmse','mmse'),('age','edad'),('nft','nft'),('braak','braak')]:assert np.allclose(km[c].astype(float),k[target])
 k['grupo']=km.group.to_numpy()
 K=arr['ken'].astype(float)
 f='GSE84422_96.gz';a=geo_meta(f)
 m=a[a['brain region']=='Hippocampus']
 mt=a[a['brain region']=='Middle Temporal Gyrus']
 assert m['subject id'].is_unique
 msm=pd.read_csv(out/'mount.csv');bridge=dict(zip(mt['subject id'],msm.id))
 h=pd.DataFrame(index=m.index);h['id']=['H%03d'%(j+1) for j in range(len(h))]
 h['id_mtg']=m['subject id'].map(bridge)
 for c,key in [('edad','age'),('cdr','clinical dementia rating'),('braak','braak neurofibrillary tangle score'),('placas','average neuritic plaque density'),('ovillos','sum of neurofibrillary tangles density in multiple brain regions'),('pmi','postmortem interval minutes'),('ph','ph')]:
  h[c]=pd.to_numeric(m[key],errors='coerce')
 h['mujer']=m.Sex.str.lower().str.startswith('f').astype(int)
 print(h.isna().sum().to_dict(),len(h))
 probe=annot()
 with gzip.open(raw/f,'rt',errors='ignore') as f1:
  for l in f1:
   if l.startswith('!series_matrix_table_begin'):break
  x=pd.read_csv(f1,sep='\t',usecols=['ID_REF',*m.index,*mt.index],index_col='ID_REF',low_memory=False)
 x=x.loc[x.index.intersection(probe.index)]
 x=x.groupby(probe.reindex(x.index)).mean().T[g]
 assert np.allclose(x.loc[mt.index],arr['mount']) and x.index.is_unique
 H=x.loc[m.index].values.astype(np.float32)
 assert np.isfinite(H).all() and np.isfinite(K).all()
 np.savez_compressed(out/'hipocampo.npz',genes=g,kentucky=K.astype(np.float32),sinai=H)
 k[['id','grupo','mmse','edad','mujer','braak','nft','pmi']].to_csv(out/'k_hip.csv',index=False)
 h.to_csv(out/'m_hip.csv',index=False)
if __name__=='__main__':prepare()
