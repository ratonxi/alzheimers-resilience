from regionales import *
from scipy.linalg import qr
from scipy.special import stdtr
from pathlib import Path
from functools import lru_cache
import csv,io
def key_file():
 p=next(F.glob('PXD040*.xlsx'))
 w=CalamineWorkbook.from_path(str(p))
 u=w.get_sheet_by_index(1).to_python()
 raw=pd.DataFrame(u[1:],columns=u[0])
 # Use only the minimal public fields needed by this analysis.
 d=raw[['batch.channel','IndividualID','BrainRegion','JohnsonDiagnosis','ageAtDeath.years','CheckOldMatch']].copy()
 d.columns=['ch','persona','zona','dx','edad','original']
 d['original']=pd.to_numeric(d.original,errors='coerce')
 d['edad']=pd.to_numeric(d.edad,errors='coerce')
 d['lote']=d.ch.str.split('.').str[0]
 d['tag']=d.ch.str.split('.').str[-1]
 d['tipo']=d.tag.str[-1]
 d['ref']=d.dx.eq('GIS')
 d['uso']=d.dx.isin(['AD','AsymAD','Control'])
 d['alta']=d.dx.isin(['AD','AsymAD'])
 d['libre']=d.dx.eq('AsymAD').astype(float)
 assert d.ch.is_unique and d.ref.sum()==26 and d[d.ref].lote.nunique()==26
 assert d[d.uso].groupby('persona').dx.nunique().max()==1 and not d[d.uso].duplicated(['persona','zona']).any()
 return d.set_index('ch')
def mk():
 f=C/'hurst19.parquet';a=C/'hurst_design.parquet'
 if not f.exists() or not a.exists():
  w=CalamineWorkbook.from_path(str(F/'mmc11.xlsx'))
  t=w.get_sheet_by_index(19).to_python()
  u=pd.DataFrame(t[2:],columns=t[1])
  d=key_file()
  assert set(d.index)==set(u.columns[-286:])
  meta=u[['UniqueID','Accession','50% Cutoff']].copy()
  meta.columns=['par','uniprot','elegida']
  assert meta.par.is_unique
  meta['gen']=meta.par.str.split('|',regex=False).str[0]
  meta.to_parquet(a,index=False)
  q=u[d.index].apply(pd.to_numeric,errors='coerce')
  x=q.T.copy();x.columns=meta.par.values
  x.to_parquet(f)
 w=CalamineWorkbook.from_path(str(F/'mmc11.xlsx'))
 pub={}
 for n,reg in [(1,'BA6'),(2,'BA37')]:
  y=w.get_sheet_by_index(n).to_python()
  out=pd.DataFrame(y[3:],columns=y[2])
  g=out[['ProteinID','diff AsymAD-AD','AsymAD-AD','diff Control-AD','Control-AD','NETcolors']].copy()
  g.columns=['par','delta','p','control','pc','modulo']
  g=g[g.par.ne('')].copy()
  assert set(g[g.par.duplicated(keep=False)].par)=={'BAX|Q07812'}
  g=g[~g.par.duplicated(keep=False)].copy()
  for s in ['delta','p','control','pc']:g[s]=pd.to_numeric(g[s],errors='coerce')
  pub[reg]=g.set_index('par')
 return pd.read_parquet(f),pd.read_parquet(a),pub
def summary():
 d=key_file();x,m,p=mk()
 print(x.shape,m.shape,m.par.nunique(),m.uniprot.nunique(),m.elegida.value_counts())
 print('valid',x.shape,x.notna().mean().mean(),x.min().min(),x.max().max())
 print('paper',[(k,len(v),len(v.index.intersection(x.columns)),v.delta.describe()[['mean','std']].values) for k,v in p.items()])
 for z,u in d[d.uso].groupby('zona'):
  print(z,u.groupby('dx').edad.agg(['size','count','mean']).round(2))
 print('n calc')
 print(d.loc[d.uso].groupby('dx').original.value_counts())
 print(x.loc[d.uso].notna().sum(axis=1).describe())
if __name__=='__main__':summary()
