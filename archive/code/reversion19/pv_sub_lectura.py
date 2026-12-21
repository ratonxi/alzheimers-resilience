"""Lectura y control de ficheros de proteómica del subículo del manuscrito 10.1038/s41380-025-03217-4.
Las matrices son de un modelo murino. Hojas de resultados agregadas, sin cargar perfiles humanos.
"""
from pathlib import Path
import math,sys,hashlib,urllib.request,itertools,warnings
import numpy as np
import pandas as pd
from python_calamine import CalamineWorkbook
from scipy import stats
BASE='https://pmc-oa-opendata.s3.amazonaws.com/PMC12602357.1/'
SOURCES={2:'f9786f541a4fb2781c6045ef31b4af7529f318c4d29043c17c07d4956c839b8c',4:'1c7a12847c0bf0c4945b5b789525aba4a0d5b7eee037bcfa5cace606256ac706'}
AGES=[3,6,12]
CONDITIONS=AGES+['PV']
def workbook(index,root,online=False):
 name=f'41380_2025_3217_MOESM{index}_ESM.xlsx'
 h=SOURCES[index]
 for f in [root/name,root/('PMC12602357__'+name)]:
  if f.is_file():break
 else:
  if not online:raise FileNotFoundError(name)
  f=root/name;f.parent.mkdir(exist_ok=True,parents=True)
  with urllib.request.urlopen(BASE+name,timeout=140)as r:
   b=r.read(15_000_000);assert hashlib.sha256(b).hexdigest()==h
  with f.open('xb')as w:w.write(b)
 assert hashlib.sha256(f.read_bytes()).hexdigest()==h
 return CalamineWorkbook.from_path(str(f))
def block(w,j):
 table=w.get_sheet_by_index(j).to_python()
 return pd.DataFrame(table[1:]),table[0]
def numeric(frame):
 return frame.apply(pd.to_numeric,errors='coerce').to_numpy(float)
def effects(log):
 left,right=log[:,:3],log[:,3:]
 with warnings.catch_warnings():
  warnings.simplefilter('ignore',RuntimeWarning)
  n0=np.isfinite(left).sum(axis=1);n1=np.isfinite(right).sum(axis=1)
  diff=np.nanmean(right,axis=1)-np.nanmean(left,axis=1)
  ratio=np.nanmean(2**right,axis=1)/np.nanmean(2**left,axis=1)
  rss=np.nansum((left-np.nanmean(left,axis=1,keepdims=True))**2,axis=1)+np.nansum((right-np.nanmean(right,axis=1,keepdims=True))**2,axis=1)
  dof=n0+n1-2
  se=np.sqrt(rss/dof*(1./n0+1./n1))
  pv=2*stats.t.sf(np.abs(diff/se),dof)
 m=(n0<2)|(n1<2)
 pv[m]=np.nan
 return diff,ratio,pv
def both(fold,pv,cut=1.2):
 return np.where((pv<.05)&(fold>cut),1,np.where((pv<.05)&(fold<1./cut),-1,0))
def read(root=Path('fuentes'),online=False):
 wk=workbook(2,root,online)
 wv=workbook(4,root,online)
 raw,_=block(wk,0)
 orig,_=block(wv,2)
 orig.columns=['ident','descripcion','gen','ratio_lesion','ratio_pv']
 orig['gen']=orig.gen.str.upper()
 assert orig.shape==(45,5)
 assert raw.shape==(4840,41)
 db={};qs=[]
 for i,stage in enumerate(CONDITIONS):
  pv=stage=='PV'
  u,headers=block(wv if pv else wk,0 if pv else 2*i+2)
  assert u.shape==(4796 if pv else 4840,24)
  j=8 if pv else 11
  z=numeric(u.iloc[:,:6])
  quantities=numeric(u.iloc[:,j+3:j+9])
  assert np.allclose(z,np.log10(quantities),equal_nan=True)
  base=21 if pv else 8
  assert 'p-value'in headers[base]
  logp=pd.to_numeric(u[base],errors='coerce').to_numpy()
  d=pd.DataFrame(dict(gen=u[j].str.upper(),ident=u[j+2],pv=10.**(-logp),ratio=pd.to_numeric(u[19 if pv else 22],errors='coerce'),signo=u[6].eq('+')))
  log=z/np.log10(2.)
  d['positivo']=d.gen.str.fullmatch(r'[A-Z0-9][A-Z0-9.\-]*',na=False)
  d['completo']=np.isfinite(log).all(axis=1)
  d['log']=pd.to_numeric(u[20 if pv else 23],errors='coerce')
  d['log2'],d['ratio_calc'],d['p_calc']=effects(log)
  flag=both(d.ratio,d.pv)
  rec=both(d.ratio_calc,d.p_calc)
  d['pred']=flag;d['rec']=rec
  check=d.completo
  delta=d.ratio_calc-d.ratio
  err=np.abs(-np.log10(d.p_calc)-logp)
  q=dict(etapa=stage,filas=len(d),genes_unicos=d.gen.nunique(),faltas=np.isnan(log).sum(),completas=check.sum(),significativas=d.signo.sum(),p_menor=(d.pv<.05).sum(),pruebas_rec=(d.p_calc<.05).sum(),discord_p_global=int((d.signo!=d.p_calc.lt(.05)).sum()),sube=int((flag>0).sum()),baja=int((flag<0).sum()),dif_ratio=abs(delta[check]).max(),dif_p_log=err[check].max(),dif_clasif=int((flag!=rec).sum()),dif_completa=int(((flag!=rec)&check).sum()))
  qs.append(q)
  if not pv:
   assert np.array_equal(d.ident.to_numpy(),raw[0].to_numpy())
   ref=numeric(raw.iloc[:,23+6*i:29+6*i])
   jj=[0,1,2,3,5,4]if stage==12 else list(range(6))
   assert np.allclose(ref[:,jj],quantities,atol=.000001)
   q['cambio_orden']=int(np.sum(np.array(jj)!=np.arange(6)))
  db[stage]=(d,log)
 return db,orig,pd.DataFrame(qs),raw
def clean(db,tag='unico',raw=None):
 series=[];renames=[]
 for i,stage in enumerate(CONDITIONS):
  d,z=db[stage]
  if raw is not None and i<3:
   val=numeric(raw.iloc[:,5+i*6:11+i*6])
   z=np.log2(np.where(val>0,val,np.nan))
  t=pd.DataFrame(z)
  if tag=='acceso':
   k=d.ident.str.fullmatch(r'[A-Za-z0-9\-]+',na=False)&~d.ident.duplicated(keep=False)
   code=d.ident
  elif tag in ['unico','mediana','primero']:
   k=d.positivo.copy()
   code=d.gen.copy()
   if tag=='unico':k&=~code.duplicated(keep=False)
   if tag=='primero':k&=~code.duplicated(keep='first')
  else:raise KeyError(tag)
  k&=np.isfinite(z).all(axis=1)
  t=t.loc[k];t.index=code[k]
  if tag=='mediana':t=t.groupby(level=0).median()
  assert t.index.is_unique
  series.append(t);renames.append(d.loc[k].set_index(code[k]).ident)
 idx=series[0].index
 for t in series[1:]:idx=idx.intersection(t.index)
 idx=idx.sort_values()
 X=np.stack([m.loc[idx].to_numpy().T for m in series])
 assert X.shape==(4,6,len(idx))and np.isfinite(X).all()
 if tag=='unico':
  eq=np.array([v.loc[idx].to_numpy()for v in renames])
  assert np.all(eq[:3]==eq[0])
 return idx,X
def author(db,u):
 out=[]
 for a,(d,z)in db.items():
  # Una coincidencia de acceso y símbolo debe ser única antes de poder verificar el resultado.
  m=d.loc[~d.duplicated(['gen','ident'],keep=False)]
  t=u.merge(m,on=['gen','ident'],how='left',validate='m:1')
  q=t.ratio_pv if a=='PV'else t.ratio_lesion
  out.append(dict(etapa=a,n=len(t),coinciden=t['log'].notna().sum(),cercanas=(abs(q-t.log)<.001).sum(),error_max=abs(q-t.log).max(),filtro_incluido=(t.pred.fillna(0)!=0).sum()))
 return pd.DataFrame(out)
if __name__=='__main__':
 db,u,diag,a=read()
 print(diag.round(6).to_string(index=False),flush=True);print(author(db,u).to_string(index=False))
 for tag in ['unico','mediana','acceso']:
  idx,X=clean(db,tag);print(tag,X.shape,set('VGF SCG2 SCG3 SYP SYN1 SYT1 SNAP25 STXBP1 RPH3A RAB3A RSRP1 LONP1 CAP2 FBXW7 DDIT3'.split())-set(idx))
