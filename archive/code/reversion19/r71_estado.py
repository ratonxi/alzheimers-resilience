"""Preparar estimaciones de estado de núcleos Sst. Caché local sin nombres de personas."""
from r7_rab_lector import *
from pathlib import Path
import numpy as np,pandas as pd,sys,time
BINS=['corto','menor','medio','largo','muy_largo']
MARKER=list(dict.fromkeys('RAB3A RAB3B RAB3C RAB3D RPH3A SYP SYN1 SYT1 SNAP25 STXBP1 GAD1 GAD2 SLC32A1 SST VGF SCG2 SCG3 FOS EGR1 RSRP1 RIMS1 CCK CNR1 ATP6V1D ATP6V1A ATP6V1B2 ATP6V0A1 ATP6V0C PCSK2 CADPS NRXN3 NPY CAP2 DDIT3'.split()+FIVE))
SYN=['SYP','SYN1','SYT1','SNAP25','STXBP1']
def ingredients(cache):
 t=load_more(cache)
 p=cache/'perfiles_anchos.npz'
 with np.load(p,allow_pickle=False)as data: mix=pd.DataFrame(data['x'].astype(float),columns=data['keys'].astype(str))
 g=pd.read_parquet(cache/'perfiles_genes.parquet').set_index('gen')
 # Antes se separaron los marcadores de R7 y CCK del perfil de longitud.
 for name in set(MARKER)-set(MARKS+['RPH3A','SYP','SYT1','CCK']):
  assert g.at[name,'biotipo']=='protein_coding'
  bp=g.at[name,'bp']
  assert bp>0 and not name.startswith(('MT-','RPS','RPL'))
  k=BINS[np.searchsorted([5000,20000,100000,500000],bp)]
  mix[k]-=t[name].to_numpy(dtype=float)
 assert np.all(mix.to_numpy()>=0)
 assert len(t)==len(mix) and (t.u.values==t.total.values).all()
 log=np.log((mix[BINS].values+.5)/(mix[BINS].sum(axis=1).to_numpy()[:,None]+2.5))
 props=pd.DataFrame(log[:,[0,1,3,4]]-log[:,2:3],columns=['comp_'+c for c in [BINS[j]for j in [0,1,3,4]]])
 for c in ['ribo','lnc','glia','malat','otros']:
  props['comp_'+c]=np.log((mix[c].values+.5)/t.u.to_numpy(dtype=float))
 assert np.isfinite(props).all().all()
 return t,props
def meta(t,old):
 s=pd.read_parquet(old/'diez_sst.parquet',columns=['region','subtipo','method','id','key','n','g'])
 assert (t.key.values==s.key.values).all() and s.key.is_unique
 assert (t.u.values==s.n.values).all() and (t.g.values==s.g.values).all()
 for i,j in [('tipo','method'),('region','region'),('sub','subtipo')]:
  assert np.all(t[i].astype(str).values==s[j].astype(str).values)
 a=pd.DataFrame({'id':s.id,'grupo':t.grupo}).drop_duplicates()
 assert len(a)==84 and a.id.nunique()==a.grupo.nunique()==84
 m=pd.read_parquet(old/'diez_resumen.parquet',columns=['region','method','id','rin','tau','ab','lg_t','lg_a'])
 m=m.merge(a,how='left',on='id',validate='m:1').rename(columns={'method':'tipo'})
 m=m.drop(columns='id')
 for j in ['region','tipo']:m[j]=m[j].astype(str)
 m['bloque']=m.region+'_'+m.tipo
 m['fila']=np.arange(len(m))
 assert m.grupo.notna().all()and len(m)==598 and m.tau.notna().sum()==563
 assert np.allclose(m.lg_t,np.log(.01+m.tau),equal_nan=True)and np.allclose(m.lg_a,np.log(.01+m.ab),equal_nan=True)
 fac=t[['grupo','region','tipo']].merge(m[['grupo','region','tipo','fila']],how='left',on=['grupo','region','tipo'],validate='m:1').fila
 assert fac.notna().all() and fac.nunique()==len(m)and fac.index.equals(t.index)
 m['alta']=pd.Series(t.alta.to_numpy()).groupby(fac).first().to_numpy()
 return m,fac
def masks(t):
 ok=~t.falla.astype(bool)
 return {'principal':ok&t.u.between(4000,35000)&t.g.ge(1500),'sin_umbral':ok,'alto':ok&t.u.between(10000,60000)&t.g.ge(2500)}
def aggregate(cache,old):
 target=cache/'estado71';target.mkdir(parents=True,exist_ok=True)
 t,p=ingredients(cache);print('Controles de ARN',p.shape,flush=True)
 m,k=meta(t,old);print('Tejidos',len(m),flush=True)
 t['log_u']=np.log(t.u.astype(float))
 t['log_g']=np.log(t.g.astype(float))
 qual=t[['log_u','log_g','mito','doblete']].astype(float).add_prefix('qc_')
 sub=pd.get_dummies(t['sub'],dtype=float,prefix='s',prefix_sep='_')
 g=t[MARKER]
 detects=g.gt(0).astype(float)
 log=pd.DataFrame(np.log1p(g.to_numpy(float)*(10000./t.u.to_numpy(float)[:,None])),columns=MARKER)
 prev=pd.DataFrame({'pct_'+v:(t.estado==i).astype(float)for i,v in enumerate(['ninguna','solo_VGF','solo_SST','ambas'])})
 prev['pct_tres']=prev.pct_ambas*detects.RAB3B
 prev['pct_ninguna_RAB']=prev.pct_ninguna*detects.RAB3B
 l=pd.DataFrame(dict(rapidas=log[SYN].mean(axis=1),cinco=log[FIVE].mean(axis=1),V=log.VGF-log[['SCG2','SCG3']].mean(axis=1),RAB_B_C=log.RAB3B-log.RAB3C))
 for name in ['RPH3A','RAB3B','RAB3C','SYP','GAD2','SLC32A1','VGF','ATP6V1D','ATP6V1A']:
  l[name+'_rel']=log[name]-l.rapidas if name not in SYN else log[name]-log[[p for p in SYN if p!=name]].mean(axis=1)
 wide=pd.concat([qual,p,sub,prev,detects.add_prefix('pct_'),log.add_prefix('log_'),l.add_prefix('log_')],axis=1)
 assert wide.columns.is_unique and np.isfinite(wide.values).all()
 for name,ok in masks(t).items():
  vals=wide.loc[ok].groupby(k.loc[ok])
  a=vals.mean()
  a['qc_sd_u']=vals.qc_log_u.std(ddof=0)
  a['qc_sd_g']=vals.qc_log_g.std(ddof=0)
  a['n']=vals.size()
  n=a.n
  assert n.sum()==ok.sum()
  corr=n/(n-1).where(n>1)
  a['pct_exceso']=(a.pct_ambas-a.pct_SST*a.pct_VGF)*corr
  a['pct_exceso_RAB']=(a.pct_tres-a.pct_ambas*a.pct_RAB3B)*corr
  a['pct_exceso_cero_RAB']=(a.pct_ninguna_RAB-a.pct_ninguna*a.pct_RAB3B)*corr
  a['logOR_SST_VGF']=np.log((a.pct_ambas*n+.5)*(a.pct_ninguna*n+.5)/((a.pct_solo_SST*n+.5)*(a.pct_solo_VGF*n+.5)))
  assert np.allclose(a.pct_ambas+a.pct_ninguna+a.pct_solo_SST+a.pct_solo_VGF,1.)
  lib=t.loc[ok,'u'].groupby(k.loc[ok]).sum()
  raw=g.loc[ok].astype(float).groupby(k.loc[ok]).sum()
  bulk=np.log2((raw+.5).div(lib,axis=0)*1.e6)
  bulk['RAB_B_C']=bulk.RAB3B-bulk.RAB3C
  for q in ['RAB3B','RPH3A','GAD2','ATP6V1D','SYP','VGF']:bulk[q+'_rel']=bulk[q]-bulk[[h for h in SYN if h!=q]].mean(axis=1)
  a=pd.concat([a,bulk.add_prefix('pb_')],axis=1)
  a[a.columns[a.columns.str.startswith('pct_')]]*=100.
  z=m.join(a,on='fila').dropna(subset=['n']).copy()
  assert z.grupo.notna().all()
  print(name,len(z),z.n.sum(),len(z[(z.n>=30)&z.tau.notna()]),flush=True)
  z.to_parquet(target/(name+'.parquet'),index=False)
if __name__=='__main__':aggregate(*map(Path,sys.argv[1:]))
