from pathlib import Path
import numpy as np,pandas as pd
from scipy import stats
O=Path('res')
B=Path('../datos16');I=B/'integrado'
def read(p,**kwargs):return pd.read_csv(p,sep='\t',**kwargs)
def save(x,f):x.to_csv(O/(f+'.tsv'),sep='\t',index=False,float_format='%.10g')
p=read(I/'personas.tsv')
assert len(p)==p.id.nunique()==84
P=p.set_index('id')
P['elegible']=P.act.eq(1)&P.adnc.ge(2)&P.casi.notna()
assert P.elegible.sum()==49
L=read(I/'indice_bibliotecas.tsv.gz').rename(columns={'Number of nuclei':'n'})
C=read(O/'cortes_capa.tsv').merge(p[['id','Donor ID']],on='Donor ID',how='left',validate='m:1')
assert C.id.notna().all() and C.n.sum()==1887729 and C.id.nunique()==27
def totals(df):
 z=df[df.Class.str.startswith('Neuronal:')].groupby(['id','Subclass']).n.sum().unstack(fill_value=0)
 z['N']=z.sum(axis=1)
 z['I']=df[df.Class=='Neuronal: GABAergic'].groupby('id').n.sum()
 z['E']=z.N-z.I
 return z
T={r:totals(sub) for r,sub in L.groupby('Brain Region')}
mtg=T['MTG']
S=P.index[P.elegible]
ids=S[mtg.loc[S,'N']>=1000]
assert len(ids)==47
def odds(tb,typ='Sst',den='N'):
 return np.log((tb[typ]+.5)/(tb[den]-tb[typ]+.5))
def partial(a,b,c):
 z=np.column_stack([np.ones(len(a)),c])
 u=np.column_stack([a,b])
 assert np.isfinite(u).all() and np.isfinite(z).all()
 resid=u-z@np.linalg.lstsq(z,u,rcond=None)[0]
 return np.corrcoef(resid.T)[0,1]
base=['braak','cerad','edad','mujer']
def prt(series,idx,co=base):
 return partial(P.loc[idx,'casi'],series.loc[idx],P.loc[idx,co])
def boot_rho(a,b,seed=19122026,R=5999):
 rng=np.random.default_rng(seed)
 def unit(x):
  d=x-x.mean(axis=1)[:,None]
  return d/np.sqrt((d*d).sum(axis=1))[:,None]
 i=rng.integers(len(a),size=(R,len(a)))
 r=np.sum(unit(stats.rankdata(np.asarray(a)[i],axis=1))*unit(stats.rankdata(np.asarray(b)[i],axis=1)),axis=1)
 return [stats.spearmanr(a,b).statistic,*np.nanquantile(r,[.025,.975])]
def fit(x,y):
 return np.linalg.lstsq(np.c_[np.ones(len(y)),x],y,rcond=None)[0]
