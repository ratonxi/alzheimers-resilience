from recursos import *
sys.path.insert(0,str(DATA/'vendor'))
import pandas as pd,numpy as np,h5py
from scipy import stats,sparse
I=B/'integrado';OTH=D.parent/'plataforma19'/'res'
def read(p,**kw):return pd.read_csv(p,sep='\t',**kw)
def save(x,f):x.to_csv(R/(f+'.tsv'),sep='\t',index=False,float_format='%.10g')
P=read(I/'personas.tsv').set_index('id')
P['elegible']=P.act.eq(1)&P.adnc.ge(2)&P.casi.notna()
assert P.elegible.sum()==49
L=read(I/'indice_bibliotecas.tsv.gz').rename(columns={'Number of nuclei':'n'})
def totals(df):
 z=df[df.Class.str.startswith('Neuronal:',na=False)].groupby(['id','Subclass'],observed=True).n.sum().unstack(fill_value=0)
 z['N']=z.sum(axis=1)
 z['I']=df[df.Class=='Neuronal: GABAergic'].groupby('id',observed=True).n.sum()
 z['E']=z.N-z.I
 return z
T={r:totals(sub) for r,sub in L.groupby('Brain Region')}
mtg=T['MTG']
S=P.index[P.elegible]
ids=S[mtg.loc[S,'N']>=1000]
assert len(ids)==47
def odds(tb,typ='Sst',den='N'):
 return np.log((tb[typ]+.5)/(tb[den]-tb[typ]+.5))
def readcol(obs,key):
 a=obs[key]
 if isinstance(a,h5py.Group):
  cats=a['categories']
  if cats.dtype.kind in 'SO':cats=cats.asstr()[:]
  else:cats=cats[:]
  return pd.Categorical.from_codes(a['codes'][:],categories=cats)
 if a.dtype.kind in 'SO':return a.asstr()[:]
 return a[:]
def show_h5(h):
 print('root',list(h.keys()))
 for key in ['X','layers','obs','var','obsm','uns']:
  if key not in h:continue
  t=h[key];print(key,dict(t.attrs).get('shape'),getattr(t,'shape',''),end=' ')
  if isinstance(t,h5py.Group):
   print(list(t.keys())[-28:])
   if 'data' in t:print(t['data'].shape,t['data'].dtype,t['data'][:6],t.attrs.get('encoding-type'))
  else:print(t.dtype,t[:2,:5])
if __name__=='__main__':
 import sklearn,lightgbm,shapely
 print(P.columns.to_list(),L.columns.to_list(),mtg.columns.to_list())
 print(P[['tau_MTG','ab_MTG','neun','pmi','adnc','rin','ph']].describe().round(3))
 with h5py.File(DATA/files['MER']) as f:show_h5(f)
 print('OK')
