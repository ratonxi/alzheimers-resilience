from pathlib import Path
import numpy as np,pandas as pd
from scipy import stats
import sys
D=Path(__file__).parent.resolve()
B=D.parent/'datos16'
I=B/'integrado';M=D/'matrices'
O=D/'resultados';O.mkdir(exist_ok=True)
def read(p,**kwargs):return pd.read_csv(p,sep='\t',**kwargs)
def save(t,name):
 t.to_csv(O/name,index=False,sep='\t',float_format='%.12g')
g=read(I/'genes.tsv',keep_default_na=False).rename(columns={'simbolo':'gen'})
assert g.gen.is_unique and g.Ensembl.is_unique
people=read(I/'personas.tsv')
people=people[(people.act==1)&(people.adnc>=2)&people.casi.notna()].copy()
assert len(people)==49
people=people.rename(columns={'nucleos':'nucleo_histo'})
co=['edad','mujer','estudios','adnc','braak','cerad','tau_MTG','ab_MTG','rin','UMI']
short=[key for key in co if key not in ['tau_MTG','ab_MTG']]
six=['NAMPT','NMNAT2','SARM1','WWC1','NRN1','SYP']
def bh(p):
 a=np.array(p,dtype=float);m=np.isfinite(a);z=a.copy();z[m]=stats.false_discovery_control(a[m],method='bh')
 return z
def holm(p):
 a=np.asarray(p); order=np.argsort(a);b=a.copy()
 b[order]=np.minimum(1,np.maximum.accumulate(a[order]*np.arange(len(a),0,-1)))
 return b
def rank(x):return stats.rankdata(x,axis=0,method='average')
def center(x):return x-x.mean(axis=0)
def unit(x):
 norm=np.linalg.norm(x,axis=0)
 return x/np.where(norm>1e-10,norm,np.nan)
def design(t,cols=co):
 a=t[cols].to_numpy(dtype=float)
 assert np.isfinite(a).all()
 z=rank(a);sd=z.std(axis=0)
 z=center(z[:,sd>1e-10])/sd[sd>1e-10]
 df=len(t)
 X=np.column_stack([np.ones(df),z])
 h=np.eye(df)-X@np.linalg.pinv(X)
 q=np.linalg.matrix_rank(X)
 return h,q,float(np.linalg.cond(X))
def cpm(y):return 1e6*y/y.sum(axis=1,keepdims=True)
def gene_filter(y):
 ge10=(y>=10).sum(axis=0);ge05=(cpm(y)>=.5).sum(axis=0)
 return (ge10*2>=len(y))&(ge05*2>=len(y))
def obs(archivo='L23-IT',mincells=20,ok=False):
 m=read(M/(archivo+'.tsv'));m['rowidx']=np.arange(len(m))
 t=m.merge(people,on='id',validate='1:1')
 with np.load(M/(archivo+'.npz')) as z:
  a=z['X'].astype('int64')
  assert np.array_equal(a.sum(axis=1),m.UMI)
  if ok:
   a=a-z['excluir'].astype('int64');t['nuc']=t.nuc_ok
   t['UMI']=a.sum(axis=1)[t.rowidx]
  assert a.min()>=0
 t=t[t.nuc>=mincells].sort_values('id').reset_index(drop=True)
 return t,a[t.rowidx].astype('float64')
def published(region,subclass):
 p=read(I/'expresion_panel.tsv.gz')
 a=p[(p['Brain Region']==region)&(p.Subclass==subclass)&(p.nucleos>=20)].copy()
 a=a[['id','nucleos','suma_X','protocolos','matriz','fila_npz_0']].rename(columns={'nucleos':'nuc','suma_X':'UMI'})
 a['mixta']=a.protocolos.str.contains('|',regex=False).astype(int)
 t=a.merge(people,on='id',validate='1:1').sort_values('id').reset_index(drop=True)
 assert t.matriz.nunique()==1
 y=np.load(I/'matrices'/t.matriz.iloc[0])['X'][t.fila_npz_0].astype('float64')
 assert np.array_equal(y.sum(axis=1),t.UMI)
 return t,y
def pr(r,df):
 a=np.clip(np.abs(r),0,1-1e-15)
 return stats.t.sf(a*np.sqrt(df/(1-a*a)),df)*2
def model(t,features,cols=co,target='casi',ranks=True):
 h,k,cond=design(t,cols)
 df=len(t)-k-1
 assert df>1 and t[target].notna().all()
 x=rank(features) if ranks else features
 y=rank(t[target].to_numpy())
 G=unit(h@x)
 v=unit(h@y)
 r=v@G
 return dict(n=len(t),k=k,df=df,cond=cond,h=h,G=G,v=v,r=r,p=pr(r,df))
def perm(f,n=9999):
 rng=np.random.default_rng(17122026)
 Y=np.array([rng.permutation(f['v']) for j in range(n)])
 return unit((Y@f['h']).T).T
def perm_test(f,Z):
 r=f['r'];g=f['G'];n=len(Z)
 count=np.zeros(len(r),int);mx=np.empty(n);n05=np.zeros(n,int)
 q=stats.t.isf(.025,f['df']);cut=q/np.sqrt(f['df']+q*q)
 for i in range(0,n,128):
  a=np.abs(Z[i:i+128]@g)
  count+=(a>=np.abs(r)-1e-12).sum(axis=0)
  mx[i:i+len(a)]=np.nanmax(a,axis=1)
  n05[i:i+len(a)]=(a>=cut).sum(axis=1)
 em=(1+count)/(n+1)
 adj=(1+n-np.searchsorted(np.sort(mx),np.abs(r)-1e-12,side='left'))/(n+1)
 em[~np.isfinite(r)]=np.nan;adj[~np.isfinite(r)]=np.nan
 return em,adj,mx,n05
def principal():
 t,y=obs();i=np.flatnonzero(gene_filter(y));F=cpm(y)[:,i]
 f=model(t,F)
 return t,y,i,F,f
def globalstats(f,mx,n05,nm):
 count=(f['p']<.05).sum()
 return dict(familia=nm,n=f['n'],rango=f['k'],gl=f['df'],condicion=f['cond'],pruebas=len(f['r']),q05=int((bh(f['p'])<=.05).sum()),nominal=int(count),max_abs_r=float(np.nanmax(np.abs(f['r']))),p_max=float((1+(mx>=np.nanmax(np.abs(f['r']))-1e-12).sum())/(1+len(mx))),mediana_nula=float(np.median(n05)),p_exceso=float((1+(n05>=count).sum())/(1+len(mx))),limite_max95=float(np.quantile(mx,.95)))
