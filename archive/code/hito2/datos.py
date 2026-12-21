import os
for v in ['OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS','NUMEXPR_NUM_THREADS']:os.environ[v]='1'
from pathlib import Path
import numpy as np,pandas as pd,sys,itertools
from scipy import stats
from statsmodels.stats.multitest import multipletests
b=Path(__file__).resolve().parent
d=b/'entrada';out=b/'resultados';out.mkdir(exist_ok=True)
def write(t,name):
 t.to_csv(out/(name+'.csv'),encoding='utf-8-sig',decimal=',',sep=';',index=False,float_format='%.10g')
def tabla(name):return pd.read_csv(out/(name+'.csv'),encoding='utf-8-sig',sep=';',decimal=',')
z=pd.read_csv(d/'personas.csv')
ec=pd.read_csv(d/'entorhinal.csv')
reg=['HIP','MTG','STG','DFC'];neu=['neu_'+r for r in reg]
qcols=[p+'_'+r for p in ['tau','ab'] for r in reg]
vol=[c for c in z if c.startswith('vol_')]
a=z.copy()
a['N']=np.log(z[neu]).mean(axis=1)
a['Nraw']=z[neu].mean(axis=1)
a['Nmed']=np.log(z[neu]).median(axis=1)
a[qcols]=np.log1p(a[qcols])
a[vol+neu]=np.log(a[vol+neu])
a['Vraw']=z.vol_HIP
a['pct']=z.vol_HIP/z.vol_CTX
a['V']=a.vol_HIP
a['N3']=np.log(z[['neu_MTG','neu_DFC','neu_STG']]).mean(axis=1)
a['Ncoef']=np.log(z[neu].to_numpy()/z[['nucleo_'+r for r in reg]].to_numpy()).mean(axis=1)
a['late2']=(z.late>=2).astype(int)
a['nuc']=np.log(z[['nucleo_'+r for r in reg]]).mean(axis=1)
a['tam']=np.log(z[['tam_'+r for r in reg]]).mean(axis=1)
a['media_tau']=a[qcols[:4]].mean(axis=1)
a['media_ab']=a[qcols[4:]].mean(axis=1)
a['comun']=np.log(z.vol_CTX+z.vol_WM)
core=['edad','mujer','estudios','braak','thal','cerad']
other=['late','lewy','microinfartos','arteriolas','caa']
full=core+['der']+qcols+other
pop=a[a.V.notna()].copy().reset_index(drop=True)
assert len(pop)==64 and len(a)==69
def std(x,t):
 v=x[t];m=v.std(axis=0)
 return (x-v.mean(axis=0))/np.where(m>1e-10,m,1)
def des(frame,col):
 return np.column_stack([np.ones(len(frame)),std(frame[col].to_numpy(float),np.arange(len(frame)))])
def resid(X,y):return y-X@(np.linalg.pinv(X)@y)
def partial(y,v,cov):
 c=np.array(cov);df=len(y)-np.linalg.matrix_rank(c)-1
 b=resid(c,np.asarray(v));h=resid(c,np.asarray(y))
 r=h@b/np.sqrt((h@h)*(b*b).sum(axis=0))
 p=2*stats.t.sf(abs(r)*np.sqrt(df/np.maximum(1e-12,1-r**2)),df)
 return r,p
def ci(r,df):return np.tanh(np.arctanh(r)+np.array([-1,1])*1.96/np.sqrt(df-1))
def adjust(ps,how='holm'):return multipletests(ps,method=how)[1]
def matrix(data,kk,fs=None,lam=.1):
 u=data[kk].to_numpy(float);n=len(data);idx=np.arange(n);H=np.zeros((n,n))
 assert np.isfinite(u).all()
 if fs is None:fs=[[j] for j in idx]
 for v in fs:
  t=np.setdiff1d(idx,v)
  X=np.column_stack([np.ones(n),std(u,t)]);C=X[t]
  penalty=np.eye(C.shape[1])*lam*len(t);penalty[0,0]=0
  H[np.ix_(v,t)]=X[v]@np.linalg.solve(C.T@C+penalty,C.T)
 assert np.allclose(H.sum(axis=1),1) and np.allclose(H.diagonal(),0)
 return H
def gain(y,H,F):
 return 1-((y-F@y)**2).sum(axis=0)/((y-H@y)**2).sum(axis=0)
def pperm(y,C,H,F,rng,n=9999):
 R=resid(C,y)
 nv=rng.permuted(np.broadcast_to(R,(n,len(y))),axis=1).T+(y-R)[:,None]
 ng=gain(nv,H,F);obs=gain(y,H,F)
 return (1+sum(ng>=obs-1e-12))/(n+1)
