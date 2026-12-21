from pathlib import Path
import numpy as np,pandas as pd,json
from scipy import stats
from statsmodels.stats.multitest import multipletests

P=Path(__file__).resolve().parent
data=P/'entrada';out=P/'resultados';out.mkdir(exist_ok=True)
def write(t,name):
 pd.DataFrame(t).to_csv(out/(name+'.csv'),encoding='utf-8-sig',decimal=',',sep=';',index=False,float_format='%.10g')
def read(t):return pd.read_csv(data/(t+'.csv'))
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
  Z=std(u,t)
  if 'producto' in kk:
   # Interacción centrada dentro de cada entrenamiento, sin usar la escala de la persona de prueba.
   ab=Z[:,kk.index('amiloide')]*Z[:,kk.index('auc')]
   Z[:,kk.index('producto')]=std(ab,t)
  X=np.column_stack([np.ones(n),Z]);C=X[t]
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

def score(frame,y,v,cov,name,rng=None):
 f=frame[['id',y,v]+cov].dropna().reset_index(drop=True)
 n=len(f);Y=f[y].to_numpy(float);X=f[v].to_numpy(float)
 C=des(f,cov);r,p=partial(Y,X,C)
 df=n-np.linalg.matrix_rank(C)-1
 low,high=ci(r,df)
 R=f.drop(columns=['id']).rank()
 rho=partial(R[y],R[v],des(R,cov))[0]
 H=matrix(f,cov);F=matrix(f,cov+[v]);pred0=H@Y;pred1=F@Y
 omit=[]
 for j in range(n):
  t=np.arange(n)!=j;omit.append(partial(Y[t],X[t],C[t])[0])
 row=dict(test=name,predictor=v,outcome=y,n=n,r=r,lo=low,hi=high,p=p,rho=rho,min_r=min(omit),max_r=max(omit),
         ahorro=100*gain(Y,H,F),rmse0=np.mean((Y-pred0)**2)**.5,rmse=np.mean((Y-pred1)**2)**.5,mae0=np.abs(Y-pred0).mean(),mae=np.abs(Y-pred1).mean(),
         p_perm=pperm(Y,C,H,F,rng) if rng is not None else np.nan,covariables=' '.join(cov))
 points=pd.DataFrame(dict(test=name,id=f.id,x=X,y=Y,x_aj=resid(C,X),y_aj=resid(C,Y),pred0=pred0,pred1=pred1,r_sin_persona=omit))
 return row,points
