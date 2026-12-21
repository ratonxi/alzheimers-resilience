from origenes import *
import numpy as np,pandas as pd
from scipy import stats
def read(p):return pd.read_csv(p,sep='\t',low_memory=False)
def tab(n,r=R):return read(r/(n+'.tsv'))
def save(df,name):
 df=pd.DataFrame(df)
 assert len(df)>0 and df.columns.is_unique
 assert not set(k.lower() for k in df.columns)&{'id','subject','individual','donor','donor_id','donor id','pid','person','participante','codigo','caseyear','sample code'}
 path=R/(name+'.tsv')
 df.to_csv(path,sep='\t',index=False,float_format='%.12g',lineterminator='\n')
def holm(p):
 p=np.asarray(p);assert np.isfinite(p).all()
 i=np.argsort(p)
 return np.minimum(1,np.maximum.accumulate(p[i]*np.arange(len(p),0,-1))[np.argsort(i)])
def bh(p):return stats.false_discovery_control(np.asarray(p))
def st(x):
 x=np.asarray(x,float);return (x-x.mean(axis=0))/x.std(axis=0,ddof=1)
def matrix(d,adj):
 return np.c_[np.ones(len(d)),st(d[adj])] if adj else np.ones((len(d),1))
def regress(d,x,y,adj=(),influence=True):
 t=d[list(dict.fromkeys([x,y]+list(adj)))].replace([np.inf,-np.inf],np.nan).dropna()
 X=t[x].to_numpy(float);Y=t[y].to_numpy(float)
 n=len(t)
 C=matrix(t,list(adj))
 W=np.c_[C,X-X.mean()]
 k=W.shape[1];assert np.linalg.matrix_rank(W)==k and n>k+1,(x,y,adj,n,k)
 inv=np.linalg.pinv(W)
 b=inv@Y;u=Y-W@b;h=(W*inv.T).sum(axis=1)
 assert h.max()<1-1.e-6,(x,y,adj,h.max())
 e=u/(1.-h)
 se=np.linalg.norm(inv[-1]*e)
 res=np.eye(n)-C@np.linalg.pinv(C);rx=res@X;ry=res@Y
 pc=rx@ry/(np.linalg.norm(rx)*np.linalg.norm(ry));near=b[-1]
 assert abs(rx@ry/(rx@rx)-near)<1.e-7
 delta=stats.t.ppf(.975,n-k)*se
 base=ry/(res.diagonal())
 rr=dict(n=n,b=near,se=se,li=near-delta,ls=near+delta,r=pc,p=2*stats.t.sf(abs(near)/se,n-k),p_ols=2*stats.t.sf(abs(pc)*np.sqrt((n-k)/max(1.-pc**2,1.e-30)),n-k),
         rmse0=np.sqrt(np.mean(base**2)),rmse=np.sqrt(np.mean(e**2)),mejora=100*(1.-np.linalg.norm(e)/np.linalg.norm(base)),favor=int((abs(e)<abs(base)).sum()),palanca=h.max())
 if influence:
  loo=near-inv[-1]*e
  rr.update(omite_min=loo.min(),omite_max=loo.max(),mismo_signo=int((loo*near>0).sum()))
 return rr
def scale(r,delta=1,keys=('b','li','ls')):
 return dict(zip(['cambio','cambio_li','cambio_ls'],100*np.expm1(delta*np.asarray([r[k] for k in keys]))))
def report(t,keys=None,n=4):
 if keys is not None:t=t[keys.split()]
 return t.round(n).to_string(index=False)
