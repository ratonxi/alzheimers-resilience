"""Diferencias antisimétricas definidas para cada pareja. Sin correspondencias supuestas."""
from gvd_cotas import options,setsigns
import numpy as np
from scipy import stats
def differences(mx):
 m,n=mx.shape
 assert np.isfinite(mx).all() and n>=m
 return mx[np.arange(m)[None,:],options(m,n)]
def distribution(u,v,check=True):
 # Sum of 2^k sign-flipped effects from each batch. P(|T*|>=|T|) by binary search.
 a=u@(1-2*setsigns(u.shape[1])).T;b=v@(1-2*setsigns(v.shape[1])).T
 a0=a[:,0];b0=b[:,0]
 tot=a0[:,None]+b0[None,:]
 n=u.shape[1]+v.shape[1]
 out=np.empty(tot.shape,dtype=np.int32)
 if np.r_[u.ravel(),v.ravel()].min()>1.e-10 or np.r_[u.ravel(),v.ravel()].max()<-1.e-10:
  out.fill(2)
 else:
  # By global symmetry: count T*<=-|T| twice. For T=0 every assignment is extreme.
  bsort=np.sort(b,axis=1)
  for j,sv in enumerate(bsort):
   t=abs(tot[:,j])
   cnt=np.searchsorted(sv,-t[:,None]-a+1.e-10,side='right').sum(axis=1)
   out[:,j]=2*cnt
   out[t<=1.e-10,j]=1<<n
 assert out.min()>=2 and out.max()<=1<<n
 if check:
  i0,j0=np.unravel_index(out.argmax(),out.shape)
  for i,j in [(0,0),(-1,-1),(i0,j0),(len(a)//2,len(b)//2)]:
   x=np.r_[u[i],v[j]]
   assert int((abs((1-2*setsigns(n))@x)>=abs(x.sum())-1.e-10).sum())==out[i,j]
 return out/(1<<n)
def exhaustive(A,B,sign=True,details=False):
 u=differences(A);v=differences(B)
 n=u.shape[1]+v.shape[1]
 s=u.sum(axis=1)[:,None]+v.sum(axis=1)[None,:]
 sq=(u*u).sum(axis=1)[:,None]+(v*v).sum(axis=1)[None,:]
 b=s/n;se=np.sqrt(np.maximum(0,(sq-s*s/n)/(n-1)/n))
 with np.errstate(divide='ignore',invalid='ignore'):
  p=2*stats.t.sf(abs(b/se),n-1)
  p[np.isnan(p)]=1.
 n_minus=int((u<0).sum(axis=1).min()+(v<0).sum(axis=1).min())
 n_most=int((u<0).sum(axis=1).max()+(v<0).sum(axis=1).max())
 dt=stats.t.ppf(.975,n-1)
 ans=dict(n=n,enlaces=b.size,neg_min=n_minus,neg_max=n_most,b_min=b.min(),b_max=b.max(),b_p50=np.median(b),p_t_min=p.min(),p_t_max=p.max(),
          li=(b-dt*se).min(),ls=(b+dt*se).max(),omite_min=np.inf,omite_max=-np.inf)
 for i in range(u.shape[1]):
  boom=(u.sum(axis=1)-u[:,i])
  ans['omite_min']=min(ans['omite_min'],(boom.min()+v.sum(axis=1).min())/(n-1))
  ans['omite_max']=max(ans['omite_max'],(boom.max()+v.sum(axis=1).max())/(n-1))
 for i in range(v.shape[1]):
  boom=(v.sum(axis=1)-v[:,i])
  ans['omite_min']=min(ans['omite_min'],(boom.min()+u.sum(axis=1).min())/(n-1))
  ans['omite_max']=max(ans['omite_max'],(boom.max()+u.sum(axis=1).max())/(n-1))
 for name,t in [('A',A),('B',B)]:
  ans.update({name+'_cruces':t.size,name+'_menores':int((t<0).sum()),name+'_b':t.mean(),name+'_bmin':differences(t).mean(axis=1).min(),name+'_bmax':differences(t).mean(axis=1).max()})
 if sign:
  ps=distribution(u,v)
  ans.update(p_signo_min=ps.min(),p_signo_max=ps.max(),p_signo_p50=np.median(ps),n_signo_005=int((ps<=.05).sum()))
 if details:return ans,ps if sign else None,b,p
 return ans
def verify():
 rng=np.random.default_rng(1283748)
 for a,b in [(2,2),(2,3),(3,3),(2,4)]:
  for i in range(10):
   m=rng.normal(size=(a,a+1));n=rng.normal(size=(b,b))
   if i==0:m[:]=0;n[:]=0
   if i==1:m=abs(m);n=abs(n)
   if i==2:m=np.round(m);n=np.round(n)
   r,ps,bs,pt=exhaustive(m,n,True,True)
   X=np.array([np.r_[m[np.arange(a),j],n[np.arange(b),k]] for j in options(a,a+1) for k in options(b,b)])
   assert np.allclose(bs.ravel(),X.mean(axis=1))
   z=X@(1-2*setsigns(a+b)).T
   assert np.allclose((abs(z)>=abs(z[:,0])[:,None]-1.e-10).mean(axis=1),ps.ravel())
   if i>2:
    assert np.allclose(stats.ttest_1samp(X,0,axis=1).pvalue,pt.ravel())
   d=(X.sum(axis=1,keepdims=True)-X)/(a+b-1)
   assert abs(d.min()-r['omite_min'])<1.e-10 and abs(d.max()-r['omite_max'])<1.e-10
 print('40 ejemplos y todos los enlaces comprobados',flush=True)
if __name__=='__main__':verify()
