"""Cotas por subdivisión de un simplex para medias de log2 de mezclas de intensidades.
El max de sum(w_i log2(A_i p)) se acota usando Jensen en cada subsimplex.
Los resultados son numéricos de doble precisión, no aritmética de intervalos.
"""
import numpy as np
from scipy.optimize import minimize
from heapq import heappop,heappush
from itertools import combinations
LN=np.log(2.)
def evaluate(p,A,w):
 return np.log2(np.asarray(p)@A.T)@w
def innerbounds(A,w,start=None,seed=178):
 # Se exploran extremos e interiores. Todo valor obtenido es alcanzable.
 A=np.asarray(A);w=np.asarray(w)
 assert np.isfinite(A).all() and (A>0).all() and np.isfinite(w).all()
 k=A.shape[1];r=np.eye(k)
 pts=np.vstack([r,r.mean(axis=0),np.random.default_rng(seed).dirichlet(np.full(k,.52),400)])
 if start is not None:pts=np.vstack([pts,start])
 y=evaluate(pts,A,w)
 ans=[]
 for sign in [1,-1]:
  j=np.argmin(y*sign);ans.append((y[j],pts[j]))
  def target(p):
   q=A@p
   if q.min()<=0:return 1e9,-np.ones(k)
   return sign*(w@np.log2(q)),(sign/LN)*((w/q)@A)
  for t in (pts[j],r.mean(axis=0)):
   fit=minimize(target,t,jac=True,bounds=[(0,1)]*k,constraints=[dict(type='eq',fun=lambda p:p.sum()-1,jac=lambda p:np.ones_like(p))],
        method='SLSQP',options=dict(maxiter=120,ftol=1.e-11))
   p=fit.x.clip(0,1);p=p/p.sum()
   b=evaluate(p,A,w)
   if b*sign<ans[-1][0]*sign:ans[-1]=b,p
 return ans
def upper(A,w,best=None,eps=.005,max_iter=40000):
 # Cota de log E exp(X) - E X <= (max(X)-min(X))²/8
 # con X=log(A_i p_j) y j los vértices. El hueco solo sube el máximo
 # en términos de signo positivo. Todos los otros términos dan cota 0.
 q=w>0;wplus=w[q]
 n=A.shape[1];ini=np.eye(n);V=ini@A.T
 b=np.log2(V)@w
 if best is None:best=b.max()
 best=max(best,b.max())
 def ub(z,b):
  if not np.any(q):return b.max()
  diff=np.ptp(z,axis=0)
  return b.max()+float(wplus@(diff*diff))/(8*LN)
 z=np.log(V[:,q])
 start=ub(z,b)
 i,j=np.triu_indices(n,1)
 h=[(-start,0,ini,z,b)]
 steps=0;limit=0.
 while h and steps<max_iter:
  a,count,pts,z,b=heappop(h)
  if -a<=best+eps:
   limit=max(limit,-a);break
  steps+=1
  ix=np.argmax(((pts[i]-pts[j])**2).sum(axis=1))
  l=i[ix];r=j[ix]
  mid=(pts[l]+pts[r])*.5
  g=np.log(A@mid);val=w@g/LN
  best=max(best,val)
  for t,o in enumerate([l,r]):
   z1=z.copy();z1[o]=g[q];bb=b.copy();bb[o]=val
   d=ub(z1,bb)
   if d>best+eps:
    new=pts.copy();new[o]=mid
    heappush(h,(-d,2*steps+t,new,z1,bb))
   else:limit=max(limit,d)
  # Los nodos omitidos pueden superar el valor alcanzable hasta eps.
 top=max(best,limit,-h[0][0] if h else best)
 return best,top,steps
def span(A,w,eps=.005,max_iter=40000):
 A=np.asarray(A);w=np.asarray(w)
 keep=w!=0
 A=A[keep];w=w[keep]
 A=A/A.mean(axis=1,keepdims=True)
 (lo,p),(hi,q)=innerbounds(A,w)
 ans=dict(bajo=lo,alto=hi,puro_min=np.min(np.log2(A).T@w),puro_max=np.max(np.log2(A).T@w),alcance=hi-lo)
 for i,(l,r) in enumerate(zip(p,q)):ans['bajo_'+str(i)]=l;ans['alto_'+str(i)]=r
 # Los vértices de las subdivisiones pueden mejorar las soluciones internas.
 if max_iter>0:
  ma,M,im=upper(A,w,hi,eps,max_iter)
  neg,N,inn=upper(A,-w,-lo,eps,max_iter)
  ans.update(alcance=max(ma,hi)+max(neg,-lo),cota=M+N,it=im+inn,holgura=max(0.,M+N-ma-neg))
 return ans
def tests():
 g=np.random.default_rng(9981)
 logs=[]
 for k,nit in [(2,48),(3,21),(5,30)]:
  for i in range(nit):
   A=np.exp(g.normal(size=(11,k))*g.uniform(.1,2.));w=g.normal(size=11);w/=abs(w).sum()
   if i==0:w=np.abs(w)
   m=span(A,w,.03,240)
   p=g.dirichlet(np.ones(k)*.47,5000)
   if k==2:p=np.column_stack([np.linspace(0,1,10001),np.linspace(1,0,10001)])
   hy=np.ptp(evaluate(p,A,w))
   if k==2:assert m['alcance']>=hy-1.e-5
   assert m['cota']+1e-10>=max(m['alcance'],hy)
   logs.append((k,m['cota']-hy))
 A=np.array([[1.,2.,4.],[1.,2.,4.],[1.,2.,4.]])
 z=span(A,np.array([1.,-.7,-.3]))
 assert abs(z['alcance'])<1e-11 and z['cota']<.01
 print('Cotas comprobadas en',len(logs)+1,'escenarios')
if __name__=='__main__':tests()
