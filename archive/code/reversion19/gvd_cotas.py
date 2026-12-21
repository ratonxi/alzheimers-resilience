"""Todas las correspondencias por lote. No se asigna una identidad a ninguna muestra."""
import numpy as np,itertools
from scipy import stats,sparse
from functools import lru_cache
from math import perm
@lru_cache(None)
def options(n,m):
 assert n<=m<=8
 p=np.asarray(list(itertools.permutations(range(m),n)),np.int32)
 assert p.shape==(perm(m,n),n)
 return p
@lru_cache(None)
def setsigns(k):
 return np.array(list(itertools.product([0.,1.],repeat=k)))
@lru_cache(None)
def subset_table(n,m):
 perms=options(n,m)
 u=setsigns(n).astype(int)
 # codificar los subconjuntos de X por separado de sus imágenes en Y
 label=u@(2**np.arange(n))
 code=label[None,:]*(1<<m)+(2**perms)@u.T
 tags,j=np.unique(code.ravel(),return_inverse=True)
 x=((tags[:,None]>>np.arange(m,m+n))&1).astype(float)
 y=((tags[:,None]>>np.arange(m))&1).astype(float)
 assert np.array_equal(x.sum(axis=1),y.sum(axis=1))
 m1=sparse.csr_matrix((np.ones(len(j),dtype=float),(np.repeat(np.arange(len(perms)),len(u)),j)),shape=(len(perms),len(tags)))
 return x,y,m1
def sign_p(a,b,c,d,tol=2.e-10,verify=True):
 """p bilaterales para todo enlace entre X=(a,c) y Y=(b,d).
 Cada bloque mantiene sus propios pares. El segundo es completo.
 """
 a,b,c,d=map(lambda z:np.asarray(z,float),(a,b,c,d))
 n1,n2=len(a),len(c);n=n1+n2
 assert len(c)==len(d) and n<=16
 x1,y1,m1=subset_table(n1,len(b));x2,y2,m2=subset_table(n2,len(d))
 va=x1@a-y1@b;vb=x2@c-y2@d
 ta=a.sum()-b[options(n1,len(b))].sum(axis=1)+c.sum()-d.sum()
 # Si la suma T es positiva, |T-2S| >= T equivale a S <= 0 o S >= T.
 # La segunda cuenta es igual por inversión global. Para T negativa invertir primero.
 out=np.zeros((len(ta),m2.shape[0]),np.int32)
 for s in [-1,1]:
  use=np.flatnonzero(s*ta>tol)
  if not len(use):continue
  mat=(s*(va[:,None]+vb[None,:])<=tol).astype(float)
  cnt=(m2@(m1[use]@mat).T).T
  out[use]=np.rint(cnt).astype(np.int32)*2
 out[abs(ta)<=tol]=1<<n
 assert out.min()>=2 and out.max()<=1<<n
 if verify:
  i0,j0=np.unravel_index(out.argmax(),out.shape)
  u=setsigns(n)
  for i,j in [(0,0),(-1,-1),(i0,j0),(len(ta)//2,len(out[0])//2)]:
   v=np.r_[a-b[options(n1,len(b))[i]],c-d[options(n2,len(d))[j]]]
   nreal=(np.abs(v.sum()-2*(u@v))>=abs(v.sum())-tol*2).sum()
   assert nreal==out[i,j],(nreal,out[i,j])
 return out/(1<<n)
def mass(A,B,C,D):
 """Cada fila representa una característica. B tiene una medición de más.
 Valores extremos exactos de la t bilateral pareada por reordenación en cada bloque.
 """
 A,B,C,D=[np.atleast_2d(np.asarray(v,float)) for v in (A,B,C,D)]
 assert len({len(v) for v in [A,B,C,D]})==1
 na,nb,nc,nd=[x.shape[1] for x in (A,B,C,D)]
 assert na+1==nb and nc==nd
 n=na+nc
 for t in (A,B,C,D):assert np.isfinite(t).all()
 ys=np.stack([np.delete(B,j,axis=1) for j in range(nb)],axis=1)
 x1,x2=[np.sort(q,axis=1)[:,None,:] for q in (A,C)]
 y1,y2=np.sort(ys,axis=2),np.sort(D,axis=1)[:,None,:]
 mx=((x1-y1).sum(axis=2)+(x2-y2).sum(axis=2))/n
 n0=np.full((len(A),nb),n)
 t0=stats.t.ppf(.975,n-1)
 result={}
 for rev,tag in [(False,'min'),(True,'max')]:
  s=-1 if rev else 1
  dev=np.concatenate([x1-y1[:,:,::s],np.broadcast_to(x2-y2[:,:,::s],(len(A),nb,nc))],axis=2)
  assert np.allclose(mx,dev.mean(axis=2))
  se=dev.std(axis=2,ddof=1)/np.sqrt(n)
  with np.errstate(divide='ignore',invalid='ignore'):
   p=2*stats.t.sf(abs(mx/se),n-1)
   p[~np.isfinite(p)]=1.
  result[tag]=(p,se)
 assert (result['min'][1]<=result['max'][1]+1.e-10).all()
 plarge,selarge=result['max'];psmall,sesmall=result['min']
 return dict(n=n0[:,0],b_min=mx.min(axis=1),b_max=mx.max(axis=1),li=(mx-t0*selarge).min(axis=1),ls=(mx+t0*selarge).max(axis=1),
             p_max=plarge.max(axis=1),p_min=psmall.min(axis=1),se_min=sesmall.min(axis=1),se_max=selarge.max(axis=1),
             direccion=(mx.min(axis=1)*mx.max(axis=1)>0),tanda1_min=(x1-y1).mean(axis=2).min(axis=1),tanda1_max=(x1-y1).mean(axis=2).max(axis=1),tanda2=(x2-y2).mean(axis=2)[:,0])
def one(a,b,c,d,do=True):
 r={k:v[0] for k,v in mass(a,b,c,d).items()}
 if do:
  vals=sign_p(a,b,c,d)
  v1=a[None,:]-b[options(len(a),len(b))]
  v2=c[None,:]-d[options(len(c),len(d))]
  r.update(enlaces=vals.size,p_signo_min=vals.min(),p_signo_max=vals.max(),pos_min=(v1>0).sum(axis=1).min()+(v2>0).sum(axis=1).min(),pos_max=(v1>0).sum(axis=1).max()+(v2>0).sum(axis=1).max())
 return r
def verify():
 rng=np.random.default_rng(8547473)
 for counts in [(2,3),(3,3),(2,2)]:
  for j in range(10):
   n,k=counts
   a,b,c,d=[rng.normal(size=s) for s in [n,n+1,k,k]]
   r=one(a,b,c,d)
   u=sign_p(a,b,c,d)
   cross=np.array([np.r_[a-b[i],c-d[l]] for i in options(n,n+1) for l in options(k,k)])
   test=stats.ttest_1samp(cross,0,axis=1).pvalue
   assert abs(test.max()-r['p_max'])<1.e-9 and abs(test.min()-r['p_min'])<1.e-9
   assert np.allclose(u.ravel(),(abs(cross@(1-2*setsigns(n+k)).T)>=abs(cross.sum(axis=1))[:,None]-1.e-11).mean(axis=1))
 print('comprobadas las asignaciones y permutaciones de 30 ejemplos')
if __name__=='__main__':verify()
