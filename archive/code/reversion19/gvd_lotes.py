from gvd_lectura import *
from gvd_directo import estimate
from scipy.optimize import linear_sum_assignment as lsa
from itertools import permutations
from math import factorial
tol=5.e-11
def vals(x):return x[lsa(x,maximize=True)]
def tails(x):
 # Si la suma total es negativa, el área bilateral es dos veces el número de sumas parciales no negativas.
 x=np.asarray(x);n=len(x)
 if x.max()<-tol:return 1
 v=np.array([0.])
 for a in np.sort(x)[::-1]:
  if v.max()+a<-tol:break
  y=v+a;v=np.concatenate([v,y[y>=-tol]])
 return int(len(v))
def max_p(mx,cap=60000):
 m,n=mx.shape;assert np.isfinite(mx).all() and n>=m
 if vals(mx).sum()>=-tol:return np.nan,1.,0
 best=1;seen=0;loose=1;den=2**(m-1)
 # Plant witnesses for a lower bound on the worst-case tail.
 for score in [mx, np.maximum(mx,0), (mx>=0).astype(float),mx**2,-mx]:
  v=mx[lsa(score,maximize=True)]
  best=max(best,tails(v))
 def rec(mat,fixed):
  nonlocal best,seen,loose
  if len(mat)==0:
   best=max(best,tails(fixed));return
  row=mat.max(axis=1);col=np.sort(mat.max(axis=0))[-len(mat):]
  upper=min(tails([*fixed,*row]),tails([*fixed,*col]))
  if best>=upper:return
  if seen>=cap:
   loose=max(loose,upper);return
  seen+=1
  i=int(row.argmax())
  x=np.delete(mat,i,axis=0)
  for j in np.argsort(-mat[i]):
   rec(np.delete(x,j,axis=1),fixed+[mat[i,j]])
   if best>=upper:break
 rec(mx,[])
 return best/den,min(1,max(best,loose)/den),seen
def validate():
 rng=np.random.default_rng(20261220);n=0
 for m in [2,3,4,5,6]:
  for j in range(24):
   q=rng.normal(size=(m,m+1));q-=(max(vals(q).mean(),0.))+rng.uniform(.01,1)
   z=q[np.arange(m),np.array(list(permutations(range(m+1),m)))]
   w=np.array([1-2*np.array([(j>>k)&1 for k in range(m)]) for j in range(2**m)])
   p=(abs(z@w.T)>=abs(z.sum(axis=1,keepdims=True))-tol*2).mean(axis=1).max()
   a,b,_=max_p(q)
   assert a==b==p
   a,b,_=max_p(q,2);assert a<=p<=b
   n+=1
 print('Validadas',n,'matrices por enumeración completa',flush=True)
def compare(m,a,b,N,tag,how):
 left=np.r_[a,b];x,counts=N
 out=dict(tipo=tag,ajuste=how,min_genes=counts.min(),max_genes=counts.max(),med_genes=np.median(counts),faltan=(counts<30).sum(),n=len(x),asignaciones=factorial(x.shape[1])//factorial(x.shape[1]-len(x)))
 if out['faltan']:return out
 assert np.isfinite(x).all()
 p,q,nn=max_p(x)
 out.update(minimo=-vals(-x).mean(),maximo=vals(x).mean(),menores=(x<0).sum(),cruces=x.size,neg_min=len(x)-vals((x>=0).astype(int)).sum(),neg_max=vals((x<0).astype(int)).sum(),p_peor_li=p,p_peor_ls=q,exacta=bool(q==p),nodos=nn)
 # Efecto aditivo gamma en las pendientes de todas las muestras del lote A.
 s=[]
 for j in range(12):
  if j<6:continue
  # Al omitir una GVD del lote B, toda asignación tiene una muestra A más del lado GVD.
  s.append(vals(np.delete(x,j,axis=1)).sum())
 out['cambio_lote_necesario']=max(s)
 return out
def adjmat(m,z,how):
 if how=='bruto':return z
 k=m.type.eq('control') if how=='controles' else m.type.ne('control')
 # Estimación media a nivel individual de cada gen o péptido por tanda. Se requiere soporte en dos muestras.
 t=z.copy()
 for lot in 'AB':
  j=m.index[m.cohort.eq(lot)]
  w=z.loc[j[k.loc[j]]]
  t.loc[j]=z.loc[j]-w.mean().where(w.count()>=2)
 return t
def allpairs():
 m,e=read_raw();a,b,c,d=ind(m);rows=[]
 l,r=np.r_[a,c],np.r_[b,d]
 w=gr().SP.dropna()
 _,ann,mx,ms,_,_=peptide0()
 for how in ['bruto','controles','afectados']:
  for label,idx in [('proteinas_23',m.type.ne('control')),('proteinas_35',m.type.notna())]:
   proj=e.columns.intersection(w.index)
   z=adjmat(m,e[proj],how)
   y=z.loc[idx].dropna(axis=1)
   f=z[y.columns].values@st(w[y.columns])/(len(y.columns)-1)
   z=f[l,None]-f[r]
   rows.append(compare(m,l,r,(z,np.full(z.shape,len(y.columns))),label,how))
  z=adjmat(m,mx.where(ms).T,how)
  u=np.zeros((len(l),len(r)));n=u.copy()
  for i,t in enumerate(l):
   for j,h in enumerate(r):
    y=(z.loc[t]-z.loc[h]).groupby(ann.gen).median().dropna()
    u[i,j],n[i,j]=estimate(y.values,w.reindex(y.index).to_numpy())
  q=compare(m,l,r,(u,n),'MSMS',how);rows.append(q)
  print(how,q.get('min_genes'),q.get('nodos'),q.get('p_peor_ls'),flush=True)
 save(rows,'gvd_lotes');return pd.DataFrame(rows)
if __name__=='__main__':
 validate()
 t=allpairs()
 print(t[['tipo','ajuste','min_genes','maximo','neg_min','p_peor_li','p_peor_ls','cambio_lote_necesario']].round(5).to_string(index=False))
