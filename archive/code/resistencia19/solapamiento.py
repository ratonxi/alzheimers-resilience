from clinica_chicago import *
from scipy.special import expit
from scipy.sparse.csgraph import maximum_bipartite_matching
from scipy.sparse import csr_matrix
K=LES+['promedio','VGF','SST14','NAPP19','sinapsis','graninas']
def pairs(s):
 y=s.cognicion.to_numpy(bool)
 a=np.flatnonzero(y);b=np.flatnonzero(~y)
 data=s[K].to_numpy(float)
 sig=np.sqrt((data[a].var(axis=0,ddof=1)+data[b].var(axis=0,ddof=1))/2)
 gap=np.abs(data[a,None,:2]-data[None,b,:2])/sig[:2]
 dist=np.linalg.norm(gap,axis=2)
 gen=np.random.default_rng(6092)
 out=[]
 for threshold in [.1,.25,.5]:
  ok=(gap<=threshold).all(axis=2)
  i,j=linear_sum_assignment(np.where(ok,dist,200.))
  use=ok[i,j];u=a[i[use]];v=b[j[use]]
  m=len(u)
  assert len(set(u)|set(v))==2*m
  assert m==(maximum_bipartite_matching(csr_matrix(ok),perm_type='row')>=0).sum()
  if m==0:continue
  assert np.max(np.abs(data[u,:2]-data[v,:2])/sig[:2])<=threshold+1e-8
  diff=data[u]-data[v]
  bs=gen.integers(0,m,size=(9999,m))
  for k,key in enumerate(K):
   z=diff[:,k]
   if m<6:vals=[np.nan]*5
   else:vals=[z.mean(),z.mean()/sig[k],*np.quantile(z[bs].mean(axis=1),[.025,.975]),(z>0).sum()]
   out.append([threshold,m,dist[i[use],j[use]].mean(),key,*vals])
 p=pd.DataFrame(out,columns='limite pares distancia variable diferencia estandarizada li ls mayor'.split())
 save(p,'parejas_nuevas')
 print(p.query("variable in ['amyloid','nft','promedio']").round(4).to_string(index=False),flush=True)
def overlap(X,y,z,W):
 # El remuestreo está representado por la multiplicidad. El tamaño efectivo se mide en la muestra original.
 b=np.zeros(X.shape[1])
 for it in range(50):
  a=X@b
  p=expit(a)
  resid=W*(y-p)
  grad=X.T@resid
  if np.max(np.abs(grad))<1e-9:break
  H=X.T@((W*p*(1-p))[:,None]*X)
  try:step=np.linalg.solve(H,grad)
  except np.linalg.LinAlgError:return None
  if not np.isfinite(step).all() or np.linalg.norm(step)>1e8:return None
  old=(W*np.logaddexp(0.,a*(1-2*y))).sum()
  for j in range(15):
   tmp=b+step
   if (W*np.logaddexp(0.,(X@tmp)*(1-2*y))).sum()<=old+1e-11:break
   step=step/2.
  else:return None
  b=tmp
  if np.linalg.norm(b)>42:return None
 else:return None
 v=W*p*(1-p)
 # Se excluyen ajustes con separación o rango reducido incluso si los momentos se aproximan a cero.
 H=X.T@(v[:,None]*X)
 if np.linalg.eigvalsh(H).min()<1.e-6:return None
 wt=W*(y*(1-p)+(1-y)*p)
 pos=wt*y;neg=wt*(1-y)
 if min(pos.sum(),neg.sum())<.1:return None
 pos=pos/pos.sum();neg=neg/neg.sum()
 if abs(X.T@(pos-neg)).max()>1.e-6:return None
 return np.r_[1/(pos@pos),1/(neg@neg),max(pos.max(),neg.max()),(pos-neg)@z]
def weighting(s):
 y=s.cognicion.to_numpy(float)
 a=np.flatnonzero(y);b=np.flatnonzero(1-y)
 l=s[LES].to_numpy(float)
 d=s[LES+TECH].to_numpy(float)
 zz=s[K].to_numpy(float)
 k=pd.get_dummies(s.lote,drop_first=True,dtype=float).to_numpy()
 specs=[('lesiones',l),('cuadrados',np.c_[l,l**2,l[:,0]*l[:,1]]),('clinica',d),('lotes',np.c_[d,k])]
 rng=np.random.default_rng(12033)
 reps=4999
 indices=np.c_[rng.choice(a,(reps,len(a))),rng.choice(b,(reps,len(b)))]
 draws=np.stack([np.bincount(j,minlength=len(y)) for j in indices],axis=0)
 out=[]
 for key,X in specs:
  X=np.c_[np.ones(len(X)),zscore(X)]
  full=overlap(X,y,zz,np.ones(len(y)))
  assert full is not None and np.abs(full[3:5]).max()<1e-6
  results=[p for m in draws if (p:=overlap(X,y,zz,m)) is not None]
  valid=len(results)
  show=valid>=.8*reps and full[:2].min()>=6
  limits=np.quantile(np.array(results)[:,3:], [.025,.975],axis=0).T if show else np.full((len(K),2),np.nan)
  for k1,n in enumerate(K):out.append([key,n,len(s),X.shape[1]-1,*full[:3],reps,valid,full[3+k1],*limits[k1]])
  print(key,valid,full[:6].round(5),flush=True)
 w=pd.DataFrame(out,columns='ajuste variable n covariables efectivo_mejor efectivo_peor max_peso repeticiones validas diferencia li ls'.split())
 save(w,'solapamiento')
 print(w.query("variable=='promedio'").round(5).to_string(index=False),flush=True)
if __name__=='__main__':
 t=clinical()[0]
 s=t[t.lesion==1].reset_index(drop=True)
 pairs(s)
 weighting(s)
