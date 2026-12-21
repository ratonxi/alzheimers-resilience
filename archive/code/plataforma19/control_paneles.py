from prediccion import *
import time
M=read(O/'origen_genes_tiempo.tsv')
A=read(O/'control_tiempo.tsv')
Z=np.column_stack([np.ones(n),a[base+['late','lewy','microinfartos','tauLog','pmi','ph','rin','Sst']].to_numpy(float)])
q=[np.arange(n)!=k for k in range(n)]
H0=Qproj(Z)
Hs=[Qproj(Z[ix]) for ix in q]
def fast(X):
 K=X@X.T/X.shape[1];mse=[]
 for j,ix in enumerate(q):
  H=Hs[j];k=K[ix][:,ix];yy=y[ix]
  d,U=np.linalg.eigh(H@k@H);d=np.maximum(d,0);B=H@U
  w=1/(1+d[None,:]/grid[:,None])
  er=(w*(B.T@yy)[None,:])@B.T/(w@(B**2).T)
  ss=(er**2).mean(axis=1)
  mse.append(np.flatnonzero(ss<=ss.min()+1e-13)[0])
 d,U=np.linalg.eigh(H0@K@H0);d=np.maximum(d,0);B=H0@U
 w=1/(1+d[None,:]/grid[:,None])
 err=(w*(B.T@y)[None,:])@B.T/(w@(B**2).T)
 return np.sqrt(np.mean(err[mse,np.arange(n)]**2))
def match(sub,rng):
 for nq in range(5,0,-1):
  qs=pd.qcut(G.mean(axis=0),nq,labels=False,duplicates='drop')*10+pd.qcut(G.std(axis=0),nq,labels=False,duplicates='drop')
  diff=np.setdiff1d(np.arange(G.shape[1]),sub)
  choices=[(diff[qs[diff]==i],np.sum(qs[sub]==i)) for i in np.unique(qs[sub])]
  if all(len(c)>=m for c,m in choices):break
 print(nq,'grupos',len(choices),flush=True)
 for j in range(999):
  hits=np.concatenate([rng.choice(c,m,replace=False) for c,m in choices])
  assert len(set(hits))==len(sub) and not set(sub).intersection(hits)
  yield hits
rng=np.random.default_rng(20261219)
t=time.time()
res=[];summary=[]
for name,field in [('figura3E','figura3E'),('interseccion_propia','interseccion')]:
 sub=M.loc[M[field],'columna_0'].to_numpy()
 r=fast(G[:,sub])
 assert abs(r-A.loc[(A.panel==name)&(A.accion=='solo_panel')&(A.base=='ampliado'),'RMSE'].iloc[0])<1e-9
 sims=[]
 for j,indices in enumerate(match(sub,rng)):
  v=fast(G[:,indices])
  if j in [0,499,998]:
   assert abs(v-np.sqrt(((cv(Z,G[:,indices])[0]-y)**2).mean()))<1e-9
  sims.append(v)
  if (j+1)%250==0:print(name,j+1,round(time.time()-t),flush=True)
 res.extend([(name,j+1,v) for j,v in enumerate(sims)])
 mn=(np.array(sims)<=r).sum()
 summary.append([name,len(sub),r,*np.quantile(sims,[.025,.5,.975]),mn,(1+mn)/1000])
 print(summary[-1],flush=True)
save(pd.DataFrame(res,columns=['panel','muestra','RMSE']),'azar_paneles')
save(pd.DataFrame(summary,columns=['panel','genes','RMSE','p025','mediana','p975','menor_igual','fraccion_corregida']),'comparacion_paneles')
