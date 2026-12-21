from r6_cel import *
from r6_somas_cruce import get
def mode(y):
 a=np.bincount(np.minimum(np.round(y),8191).astype(int),minlength=8192)
 z=gaussian_filter1d(a[:-1].astype(float),1.2)
 return np.argmax(z[1:])+1
def approx_bg(x):
 # Aproximación de fondo normal con señal exponencial. Se guarda como sensibilidad.
 mu0=mode(x)
 mu=mode(x[x<mu0])
 std=np.sqrt(np.mean((x[x<mu]-mu)**2))
 mean=mode(x[x>mu]-mu)
 assert std>0 and mean>0
 v=(x-mu-std**2/mean)/std
 s=std*(v+np.exp(-.5*v**2-.5*np.log(2*np.pi)-log_ndtr(v)))
 assert np.all(s>0)
 return s
def qnorm(v):
 # Cuantiles de las intensidades PM con promedio de empates.
 ref=np.sort(v,axis=0).mean(axis=1)
 ans=[]
 for j in range(v.shape[1]):
  _,idx,rc=np.unique(v[:,j],return_inverse=True,return_counts=True)
  labs=np.repeat(np.arange(len(rc)),rc)
  ans.append((np.bincount(labs,weights=ref)/rc)[idx])
 return np.stack(ans,axis=1)
def polish(mat,niter=10,tol=.01):
 # Lotes de conjuntos de sondas de igual tamaño. Mediana por fila y luego por columna.
 u=mat.copy();n,p,s=mat.shape
 ab=np.zeros((n,s));eff=np.zeros((n,p));all0=np.zeros(n)
 old=np.zeros(n);active=np.ones(n,dtype=bool)
 for _ in range(niter):
  i=np.flatnonzero(active)
  if not len(i):break
  y=u[i]
  rows=np.median(y,axis=2);y-=rows[:,:,None];eff[i]+=rows
  mid=np.median(ab[i],axis=1);ab[i]-=mid[:,None];all0[i]+=mid
  cols=np.median(y,axis=1);y-=cols[:,None,:];ab[i]+=cols
  mid=np.median(eff[i],axis=1);eff[i]-=mid[:,None];all0[i]+=mid
  err=np.abs(y).sum(axis=(1,2))
  active[i]=(err>1.e-10)&(abs(err-old[i])>=tol*err)
  old[i]=err
  u[i]=y
 assert np.allclose(u+eff[:,:,None]+ab[:,None,:]+all0[:,None,None],mat,rtol=0.,atol=5.e-10)
 return ab+all0[:,None]
def summarize(v,y):
 p=v['Probe.Set.Name'].astype('str')
 j,k,c=np.unique(p,return_index=True,return_counts=True)
 assert np.array_equal(k,np.cumsum(c)-c)
 out=np.zeros((len(j),y.shape[1]))
 for n in np.unique(c):
  ii=np.flatnonzero(c==n)
  for step in range(0,len(ii),1250):
   u=ii[step:step+1250]
   a=y[k[u,None]+np.arange(n)]
   out[u]=polish(a)
 return pd.DataFrame(out,index=j)
def calculation():
 df=pd.read_parquet(P/'commercial_probe.parquet')
 v=df.iloc[df['Probe.Set.Name'].astype('str').to_numpy().argsort(kind='stable')].reset_index(drop=True)
 z=np.load(P/'GSE4757_perfect.npy').astype(float)
 x,g=data()
 probes=sorted(g[g.gen.eq('RSRP1')].index)
 assert len(probes)==2
 ext=tab('r6_17181').simbolo
 res=[];main=[];allsets=[];valid=[];checks=[]
 for method in ['deposito','pm','pm_fondo','pm_sin_cuantiles']:
  if method=='deposito':w=normal(np.log2(x),'cuantil')
  elif method in ['pm','pm_fondo','pm_sin_cuantiles']:
   a=z if method!='pm_fondo'else np.column_stack([approx_bg(x0)for x0 in z.T])
   y=np.log2(qnorm(a)if method!='pm_sin_cuantiles'else a)
   w=summarize(v,y).reindex(x.index)
   assert np.isfinite(w).all().all()
   if method=='pm_sin_cuantiles':w=w-w.median()
   mask=v['Probe.Set.Name'].isin(probes)
   y0=y[mask]
   d=y0[:,1::2]-y0[:,::2]
   f=pd.DataFrame(dict(sonda=v.loc[mask,'Probe.Set.Name'].astype(str).values,metodo=method,indice=np.tile(np.arange(1,12),2),b=d.mean(axis=1),neg=(d<0).sum(axis=1),lectura_mediana=np.median(z[mask],axis=1)))
   checks.append(f)
  s,t=paired(w.loc[probes])
  res.append(compare(s-t,method))
  wc=w[g.unico].groupby(g.gen[g.unico]).median()
  a,b=paired(wc.loc[ext]);delta=a-b
  if method=='deposito':assert np.allclose(delta,get('EC','cuantil')[0][ext])
  np.savez(P/('cel_'+method+'.npz'),d=delta.to_numpy(),idx=ext.to_numpy(str))
  f=calc(delta[RSCEL]);f=f.reset_index(names='gen').assign(metodo=method)
  main.append(f)
  print(method,flush=True)
  print(f[f.gen.isin(['RSRP1','LONP1','NRXN3'])][['gen','delta','p','fneg']].round(5).to_string(index=False),flush=True)
  zc=delta.RSRP1.to_numpy()
  others=[get(s,t)[0][ext].to_numpy()for s,t in [('BA9','si_9'),('STG','mediana')]]
  from r6_rsrp_max import encode,score
  d=np.vstack([others[0],delta.to_numpy(),others[1]])
  # Solo reseña de sensibilidad. Recalcular la máscara de dobles ceros al combinar en el siguiente paso.
  npos=(d>1.e-10).sum(axis=0);nneg=(d< -1.e-10).sum(axis=0)
  i=ext.tolist().index('RSRP1')
  valid.append(dict(metodo=method,n_neg=nneg[i],n_pos=npos[i],menor=zc.min(),mayor=zc.max(),rango_por_media=int((delta.mean()<delta.RSRP1.mean()).sum()+1)))
 save(pd.concat(res,ignore_index=True),'r6_cel_contrastes')
 save(pd.concat(main,ignore_index=True),'r6_cel_genes')
 save(pd.concat(checks,ignore_index=True),'r6_cel_oligos')
 save(pd.DataFrame(valid),'r6_cel_extremos')
if __name__=='__main__':calculation()
