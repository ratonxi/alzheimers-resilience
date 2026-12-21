"""Calibración en donantes sin uso de la trayectoria de memoria."""
from imagen_razon import *
from rosmap_sst import matrix
from numpy.linalg import inv,solve,pinv
MODELS=['dual','ARN','ATAC','media','ols','fuerte']
TARGETS=['dens_s','Sst','razon','Lamp5']
def learn(train,method):
 # [..., n_train, 2+1]
 x=train[...,:2];y=train[...,2:]
 n=x.shape[-2]
 mu=x.mean(axis=-2,keepdims=True)
 sd=x.std(axis=-2,keepdims=True,ddof=1)
 assert np.nanmin(sd)>1e-10
 av=y.mean(axis=-2,keepdims=True)
 z=(x-mu)/sd
 zz=z.swapaxes(-1,-2)@z/(n-1)
 zy=z.swapaxes(-1,-2)@(y-av)/(n-1)
 if method in ['ARN','ATAC','media']:
  v=np.asarray({'ARN':[1.,0.],'ATAC':[0.,1.],'media':[.5,.5]}[method])[:,None]
  b=v*((v.T@zy)/(v.T@zz@v+.25))
 else:
  b=solve(zz+{'dual':.25,'ols':0.,'fuerte':1.}[method]*np.eye(2),zy)
 return mu,sd,av,b
def evaluate(model,x):
 mu,sd,av,b=model
 z=(x-mu)/sd
 pr=av+z@b
 return np.concatenate([pr,z[...,:1]-z[...,1:2]],axis=-1)
def primary(f,sc,y,term):
 t=f.assign(indice=sc[:,0],diferencia=sc[:,1])
 add={'indice':[],'diferencia':['indice'],'inverso':['diferencia'],'sola':[]}[term]
 k='indice' if term in ['indice','inverso'] else 'diferencia'
 return single(t,t[k],base+add,y)
def dboot(trn,x,pp,out,b=4999):
 rng=np.random.default_rng(34984);A=trn[rng.integers(0,len(trn),size=(b,len(trn)))]
 est=learn(A,'dual')
 Z=evaluate(est,x[None,:,:])
 scores=[]
 for mode,i in [('calibracion',np.broadcast_to(np.arange(len(x)),(b,len(x)))),('conjunto',rng.integers(0,len(x),(b,len(x))))]:
  C=matrix(pp,base)[i]
  y=pp[['memoria']].to_numpy()[i]
  z=Z[np.arange(b)[:,None],i]
  def r(M,y,x):
   P=pinv(M)
   a=norm(y-M@(P@y))
   t=norm(x-M@(P@x))
   return (a*t).sum(axis=1).ravel()
  for name,u in [('indice',r(C,y,z[...,:1])),('diferencia',r(np.concatenate([C,z[...,:1]],axis=-1),y,z[...,1:])),('inverso',r(np.concatenate([C,z[...,1:]],axis=-1),y,z[...,:1]))]:
   assert np.isfinite(u).all()
   scores.append([out,mode,name,len(trn),len(pp),b,*np.quantile(u,[.025,.5,.975]),np.mean(u>0)])
 return scores
def metrics(a,y,est,ref):
 y,est,ref=map(np.asarray,(y,est,ref))
 b=np.sqrt(np.mean((y-ref)**2))
 m=np.sqrt(np.mean((y-est)**2))
 return dict(**a,n=len(y),r=np.corrcoef(y,est)[0,1],rho=stats.spearmanr(y,est).statistic,rmse0=b,rmse=m,mejora=100*(1-m/b),favor=int((abs(y-est)<abs(y-ref)).sum()))
def compute():
 c,den,st,gross,raw,*_=tissue()
 image=tissue_measures(st)
 bank={k:features(z) for k,z in sources().items()}
 outer=st.index.intersection(ids);train=st.index.difference(ids)
 rem=ids.difference(st.index)
 assert len(train)==14 and len(outer)==10 and len(rem)==37
 assert not set(train).intersection(ids)
 assert not set(rem).intersection(st.index)
 records=[];valid=[];coeff=[];boot=[]
 for obj in TARGETS:
  left=obj if obj!='dens_s' else 'Sst'
  X=pd.DataFrame({name:bank[name][left] for name in ['ARN','ATAC']})
  def data(ix):
   u=X.loc[ix].to_numpy();assert np.isfinite(u).all()
   return np.column_stack([u,image.loc[ix,obj].to_numpy()])
  a,b,whole=[data(iz) for iz in (train,outer,st.index)]
  n=len(whole);u,v=np.where(~np.eye(n,dtype=bool))
  loo=whole[v].reshape(n,n-1,3)
  for method in MODELS:
   tag=dict(objetivo=obj,modelo=method)
   model=learn(a,method)
   mu,sd,av,beta=model
   coeff.append([obj,method,len(train),*mu[0],*sd[0],av[0,0],*beta.ravel()])
   arr=evaluate(model,b[:,:2])
   valid.append(metrics(dict(**tag,muestra='diez'),b[:,2],arr[:,0],np.full(len(b),av[0,0])))
   fit=learn(loo,method)
   est=evaluate(fit,whole[:,None,:2])[:,0,0]
   valid.append(metrics(dict(**tag,muestra='todos'),whole[:,2],est,fit[2][:,0,0]))
   if obj=='Lamp5':continue
   for idx,label in [(ids,'todas'),(rem,'sin_imagen')]:
    p=P.loc[idx,base+['memoria','casi']].copy()
    inp=X.loc[idx].to_numpy()
    sc=evaluate(model,inp)
    assert np.linalg.matrix_rank(np.column_stack([np.ones(len(sc)),sc]))==3
    if label=='todas' and method=='dual':boot.extend(dboot(a,inp,p,obj))
    for target in ['memoria','casi']:
     for term in ['indice','diferencia','inverso','sola']:
      val=primary(p,sc,target,term)
      records.append(dict(**tag,muestra=label,variable=target,medida=term,correlacion=np.corrcoef(sc.T)[0,1],**val))
     check=p.assign(arn=inp[:,0],atac=inp[:,1])
     exact=single(check,check.arn,base+['atac'],target)['rmse']
     assert abs(exact-records[-2]['rmse'])<1e-9 and abs(exact-records[-3]['rmse'])<1.e-9
   if method=='dual':
    z=(a[:,:2]-mu)/sd
    cc=solve(z.T@z+.25*(len(a)-1)*np.eye(2),z.T@(a[:,2:]-av))
    assert np.allclose(cc,beta)
 t=pd.DataFrame(valid)
 m=pd.DataFrame(records)
 ix=m.index[(m.modelo=='dual')&(m.variable=='memoria')&(m.muestra=='todas')&m.medida.isin(['indice','diferencia'])]
 assert len(ix)==6
 m.loc[ix,'p_holm']=holm(m.loc[ix,'p'].to_numpy())
 save(t,'calibrar_tejido');save(m,'calibrar_memoria')
 d=pd.DataFrame(boot,columns='objetivo modo medida base_calibracion n repeticiones li mediana ls positivo'.split())
 save(d,'calibrar_rango')
 f=pd.DataFrame(coeff,columns='objetivo modelo n media_ARN media_ATAC de_ARN de_ATAC media_imagen beta_ARN beta_ATAC'.split())
 save(f,'calibrar_pesos')
 print(t[t.modelo.isin(['dual','ARN','ATAC'])][['objetivo','modelo','muestra','r','rmse0','rmse','mejora','favor']].round(4).to_string(index=False))
 print(f.query("modelo=='dual'").round(3).to_string(index=False))
 print(m.loc[ix,['objetivo','medida','r','correlacion','mejora','fav','p','p_holm']].round(4).to_string(index=False))
 print(d.query("modo=='conjunto'").round(3).to_string(index=False))
if __name__=='__main__':compute()
