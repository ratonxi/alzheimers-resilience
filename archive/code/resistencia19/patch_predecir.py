from patch_electrica import *
LAM=np.array([.001,.01,.1,1,10,100,1000])
def ridge(X,Y,tr,test,gg):
 z=X[tr];w=Y[tr]
 _,ig,n=np.unique(gg[tr],return_inverse=True,return_counts=True)
 wt=1/n[ig];wt/=wt.sum()
 mu=wt@z;mean=wt@w;sd=np.sqrt(wt@((z-mu)**2))
 ix=sd>1.e-7
 if not np.any(ix):return np.broadcast_to(mean,(len(test),len(LAM),len(mean))).copy()
 z=((z-mu)[:,ix]/sd[ix])*np.sqrt(wt)[:,None]
 xt=(X[test][:,ix]-mu[ix])/sd[ix]
 v=(w-mean)*np.sqrt(wt)[:,None]
 # Penalización respecto al promedio del error por donante. Descomposición por la dimensión menor.
 if z.shape[1]<=len(tr):
  d,u=np.linalg.eigh(z.T@z)
  a=xt@u;b=u.T@(z.T@v)
 else:
  d,u=np.linalg.eigh(z@z.T)
  a=(xt@z.T)@u;b=u.T@v
 return ((a[:,None,:]/(np.maximum(d,0)[None,None,:]+LAM[None,:,None]))@b)+mean
def split(Y,ids,grp,level):
 take=np.unique(grp[ids])
 rng=np.random.default_rng(level+731)
 s=rng.permutation(take)
 for gg in np.array_split(s,5):
  k=np.isin(grp[ids],gg)
  yield ids[~k],ids[k]
def error(arr,rows,gg):
 ix,u,n=np.unique(gg[rows],return_inverse=True,return_counts=True)
 e=np.zeros((len(ix),*arr.shape[1:]))
 np.add.at(e,u,arr)
 return e/n.reshape(-1,*([1]*(e.ndim-1)))
def nested(x,y,grp,one=None):
 yhat=np.full_like(y,np.nan);lams=[]
 for j,g in enumerate(np.unique(grp)):
  if one is not None and j!=one:continue
  tr=np.flatnonzero(grp!=g);test=np.flatnonzero(grp==g)
  oof=np.full((len(y),len(LAM),y.shape[1]),np.nan)
  for fit,valid in split(y,tr,grp,j):
   assert not set(grp[fit])&set(grp[valid]) and g not in set(grp[fit])|set(grp[valid])
   oof[valid]=ridge(x,y,fit,valid,grp)
  loss=error(np.square(oof[tr]-y[tr,None,:]),tr,grp)
  assert np.isfinite(loss).all()
  best=loss.mean(axis=0).argmin(axis=0)
  preds=ridge(x,y,tr,test,grp)
  yhat[test]=preds[:,best,np.arange(len(best))];lams.append(LAM[best])
 return yhat,np.array(lams)
def run():
 q,chan=readpatch();results=[];long=[]
 for group,t in samples(q):
  if group not in ['revisada','inicial','cultivo','todas','excluirChodl']:continue
  _,grp=np.unique(t.Donor.to_numpy(),return_inverse=True)
  n=len(np.unique(grp));p=np.arange(len(t));Y=t[FEATURES].to_numpy(float)
  base=covars(t,'subtipo')
  A=t[chan].to_numpy(float)
  s=t.SST.to_numpy()
  M={'base':base,'base_SST':np.c_[base,s],'base_canales':np.c_[base,A],'base_ambos':np.c_[base,A,s],'SST':s[:,None]}
  yhat={};err={};ls={}
  for name,x in M.items():
   pred,lam=nested(x,Y,grp)
   assert np.isfinite(pred).all()
   if group=='revisada':
    Y1=Y.copy();Y1[grp==0]+=1e6
    t1,l1=nested(x,Y1,grp,one=0)
    assert np.allclose(t1[grp==0],pred[grp==0]) and np.allclose(lam[0],l1[0])
   e=error(np.square(pred-Y),p,grp)
   yhat[name]=pred;err[name]=e;ls[name]=lam
  print(group,len(t),n,flush=True)
  gen=np.random.default_rng(21678)
  bw=gen.multinomial(n,[1/n]*n,9999)/n
  for ref,key in [('base','base_SST'),('base','base_canales'),('base_canales','base_ambos'),('base','base_ambos'),('base','SST')]:
   a=err[ref];b=err[key];sm=np.sqrt(a.mean(axis=0));km=np.sqrt(b.mean(axis=0));gain=100*(1-km/sm)
   lo,hi=np.quantile(100*(1-np.sqrt((bw@b)/(bw@a))),[.025,.975],axis=0)
   for j,k in enumerate(FEATURES):
    improve=int((b[:,j]<a[:,j]).sum())
    cor=np.corrcoef(Y[:,j],yhat[key][:,j])[0,1]
    results.append([group,ref,key,k,len(t),n,sm[j],km[j],gain[j],lo[j],hi[j],improve,cor,np.median(ls[key][:,j])])
  for name,y in yhat.items():
   long.append(pd.DataFrame({'grupo':group,'modelo':name,'Donor':t.Donor,'sid':t.specimen_id,**dict(zip(FEATURES,y.T))}))
 z=pd.DataFrame(results,columns=['grupo','base','modelo','variable','n','donantes','rmse0','rmse','mejora','inf','sup','mejores','r','lambda'])
 pd.concat(long).to_parquet(PDIR/'predicciones.parquet',index=False)
 save(z,'patch_prediccion')
 print(z[(z.grupo=='revisada')&z.modelo.isin(['base_SST','base_canales'])].round(4).to_string(index=False))
if __name__=='__main__':run()
