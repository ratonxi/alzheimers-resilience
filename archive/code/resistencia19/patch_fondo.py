from patch_predecir import *
from scipy.spatial import cKDTree
def generate(t,chan,nb=499):
 ix=np.load(PDIR/'nombres.npz');x=np.memmap(PDIR/'exp.bin',dtype='float32',mode='r',shape=(len(ix['cells']),len(ix['genes'])))
 sel=pd.Index(ix['cells']).get_indexer(t.patched_cell_container)
 ixchan=pd.Index(ix['genes']).get_indexer(chan)
 assert np.min(sel)>=0 and np.min(ixchan)>=0
 x=x[sel].astype(float)
 assert np.array_equal(x[:,ixchan],t[chan].to_numpy())
 use=~np.isin(ix['genes'],chan+['SST','VIP','PVALB','GAD1','GAD2'])
 prop=np.c_[(x>0).mean(axis=0),x.mean(axis=0),x.std(axis=0)]
 prop[:,1:]=np.log1p(prop[:,1:])
 norm=stats.zscore(prop)
 rng=np.random.default_rng(8149)
 closest=np.flatnonzero(use)[cKDTree(norm[use]).query(norm[ixchan],k=300)[1]]
 out=[];audit=[]
 for j in range(nb):
  cols=np.zeros(len(chan),int);used=set()
  for k in rng.permutation(len(chan)):
   pool=closest[k];q=[v for v in pool[:60] if v not in used]
   if len(q)<12:q=[v for v in pool if v not in used]
   v=rng.choice(q[:24]);cols[k]=v;used.add(v)
  assert len(used)==len(chan) and use[cols].all()
  out.append(cols)
  audit.append([j,*prop[cols].mean(axis=0),np.linalg.norm(norm[cols]-norm[ixchan],axis=1).mean()])
 audit.append([-1,*prop[ixchan].mean(axis=0),0])
 save(pd.DataFrame(audit,columns=['panel','deteccion','log1p_media','log1p_sd','distancia']),'patch_emparejados')
 np.save(PDIR/'fondo.npy',np.array(out))
 return x,out
def oof(x,y,grp,it=0):
 yhat=np.full_like(y,np.nan)
 for j,(tr,test) in enumerate(split(y,np.arange(len(y)),grp,811+it)):
  assert not set(grp[tr])&set(grp[test])
  if x.shape[1]==0:
   yhat[test]=error(y[tr],tr,grp).mean(axis=0)
   continue
  vhat=np.full((len(y),len(LAM),y.shape[1]),np.nan)
  for fit,valid in split(y,tr,grp,j+it*10):
   assert not set(grp[fit])&set(grp[valid]) and not set(grp[test])&(set(grp[fit])|set(grp[valid]))
   vhat[valid]=ridge(x,y,fit,valid,grp)
  loss=error(np.square(vhat[tr]-y[tr,None,:]),tr,grp)
  assert np.isfinite(loss).all()
  best=loss.mean(axis=0).argmin(axis=0)
  preds=ridge(x,y,tr,test,grp)
  yhat[test]=preds[:,best,np.arange(len(best))]
 assert np.isfinite(yhat).all()
 return yhat
def compute(x,y,grp,it):
 h=oof(x,y,grp,it)
 return error((h-y)**2,np.arange(len(y)),grp).mean(axis=0)**.5
def main():
 q,chan=readpatch()
 t=dict(samples(q))['revisada']
 _,grp=np.unique(t.Donor.to_numpy(),return_inverse=True)
 base=covars(t,'subtipo');Y=t[FEATURES].to_numpy()
 s=t.SST.to_numpy();a=t[chan].to_numpy()
 z={'media':base[:,:0],'base':base,'base_SST':np.c_[base,s],'base_canales':np.c_[base,a],'base_ambos':np.c_[base,a,s]}
 reps=[];obs=None
 for scale,y in [('original',Y),('transformado',np.c_[np.log(Y[:,:5]),np.arcsinh(Y[:,5]/.05)])]:
  trials={k:np.stack([compute(x,y,grp,it) for it in range(25)]) for k,x in z.items()}
  for k,r in trials.items():
   for ref in ['media','base']:
    if k==ref:continue
    metric=100*(1-r/trials[ref])
    for j,key in enumerate(FEATURES):
     m=metric[:,j]
     reps.append([scale,k,ref,key,len(m),m.mean(),*np.quantile(m,[.05,.5,.95]),int((m>0).sum())])
  if scale=='original':obs=np.stack([100*(1-trials[sel]/trials['base']) for sel in ['base_canales','base_SST']])
 rep=pd.DataFrame(reps,columns=['escala','modelo','referencia','variable','repeticiones','media','p05','mediana','p95','positivos'])
 save(rep,'patch_repeticiones')
 print(rep[(rep.modelo=='base_canales')&(rep.referencia=='base')].round(3).to_string(index=False),flush=True)
 x,pan=generate(t,chan)
 start=time.time()
 # La misma validación cruzada anidada para cada panel y el observado. Las tres particiones iniciales se comparten.
 base_rm=np.stack([compute(base,Y,grp,it) for it in range(3)])
 null=[]
 for j,sub in enumerate(pan):
  trial=np.c_[base,x[:,sub]]
  err=np.stack([compute(trial,Y,grp,it) for it in range(3)])
  null.append((100*(1-err/base_rm)).mean(axis=0))
  if j%50==0:print(j,round(time.time()-start,1),flush=True)
 f=pd.DataFrame(null,columns=FEATURES);save(f,'patch_fondo')
 actual=obs[0,:3].mean(axis=0)
 p=(1+(f.values>=actual).sum(axis=0))/(1+len(f));lo,mid,hi=np.quantile(null,[.025,.5,.975],axis=0)
 a=pd.DataFrame({'variable':FEATURES,'mejora':actual,'fondo_lo':lo,'fondo_med':mid,'fondo_hi':hi,'p':p,'q':bh(p),'p2':np.r_[np.minimum(1,p[:2]*2),[np.nan]*4]})
 save(a,'patch_azar');print(a.round(3).to_string(index=False))
if __name__=='__main__':main()
