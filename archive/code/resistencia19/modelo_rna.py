from aprendizaje import *
from extraer import getx
import gc
def normx(x):
 z=x.astype('float32');z*=np.float32(1000)/np.maximum(z.sum(axis=1,keepdims=True),1)
 return np.sqrt(z,out=z)
def reduce(cells,lib,n,rng):
 return rng.binomial(cells,np.minimum(n/np.maximum(lib,1),1)[:,None]).astype('uint16')
def model():
 data=pd.read_parquet(DATA/'rna_final.parquet')
 n=len(data);x=getx();dep=np.load(DATA/'rna_qc.npz')['n']
 assert len(dep)==len(data)==x.shape[0] and data.ok.all()
 panel=read(R/'panel.tsv');mx=read(R/'marcadores_aprendidos.tsv')
 assert not mx.gen.isin(DROP).any()
 folds=data.fold.to_numpy();mult=data.multi.to_numpy()
 y=encode(data['sub']);assert (y>=0).all()
 ans=np.zeros((n,NC),np.float32);valid=np.zeros(n,bool)
 # Alternativa individual muy sencilla. Cada célula busca el centro de clase más cercano tras quitar la media.
 simple=np.zeros(n,np.int16);classif=[];thresholds=[]
 preds=pd.DataFrame(index=data.index)
 for v in ['full','low1000','low2000','low4000','low8000','sin15']:
  preds['clase_'+v]=-1;preds['prob_'+v]=np.nan;preds['pSst_'+v]=np.nan;preds['acepta_'+v]=False
 for f in range(7):
  t0=time.time();rng=np.random.default_rng(550+f)
  tr=np.flatnonzero((folds!=f)&(folds!=(f+1)%7)&~mult)
  ca=np.flatnonzero((folds==(f+1)%7)&~mult)
  te=np.flatnonzero(folds==f)
  assert len(set(data.iloc[tr].id).intersection(data.iloc[te].id))==0
  ff=mx[mx.test==f];sel=np.flatnonzero(panel.columna_0.isin(ff.columna))
  sidx=np.flatnonzero(panel.iloc[sel].simbolo.isin(ff[ff.tipo=='Sst'].sort_values('valor',ascending=False).drop_duplicates('gen').head(15).gen))
  bi=sample(y,tr,rng,cap=6500)
  def dense(ii):
   return x[ii].toarray()[:,sel].copy()
  q=dense(bi)
  z=normx(q)
  mu=np.stack([z[y[bi]==k].mean(axis=0) for k in range(NC)])
  center=mu.mean(axis=0);mus=unorm(mu-center,1)
  # Incorporar un segundo pase a menor profundidad sin subir lecturas que no se han observado.
  r2=np.arange(len(bi))[::2]
  cut=np.exp(rng.uniform(np.log(1800),np.log(12000),len(r2)))
  thin=normx(reduce(q[r2],dep[bi[r2]],cut,rng))
  ztr=np.vstack([z,thin])
  mean=ztr.mean(0);sd=ztr.std(0)+.22
  ztr-=mean;ztr/=sd
  net=NN(len(sel),2937+f,96).train(ztr,np.r_[y[bi],y[bi[r2]]],epochs=13)
  del ztr,z,q,thin
  def project(arr):
   return net.logits((normx(arr)-mean)/sd)
  ca1=rng.choice(ca,size=min(len(ca),50000),replace=False);ca1.sort()
  lc=np.concatenate([project(dense(ii)) for ii in np.array_split(ca1,5)])
  cal=calibrate(lc,y[ca1]);th,nn,prc=selective(apply(lc,cal),y[ca1])
  thresholds.extend([(f,k,th[i],nn[i],prc[i],cal[0]) for i,k in enumerate(CLASSES)])
  np.savez(DATA/f'modelo_rna_{f}.npz',sel=sel,mean=mean,sd=sd,W=net.theta[0],b=net.theta[1],U=net.theta[2],d=net.theta[3],cal=cal,th=th,ablate=sidx)
  for ii in np.array_split(te,int(np.ceil(len(te)/10000))):
   x0=dense(ii);simple[ii]=np.argmax((normx(x0)-center)@mus.T,axis=1)
   for key,dp in [('full',0),('low1000',1000),('low2000',2000),('low4000',4000),('low8000',8000),('sin15',0)]:
    xx=x0
    if dp>0:xx=reduce(x0,dep[ii],dp,rng)
    if key=='sin15':
     xx=x0.copy();xx[:,sidx]=0
    p=apply(project(xx),cal);pred=p.argmax(axis=1)
    accept=(p.max(axis=1)>=th[pred])&((xx>0).sum(axis=1)>=10)
    if key=='full':ans[ii]=p;valid[ii]=accept
    preds.loc[ii,'clase_'+key]=pred;preds.loc[ii,'prob_'+key]=p.max(axis=1)
    preds.loc[ii,'pSst_'+key]=p[:,0];preds.loc[ii,'acepta_'+key]=accept
  print('pliegue',f,len(bi),len(te),time.time()-t0,'aciertos prueba',np.mean(ans[te].argmax(axis=1)==y[te]),'vpp Sst',np.mean(y[te][(ans[te].argmax(axis=1)==0)&valid[te]]==0),flush=True)
  gc.collect()
 np.save(DATA/'p_rna.npy',ans)
 preds['simple']=simple;preds.to_parquet(DATA/'pred_rna.parquet',index=False)
 save(pd.DataFrame(thresholds,columns=['test','tipo','umbral','n_cal','vpp_cal','escala']),'umbrales_RNA')
 evaluate('ARN',y,ans,{'31':~mult,'multi':mult,'global':np.ones(n,bool)},valid)
 # sensibilidad a profundidad en núcleos con >=8000 moléculas para comparaciones sobre exactamente los mismos núcleos
 stat=[]
 for method,idx in [('multi',mult),('31',~mult)]:
  for variant in ['simple','full','low1000','low2000','low4000','low8000','sin15']:
   pre=preds['simple' if variant=='simple' else 'clase_'+variant].to_numpy()
   mask=idx&(dep>=8000)
   for policy in ['todo','acepta']:
    good=mask.copy()
    if policy=='acepta':
     if variant=='simple':continue
     good&=preds['acepta_'+variant].to_numpy()
    for kk,typ in enumerate(CLASSES):
     hit=np.sum(good&(pre==kk)&(y==kk));truth=np.sum(mask&(y==kk));calls=np.sum(good&(pre==kk))
     stat.append((method,variant,policy,typ,mask.sum(),truth,calls,hit,hit/max(truth,1),hit/max(calls,1),good.sum()/mask.sum(),np.mean(pre[good]==y[good])))
 save(pd.DataFrame(stat,columns=['metodo','variante','regla','tipo','total','reales','llamadas','aciertos','sens','vpp','cobertura','exactitud']),'profundidad')
if __name__=='__main__':model()
