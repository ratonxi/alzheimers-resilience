from fraccion_sinaptica import *
from chicago_predecir import fit_small,trainz,folds
def run_many(X,Y,blocks,inspect_all):
 # Un ajuste por proteína en cada partición. La penalización solo se aplica al coeficiente de la proteína.
 ix=np.arange(len(X));B=len(Y);K=X.shape[1];r0=np.zeros(B);diff=np.zeros((B,K))
 for tr,te in folds(blocks,ix):
  z=trainz(X,tr);Z=z[tr];T=z[te]
  expo=Z/(np.sum(Z**2,axis=0)+1)
  pred=Y[:,tr].mean(axis=1,keepdims=True)
  d=Y[:,te]-pred
  r0+=np.sum(d*d,axis=1)
  test2=np.sum(T*T,axis=0)
  for start in range(0,B,256):
   h=slice(start,start+256)
   beta=(Y[h][:,tr]-pred[h])@expo
   diff[h]+=beta**2*test2-2*beta*(d[h]@T)
  for k in inspect_all:
   for j in [0,1,87]:
    direct=fit_small(X[:,[k]],Y[j],tr,te)
    assert np.allclose(direct,pred[j]+T[:,k]*(Y[j,tr]@expo[:,k]),atol=1.e-9)
 values=100*(1-np.sqrt(1+diff/r0[:,None]))
 null=np.max(values[1:],axis=1)
 p=(1+np.sum(values[1:]>=values[[0]]-1.e-9,axis=0))/B
 pmax=(1+np.sum(null[:,None]>=values[[0]]-1.e-9,axis=0))/B
 return pd.DataFrame({'rmse_media':np.sqrt(r0[0]/len(X)),'rmse':np.sqrt((r0[0]+diff[0])/len(X)),'mejora':values[0],'puesto':pd.Series(-values[0]).rank(method='min').astype(int),'p':p,'p_max':pmax,'q':bh(p),'mediana_max':np.median(null),'p95_max':np.quantile(null,.95)})
def resample(Z,y,blocks,n=2499):
 rng=np.random.default_rng(815);ix=np.arange(len(y))
 I=np.stack([ix]+[np.zeros(len(ix),int)]*n)
 for b in np.unique(blocks):
  w=ix[blocks==b];I[1:,w]=rng.choice(w,(n,len(w)))
 D=np.zeros((len(I),Z.shape[1]));ref=np.zeros(len(I))
 for tr,te in folds(blocks,ix):
  train=I[:,tr];test=I[:,te]
  X=Z[train];U=Z[test];Y=y[train];T=y[test]
  med=X.mean(axis=1,keepdims=True);sd=X.std(axis=1,keepdims=True)
  X=(X-med)/np.maximum(sd,1e-10);U=(U-med)/np.maximum(sd,1e-10)
  avg=Y.mean(axis=1,keepdims=True)
  W=((Y-avg)[:,:,None]*X).sum(axis=1)/(1+(X*X).sum(axis=1))
  D+=(((T-avg)[:,:,None]-U*W[:,None,:])**2).sum(axis=1)
  ref+=((T-avg)**2).sum(axis=1)
 return 100*(1-np.sqrt(D/ref[:,None]))
def main():
 d,ref,raw=initial()
 control=read(R/'sinaptica_pred.tsv')
 A=[];B=[]
 for group,f in blocks(d):
  if group=='baja':continue
  block=f.lote.to_numpy();y=f.cog.to_numpy()
  rng=np.random.default_rng(8017)
  Y=np.tile(y,(5000,1))
  for k in np.unique(block):
   ss=block==k
   Y[1:,ss]=rng.permuted(Y[1:,ss],axis=1)
  for code,(t,U,good,_) in raw.items():
   X=U[f.index][:,good];proteins=t[good].reset_index(drop=True)
   targets=['VGF','NRN1']+(['NPTX2'] if code=='S3' else [])
   ids=[proteins.index[proteins.GeneName==v].item() for v in targets]
   out=run_many(X,Y,block,ids)
   out=pd.concat([proteins,out],axis=1).assign(fuente=code,muestra=group,n=len(f))
   A.append(out)
   boot=resample(X[:,ids],y,block)
   assert np.allclose(boot[0],out.loc[ids,'mejora'],atol=1e-8)
   for i,k in enumerate(targets):
    if code=='S3':
     ref0=control.query("grupo==@group and modelo==@k and base=='media' and conjunto=='todos'")
     assert np.isclose(out.loc[ids[i],'mejora'],ref0.mejora.item())
    B.append([group,code,len(f),k,boot[0,i],*np.quantile(boot[1:,i],[.025,.5,.975])])
   if code=='S3':
    v=boot[:,2]-boot[:,0];B.append([group,code,len(f),'NPTX2_menos_VGF',v[0],*np.quantile(v[1:],[.025,.5,.975])])
   print(group,code,len(out),out.loc[ids,['GeneName','mejora','puesto','p','p_max','p95_max']].round(5).to_string(index=False),flush=True)
 a=pd.concat(A,ignore_index=True);b=pd.DataFrame(B,columns='muestra fuente n gen mejora li mediana ls'.split())
 save(a,'sinaptica_pred_panel');save(b,'sinaptica_pred_boot')
 print(b.round(3).to_string(index=False),flush=True)
if __name__=='__main__':main()
