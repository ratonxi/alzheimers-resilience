from tiempo import visits
from prediccion import weights,predict,lambdas
from identidad import build
from estadistica import *
from programas import INH,EXC
from scipy.special import log_expit
def prepare_all():
 t=visits().loc[ids].copy()
 a=build();S=a[(~a.multi)&a.accept&a.pred.between(0,17)]
 k=pd.crosstab(S.id,S.pred).reindex(index=t.index,columns=range(18),fill_value=0)
 A=np.log(k.mask(k==0,.5).div(k.sum(axis=1),axis=0))
 A.columns=INH+EXC
 assert np.allclose(t.fraccion,A.Sst)
 views={'red':A}
 for col,file in [('atlas','10Xv3_1'),('atac','ATAC')]:
  s=read(R/('valores_'+file+'.tsv')).set_index('id').loc[t.index,INH+EXC]
  views[col]=pd.DataFrame(log_expit(s.to_numpy()),index=t.index,columns=INH+EXC)
 return t,views
def getrow(C,X,tr,te):
 # Recalcular normalización dentro de cada división. Las covariables permanecen sin penalizar.
 A=C[tr];inv=np.linalg.pinv(A)
 B=C[te]@inv
 scale=X[tr].std(axis=0);scale[scale<1.e-6]=1
 Z=(X-X[tr].mean(axis=0))/scale
 Z0=Z[tr];R=Z0-A@(inv@Z0);res=Z[te]-B@Z0
 g=np.sum(R*R,axis=0)
 w=res[:,:,None]/(g[:,None]+len(tr)*lambdas[None,:])[None,:,:]
 return B,B[:,None,None,:]+w[:,:,:,None]*R.T[None,:,None,:]
def one(C,X,groups,fold):
 tr=np.flatnonzero(groups!=fold);te=np.flatnonzero(groups==fold)
 b,w=getrow(C,X,tr,te)
 W=np.zeros((len(tr),X.shape[1],len(lambdas),len(tr)))
 I=np.arange(len(tr))
 for j in I:
  use=I[I!=j]
  _,u=getrow(C,X,tr[use],tr[[j]])
  W[j][:,:,use]=u[0]
 assert np.allclose(W.sum(axis=-1),1) and np.all(W[I,:,:,I]==0.)
 return tr,te,b,w,W
def select(C,X,Y,groups,verify=False):
 K=X.shape[1];m=len(lambdas);n=len(C);L=Y.shape[1]
 pred=np.zeros((n,K+1,L));base=np.zeros((n,L));picks=np.zeros(n,dtype=int);visits=np.zeros(n)
 for fold in np.unique(groups):
  tr,te,b,w,W=one(C,X,groups,fold)
  visits[te]+=1
  assert not np.intersect1d(tr,te).size
  tar=Y[tr]
  base[te]=b@tar
  if verify and fold==np.min(groups):
   # Una partición externa e interna se coteja con la solución directa, incluidas las escalas.
   for ix in [0,5,9,16]:
    for j in [0,3]:
     for st,se,expect in [(tr,te[0],w[0,ix,j]@tar[:,0]),(tr[1:],tr[0],W[0,ix,j]@tar[:,0])]:
      v=X[:,ix]
      mat=np.column_stack([C,(v-v[st].mean())/(v[st].std() if v[st].std()>=1.e-6 else 1.)])
      train=np.vstack([mat[st],np.eye(mat.shape[1])[-1]*np.sqrt(len(st)*lambdas[j])])
      direct=mat[se]@np.linalg.lstsq(train,np.r_[Y[st,0],0.],rcond=None)[0]
      assert abs(direct-expect)<1.e-6
  # Cada candidato tiene su error interior en las observaciones que le corresponden.
  smooth=np.moveaxis(W,0,2)-np.eye(len(tr))[None,None,:,:]
  J=(smooth.transpose(0,1,3,2)@smooth).reshape(K*m*len(tr),len(tr))
  err=np.einsum('tkn,kn->tn',(J@tar).reshape(K*m,len(tr),L),tar).reshape(K,m,L)
  first=err.argmin(axis=1)
  best=err.min(axis=1).argmin(axis=0)
  preds=(w.reshape(-1,len(tr))@tar).reshape(len(te),K,m,L)
  chosen=np.take_along_axis(preds,first[None,:,None,:],axis=2)[:,:,0,:]
  pred[te,:K]=chosen
  pred[te,-1]=chosen[:,best,np.arange(L)]
  picks[te]=best[0]
 assert np.all(visits==1)
 return pred,base,picks
def main():
 t,views=prepare_all();out=[];preds=[];count=[];stab=[];stabs=[]
 for source,A in views.items():
  methods=[(k,'base',BASE) for k in ['memoria','casi']]
  if source=='red':methods+=[(k,'base',BASE) for k in ['lineal','menos_ultima']]+[(g,nm,co) for g in ['memoria','casi'] for nm,co in [('calidad',BASE+Q),('otras',BASE+CO),('amplio',BASE+Q+CO+['l_tau','l_ab'])]]
  for target,adj,terms in methods:
   f=t[[target]+terms].dropna();C=design(f[terms]);X=A.loc[f.index].to_numpy();assert np.isfinite(X).all()
   y=f[target].to_numpy();n=len(y);ix=np.arange(n)
   H=np.eye(n)-C@np.linalg.pinv(C);u=H@y
   rng=np.random.default_rng(81490)
   perm=(y-u)[:,None]+rng.permuted(np.tile(u[:,None],(1,1999)),axis=0)
   check=y[:,None]+np.eye(n)
   YY=np.c_[y,perm,check]
   pr,base,choices=select(C,X,YY,ix,True)
   assert np.allclose(pr[np.arange(n),:,np.arange(n)+2000],pr[:,:,0],atol=1.e-7)
   assert np.allclose(base[:,0],y-u/np.diag(H))
   if source=='red' and adj=='base':
    w,wi=weights(f[terms].to_numpy(),X[:,0])
    single=predict(YY[:,:2],w,wi)[0]
    assert np.max(abs(pr[:,0,:2]-single))<1.e-6
   b0=np.mean((base[:,:2000]-YY[:,:2000])**2,axis=0)
   err=np.mean((pr[:,:,:2000]-YY[:,None,:2000])**2,axis=0)
   imp=100*(1-np.sqrt(err/b0[None,:]));mx=imp[:-1].max(axis=0)
   pos=np.argmax(imp[:-1,0])
   for j,name in enumerate([*A.columns,'elegida']):
    amount=int((choices==j).sum()) if j<18 else n
    out.append([source,target,adj,name,n,amount,np.sqrt(b0[0]),np.sqrt(err[j,0]),imp[j,0],np.mean(imp[j]>=imp[j,0]-1.e-8),np.mean(mx>=imp[j,0]-1.e-8) if j<18 else np.nan,np.sum(abs(pr[:,j,0]-y)<abs(base[:,0]-y))])
   print(source,target,adj,n,'Sst',round(imp[0,0],3),'selecc',sum(choices==0),'anidada',round(imp[-1,0],3),'p',out[-1][-3],'max',out[-19][-2],flush=True)
   if source=='red' and adj=='base' and target in ['memoria','casi']:
    scores=[]
    for rep in range(100):
     splits=rng.permutation(ix)%5
     pp,b,ch=select(C,X,y[:,None],splits,rep==0)
     ef=100*(1-np.sqrt(np.mean((pp[:,:,0]-y[:,None])**2,axis=0)/np.mean((b[:,0]-y)**2)))
     scores.append([ef[0],ef[-1],sum(ch==0)/n])
    zz=np.array(scores)
    for j,metric in enumerate(['sst','elegida','veces_Sst']):
     stabs.append([target,metric,n,len(scores),*np.quantile(zz[:,j],[.025,.5,.975]),np.mean(zz[:,j]>0)])
 a=pd.DataFrame(out,columns='fuente variable ajuste tipo n veces rmse_base rmse mejora p pmax favorables'.split())
 a['q']=bh(a.p);a['q_seleccion']=np.nan
 v=a.tipo=='elegida';a.loc[v,'q_seleccion']=bh(a.loc[v,'p'])
 b=pd.DataFrame(stabs,columns='variable metrica n repeticiones p025 mediana p975 positivo'.split())
 save(a,'memoria_seleccion');save(b,'memoria_estabilidad')
 print(b.round(3).to_string(index=False),flush=True)
if __name__=='__main__':main()
