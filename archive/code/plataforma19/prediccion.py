from base import *
r=read(O/'seleccion_MTG.tsv')
unclass=r[r.identidad=='sin_clase'].groupby('id').n.sum()/r.groupby('id').n.sum()
a=P.loc[ids].copy()
a['tauLog']=np.log10(a.tau_MTG+.001)
a['sin_clase']=unclass[ids]
a['Sst']=odds(mtg)[ids]
y=a.casi.to_numpy()
n=len(a)
means=(y.sum()-y)/(n-1)
cols=[k for k in mtg if k not in ['N','I','E']]
assert len(cols)==18
props=np.log(mtg.loc[ids,cols].to_numpy(float)+.5)
R=props-props.mean(axis=1)[:,None]
h=Path('../neuronas17/matrices/L23-IT')
meta=read(h.with_suffix('.tsv')).reset_index().set_index('id').loc[ids]
with np.load(h.with_suffix('.npz')) as file:
 raw=file['X'][meta['index'].to_numpy()].astype(float)
assert np.allclose(raw.sum(axis=1),meta.UMI) and raw.shape==(47,36601)
G=np.log2(1+1e6*raw/raw.sum(axis=1)[:,None])
grid=np.r_[np.inf,10.**np.arange(4,-5,-1)]
def Qproj(Z):
 assert np.linalg.matrix_rank(Z)==Z.shape[1]
 Q=np.linalg.qr(Z,mode='reduced')[0]
 return np.eye(len(Z))-Q@Q.T
def calc(Z,y,K,lambdas):
 H=Qproj(Z)
 vals,V=np.linalg.eigh(H@K@H)
 vals=np.maximum(vals,0)
 B=H@V
 w=1/(1+vals[None,:]/lambdas[:,None])
 return (w*(B.T@y)[None,:])@B.T/(w@(B**2).T)
def direct(Z,y,K,pen,q):
 active=np.arange(len(y))!=q
 z=Z[active];k=K[active][:,active]
 h=Qproj(z)
 alpha=np.zeros(len(z)) if np.isinf(pen) else h@np.linalg.solve(h@k@h+pen*np.eye(len(z)),h@y[active])
 beta=np.linalg.lstsq(z,y[active]-k@alpha,rcond=None)[0]
 return float(Z[q]@beta+K[q,active]@alpha)
def cv(Z,X=None):
 if X is None:
  H=Qproj(Z)
  yhat=y-(H@y)/np.diag(H)
  assert np.allclose(yhat,[direct(Z,y,np.zeros((n,n)),np.inf,q) for q in range(n)],atol=1e-10)
  return yhat,np.repeat(np.nan,n)
 K=X@X.T/X.shape[1]
 pred=[];par=[]
 for j in range(n):
  ix=np.arange(n)!=j;z=Z[ix];k=K[ix][:,ix];yy=y[ix]
  errors=calc(z,yy,k,grid)
  mse=np.mean(errors**2,axis=1)
  best=grid[np.flatnonzero(mse<=mse.min()+1e-13)[0]]
  par.append(best)
  pred.append(direct(Z,y,K,best,j))
  if j in [0,24,46]:
   for li in [0,3,7,9]:
    for q in (4,31):
     assert abs(direct(z,yy,k,grid[li],q)-(yy[q]-errors[li,q]))<1e-7
 return np.array(pred),np.array(par)
tab=[];preds=[]
def entry(b,name,r,t):
 diff=r-y
 out=(b,name,n,np.mean(np.abs(diff)),np.sqrt(np.mean(diff**2)),1-diff@diff/np.square(y-y.mean()).sum(),np.isinf(t).sum() if not np.isnan(t).all() else np.nan)
 tab.append(out)
 preds.extend(list(zip(ids,[b]*n,[name]*n,y,r,t)))
entry('media','media',means,np.repeat(np.nan,n))
for b,features in [('basico',base),('ampliado',base+['late','lewy','microinfartos','tauLog','pmi','ph','rin'])]:
 for nm,extra,X in [('referencia',[],None),('Sst',['Sst'],None),('sin_clase',['sin_clase'],None),('18_fracciones',[],R),('ARN_global',[],G),('Sst_ARN',['Sst'],G)]:
  Z=np.column_stack([np.ones(n),a[features+extra].to_numpy(float)])
  entry(b,nm,*cv(Z,X))
out=pd.DataFrame(tab,columns=['base','modelo','donantes','MAE','RMSE','R2','bloque_anulado'])
print(out.round(6).to_string(index=False))
save(out,'modelos')
save(pd.DataFrame(preds,columns=['id','base','modelo','objetivo','estimacion','penalizacion']),'estimaciones')
