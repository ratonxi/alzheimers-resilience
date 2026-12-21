from datos import *
# All fitted transforms are restricted to training donors. A prediction matrix permits the same
# predictions under permutations without any further data-adaptive tuning.
counts=e['sea'][z.act.to_numpy()==1].astype(float)
glogs=np.log2(1+1e6*counts/a.umis.to_numpy()[:,None])
def scale(M,t):
 sd=M[t].std(0)
 return (M-M[t].mean(0))/np.where(sd>1e-10,sd,1)
def trainx(df,kk,t):
 return np.column_stack([np.ones(len(df)),scale(df[kk].to_numpy(float),t)])
def ridge(X,t,reg=.1):
 Z=X[t]
 pen=reg*len(t)*np.eye(Z.shape[1]);pen[0,0]=0
 return np.linalg.solve(Z.T@Z+pen,Z.T)
def mol(t,v,basefit,genes_all=False):
 keep=(np.median(counts[t],axis=0)>=10) & (np.std(glogs[t],axis=0)>1e-8)
 gn=glogs[:,keep]
 G=scale(gn,t)
 C=trainx(x,m4,t)
 p=np.linalg.pinv(C[t])
 M=G-C@(p@G[t])
 f=M[t]
 # Shrinkage for expression residuals with ridge penalty equal to mean diagonal of training kernel.
 K=f@f.T
 penalty=np.trace(K)/len(t)
 J=np.eye(len(t))-C[t]@basefit
 A=np.linalg.solve(K+penalty*np.eye(len(t)),J)
 if genes_all:return f.T@A,keep,M
 return (M[v]@f.T)@A,keep.sum()
def maps(folds,genes=True,custom=None,reg=.1):
 sets=cols if custom is None else custom
 H={k:np.zeros((len(a),len(a))) for k in sets if genes or k!='arn'}
 off=[];ix=np.arange(len(a))
 for v in folds:
  t=np.setdiff1d(ix,v)
  for k in H:
   if k=='arn':continue
   X=trainx(x,sets[k],t)
   B=ridge(X,t,reg)
   H[k][np.ix_(v,t)]=X[v]@B
   if k=='tecnica' and genes:
    plus,n=mol(t,v,B)
    H['arn'][np.ix_(v,t)]=X[v]@B+plus
    off.append(int(n))
 for h in H.values():
  assert np.max(abs(h.diagonal()))==0 and np.max(abs(h.sum(axis=1)-1))<1e-7
 return H,off
def loo():return [np.array([j]) for j in range(len(a))]
def mse(y,v):return np.mean((y-v)**2,axis=0)
def effect(y,B,E):
 w0=mse(y,B@y);w1=mse(y,E@y)
 return 1-w1/w0
def permtest(y,cc,B,E,rng,N=4999):
 # Restricted-model residual permutation (approximate)
 R=resid(design(x,cc),y)
 perms=(y-R)[:,None]+np.array([rng.permutation(R) for i in range(N)]).T
 null=effect(perms,B,E);real=effect(y,B,E)
 return (1+np.sum(null>=real-1e-12))/(N+1),np.quantile(null,.95)
def withcv():
 rng=np.random.default_rng(20261212);H,off=maps(loo())
 print('genes',min(off),max(off),flush=True)
 scores=[];tests=[]
 ph=a[['id','adnc','casi','memoria']].copy()
 for target in ['casi','memoria']:
  y=a[target].to_numpy()
  ref=mse(y,(y.sum()-y)/(len(y)-1))
  for k,B in H.items():
   pred=B@y;ph[target+'_'+k]=pred
   scores.append(dict(modelo=k,resultado=target,rmse=np.sqrt(mse(y,pred)),mae=np.mean(np.abs(y-pred)),r2_vs_media=1-mse(y,pred)/ref,r=np.corrcoef(y,pred)[0,1]))
  row=[]
  for b,k in contrastes:
   pr,q=permtest(y,cols[b],H[b],H[k],rng)
   err0=(y-H[b]@y)**2;err1=(y-H[k]@y)**2
   pdrop=1-(err1.sum()-err1)/(err0.sum()-err0)
   row.append(dict(antes=b,despues=k,resultado=target,mejora=effect(y,H[b],H[k]),n_mejor=int(sum(err1<err0)),p_perm=pr,q95_nulo=q,gan_min=min(pdrop),gan_max=max(pdrop)))
  for v,q in zip(row,adjust([v['p_perm'] for v in row])):v['holm']=q
  tests+=row
 p=pd.DataFrame(tests);print(p.round(4).to_string(index=False),flush=True)
 write(p,'contrastes');write(ph,'predicciones');write(pd.DataFrame(scores),'precision')
 # repeat random 5-fold splits. Partition shared between models. Results are dependent.
 rep=[]
 for i in range(20):
  F,_=maps(np.array_split(rng.permutation(len(a)),5))
  for target in ['casi','memoria']:
   for b,k in contrastes:
    rep.append(dict(repeticion=i+1,resultado=target,antes=b,despues=k,mejora=effect(a[target].to_numpy(),F[b],F[k])))
 r=pd.DataFrame(rep);write(r,'pliegues')
 print(r.groupby(['resultado','despues']).mejora.agg(['min','median','max']).round(4).to_string(),flush=True)
 ix=np.arange(len(a))
 beta,keep,M=mol(ix,ix,ridge(trainx(x,m4,ix),ix),True)
 gene=e['genes'][keep]
 v=a.casi.to_numpy()
 W=beta@v
 # freeze Seattle model before evaluating external outcome associations
 coefs=pd.DataFrame(dict(gen=gene,peso=W))
 write(coefs,'pesos_fijos')
 np.savez_compressed(out/'modelo.npz',genes=gene,peso=W)
if __name__=='__main__':withcv()
