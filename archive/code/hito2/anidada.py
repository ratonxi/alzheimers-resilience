from datos import *
# All transformations here are fixed per person, except for scaling, which is trained anew below.
keys=['N','neu_HIP','neu_MTG','neu_DFC','neu_STG','area_MTG','tam','nuc','V','vol_MTG','vol_STG','vol_CTX','vol_ERC','vol_V1','vol_WM']
def nested(pop=pop,keys=keys,full=full,tag=''):
 u=pop[full+keys].to_numpy(float)
 n=len(u);p=len(full);targs=['casi','memoria']
 y=pop[targs].to_numpy();assert np.isfinite(u).all()
 outer=np.stack([matrix(pop,full+[k]) for k in keys]);base=matrix(pop,full)
 # Each entry gives the prediction of j after excluding i and j, fitted on the other 62.
 pred=np.full((n,n,len(keys),2),np.nan);ix=np.arange(n)
 for i,j in itertools.combinations(ix,2):
  t=ix[(ix!=i)&(ix!=j)]
  X=std(u,t)
  co=np.column_stack([np.ones(n),X[:,:p]])
  r=X[:,p:]
  Z=co[t];G=r[t];alpha=.1*len(t)
  pen=alpha*np.eye(Z.shape[1]);pen[0,0]=0
  C=np.linalg.solve(Z.T@Z+pen,Z.T)
  beta=C@y[t];u1=C@G
  # Schur complement for an extra variable in ridge with an unpenalized intercept
  D=(G*(G-Z@u1)).sum(0)+alpha
  gamma=(G.T@(y[t]-Z@beta))/D[:,None]
  for a1,b1 in [(i,j),(j,i)]:
   pred[a1,b1]=co[b1]@beta+(r[b1]-co[b1]@u1)[:,None]*gamma
 # Direct independent check of one inner training split.
 train=np.arange(2,n)
 for k in keys[:3]:
  z0=np.column_stack([np.ones(n),std(pop[full+[k]].to_numpy(),train)])
  T=z0[train];A=.1*len(train)*np.eye(T.shape[1]);A[0,0]=0
  assert np.allclose(z0[1]@np.linalg.solve(T.T@T+A,T.T@y[train]),pred[0,1,keys.index(k)],atol=1e-8)
 assert np.isnan(pred).sum()==n*len(keys)*2
 errs=np.nanmean((pred-y[None,:,None,:])**2,axis=1)
 best=np.argmin(errs,axis=1)
 records=[];rows=[]
 for j,tgt in enumerate(targs):
  sel=best[:,j]
  v=y[:,j];estimate=base@v
  test=np.array([(outer[k,i]@v) for i,k in enumerate(sel)])
  assert np.allclose(outer[sel,ix,ix],0)
  counts=pd.Series([keys[k] for k in sel]).value_counts()
  ref=((v-estimate)**2).mean()
  imp=1-((v-test)**2).mean()/ref
  fixed=1-np.mean((outer@v-v[None,:])**2,axis=1)/ref
  print(tgt,'selección',counts.to_dict(),'ingenua',fixed.max(),'anidada',imp,flush=True)
  rows.append(dict(resultado=tgt,seleccion=keys[np.argmax(fixed)],aparente=fixed.max(),anidada=imp,mas_elegida=counts.index[0],veces=int(counts.iloc[0]),n_mejor=sum(abs(test-v)<abs(estimate-v))))
  for i in ix:records.append(dict(id=pop.id.iloc[i],resultado=tgt,elegida=keys[sel[i]],real=v[i],base=estimate[i],anidada=test[i]))
 write(pd.DataFrame(rows),'anidada'+tag);write(pd.DataFrame(records),'seleccion'+tag)
if __name__=='__main__':
 nested()
 nested(a,qcols,core+other,'_regiones')
