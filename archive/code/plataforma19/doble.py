from control_ocultar import *
def without(mtx,target):
 n,p=mtx.shape
 assert p==17
 predicted=np.empty_like(target)
 for i in range(n):
  ix=np.arange(n)!=i
  ri=mtx[ix];m=ri.mean(axis=0);z=ri-m
  U,D,V=np.linalg.svd(z,full_matrices=False)
  w=D[None,:]**2/(D[None,:]**2+p*grid[:,None])
  fit=(U[None,:,:]*w[:,None,:])@U.T+1/len(ri)
  projs=(np.eye(len(ri))-fit)/(1-np.diagonal(fit,axis1=-2,axis2=-1)[:,:,None])
  W=1/len(ri)+((mtx[i]-m)@V.T)[None,:]*(D[None,:]/(D[None,:]**2+p*grid[:,None]))@U.T
  yy=np.ascontiguousarray(target[:,ix])
  l=np.stack([np.sum((yy@op.T)**2,axis=1) for op in projs],axis=1)
  best=l.argmin(axis=1)
  predicted[:,i]=(yy@W.T)[np.arange(len(yy)),best]
  if i in (0,15):
   la=grid[best[0]]
   bet=np.zeros(p) if np.isinf(la) else np.linalg.solve(z.T@z+p*la*np.eye(p),z.T@yy[0])
   assert abs(yy[0].mean()+(mtx[i]-m)@bet-predicted[0,i])<1e-8
 return predicted
reduced=np.zeros_like(allgain)
doub=np.zeros_like(Y)
for j,cl in enumerate(cols):
 rest=[k for k in cols if k!=cl]
 assert len(rest)==17 and not set(rest)&set(['N','I','E',cl])
 R17=np.log(u[rest].values+.5)
 R17-=R17.mean(axis=1,keepdims=True)
 assert np.allclose(R17.sum(axis=1),0)
 pred0=without(R17,b[:,:,j])
 doub[:,j]=pred0[0]
 reduced[:,j]=1-np.sqrt(((pred0-b[:,:,j])**2).mean(axis=1))/ref[j]
max54=np.maximum(globalmax,reduced[1:].max(axis=1))
df=combined.copy()
df['mae_sin_objetivo']=abs(expit(doub)-truth).mean(axis=0)*100
df['delta_sin_objetivo']=reduced[0]
for algo in ['lineal','cresta','sin_objetivo']:df['p54_'+algo]=(1+(max54[:,None]>=df['delta_'+algo].to_numpy()).sum(axis=0))/10000
save(df,'doble')
print(df.sort_values('delta_sin_objetivo',ascending=False).head(6).round(4).to_string(index=False))
print(df[df.tipo.isin(['Sst','Pvalb','Vip'])].round(4).to_string(index=False))
