from capas_memoria import *
from rosmap_sst import matrix
from regional_memoria import pull
arrows=['memoria','casi']
def features(t):
 X={k:np.log((t[k]+.5)/(t.I+1)) for k in INH}
 for a,b in itertools.combinations(INH,2):
  X[a+'/'+b]=np.log((t[a]+.5)/(t[b]+.5))
 d=pd.DataFrame(X)
 assert d.shape==(47,45) and np.isfinite(d.to_numpy()).all()
 return d
def features_actual():
 data=P.loc[ids,base+arrows]
 bank={k:features(z.loc[ids]) for k,z in sources().items()}
 return data,bank
def project(M):
 return np.eye(len(M))-M@np.linalg.pinv(M)
def norm(X):
 return X/np.linalg.norm(X,axis=0)
def setup(C,X):
 n,K=X.shape
 b=np.zeros((n,n));v=np.zeros((n,K,n));loss=np.zeros((n,K,n-1,n-1))
 for j in range(n):
  tr=np.flatnonzero(np.arange(n)!=j)
  F=C[tr];inv=np.linalg.pinv(F)
  H=np.eye(n-1)-F@inv
  T=X[tr];Z=H@T
  B=C[j]@inv
  w=X[j]-B@T
  d=np.sum(Z*Z,axis=0)
  assert d.min()>1.e-10
  b[j,tr]=B;v[j][:,tr]=B[None,:]+(w/d)[:,None]*Z.T
  R=H[None,:,:]-(Z.T[:,:,None]*Z.T[:,None,:])/d[:,None,None]
  denom=np.diagonal(R,axis1=1,axis2=2)
  assert denom.min()>1.e-7
  U=R/denom[:,:,None]
  loss[j]=U.transpose(0,2,1)@U
 return b,v,loss
def predict(y,c,x,model,B,seed):
 n=len(y);M=x.shape[1];rng=np.random.default_rng(seed)
 H=project(c);r=H@y
 perm=rng.permuted(np.tile(r[:,None],(1,B)),axis=0)
 Y=np.column_stack([y,(y-r)[:,None]+perm,y[:,None]+np.eye(n)])
 b,v,loss=model
 p0=b@Y;allp=v.reshape(n*M,n)@Y
 allp=allp.reshape(n,M,-1)
 index=np.arange(n)
 chosen=np.zeros((n,Y.shape[1]),int)
 for j in index:
  tr=index[index!=j]
  tar=Y[tr]
  err=np.einsum('mlk,lk->mk',(loss[j].reshape(-1,n-1)@tar).reshape(M,n-1,-1),tar)
  chosen[j]=err.argmin(axis=0)
 pred=np.take_along_axis(allp,chosen[:,None,:],axis=1)[:,0,:]
 assert np.allclose(pred[index,B+1+index],pred[:,0])
 assert np.allclose(allp[index,:,B+1+index],allp[:,:,0])
 assert np.allclose(p0[:,0],y-r/np.diag(H))
 err0=np.mean((p0-Y)**2,axis=0)[:B+1]
 pr=np.concatenate([allp,pred[:,None,:]],axis=1)
 err=np.mean((pr-Y[:,None,:])**2,axis=0)[:,:B+1]
 imp=100*(1-np.sqrt(err/err0))
 mx=imp[:M].max(axis=0)
 rows=[]
 for j in range(M+1):
  rows.append([n,(chosen[:,0]==j).sum() if j<M else n,np.sqrt(err0[0]),np.sqrt(err[j,0]),imp[j,0],(imp[j]>=imp[j,0]-1.e-8).mean(),(mx>=imp[j,0]-1.e-8).mean() if j<M else np.nan,(abs(pr[:,j,0]-y)<abs(p0[:,0]-y)).sum()])
 return rows
def diff_tests(t,bank,C):
 X1,X2=[bank[v].to_numpy() for v in ['ARN','ATAC']]
 H=project(C)
 Z1,Z2=norm(H@X1),norm(H@X2)
 Y=t[arrows].to_numpy();v=H@Y
 B=19999
 rng=np.random.default_rng(552)
 s=Z1-Z2
 z=norm(s);y=norm(v)
 obs=z.T@y
 statsx=[]
 for i in range(0,B,1000):
  perm=rng.permuted(np.tile(np.arange(len(Y)),(min(B-i,1000),1)),axis=1)
  q=H@v[perm].transpose(1,0,2).reshape(len(t),-1)
  statsx.append((z.T@norm(q)).reshape(len(z.T),-1,2))
 sim=np.concatenate([obs[:,None,:],*statsx],axis=1)
 maximum=abs(sim).max(axis=(0,2))
 vals=[]
 xp=np.column_stack([C,X1[:,list(bank['ARN'].columns).index('Sst/Lamp5')],X2[:,list(bank['ARN'].columns).index('Sst/Lamp5')],Y])
 draws=[]
 for i in range(25):
  W=xp[rng.integers(0,len(t),size=((400 if i<24 else 399),len(t)))]
  Gram=W.transpose(0,2,1)@W
  V=Gram[:,5:,5:]-Gram[:,5:,:5]@np.linalg.pinv(Gram[:,:5,:5])@Gram[:,:5,5:]
  sd=np.sqrt(np.diagonal(V,axis1=1,axis2=2))
  cor=V/(sd[:,:,None]*sd[:,None,:])
  draws.append(cor[:,0,2:]-cor[:,1,2:])
 allq=np.quantile(np.concatenate(draws),[.025,.975],axis=0)
 for j,k in enumerate(bank['ARN'].columns):
  for i,name in enumerate(arrows):
   r1=Z1[:,j]@y[:,i];r2=Z2[:,j]@y[:,i]
   assert np.isclose(r1-r2,np.linalg.norm(s[:,j])*obs[j,i])
   vals.append([k,name,len(t),r1,r2,r1-r2,*(allq[:,i] if k=='Sst/Lamp5' else [np.nan,np.nan]),obs[j,i],np.mean(abs(sim[j,:,i])>=abs(obs[j,i])-1.e-10),np.mean(maximum>=abs(obs[j,i])-1.e-10)])
 d=pd.DataFrame(vals,columns='variable dominio n r_ARN r_ATAC dif li ls r_contraste p pmax'.split())
 d['q']=stats.false_discovery_control(d.p.to_numpy())
 save(d,'lamp5_diferencia')
 print(d.nsmallest(5,'p').round(5).to_string(index=False),flush=True)
def main():
 t,a=features_actual();C=matrix(t,base)
 out=[]
 for label,g in a.items():
  X=g.to_numpy()
  M=setup(C,X)
  for y in arrows:
   rows=predict(t[y].to_numpy(),C,X,M,1999,127)
   for idx,k in enumerate(list(g.columns)+['elegida']):
    if k=='Sst/Lamp5':
     assert np.isclose(single(t,g[k],base,y)['mejora'],rows[idx][4])
    out.append([label,y,k,*rows[idx]])
 m=pd.DataFrame(out,columns='metodo dominio variable n veces rmse0 rmse mejora p pmax favorables'.split())
 sel=m.variable.eq('elegida');m.loc[sel,'p_holm']=holm(m.loc[sel,'p'].to_numpy())
 save(m,'lamp5_seleccion')
 print(m[sel|m.variable.eq('Sst/Lamp5')|(m.veces>14)].round(5).to_string(index=False))
 diff_tests(t,a,C)
if __name__=='__main__':main()
