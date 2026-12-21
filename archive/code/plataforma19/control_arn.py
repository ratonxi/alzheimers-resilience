from prediccion import *
# Se calculan a la vez los operadores lineales de cada partición y cada lambda.
def operators(Z,K):
 H=Qproj(Z)
 d,V=np.linalg.eigh(H@K@H)
 B=H@V
 w=1/(1+np.maximum(0,d)[None,:]/grid[:,None])
 M=(B[None,:,:]*w[:,None,:])@B.T
 return M/np.diagonal(M,axis1=-2,axis2=-1)[:,:,None]
def test(Z,Y,K):
 ops=operators(Z,K)
 err=np.zeros((n,len(Y)))
 sel=np.zeros((n,len(Y)))
 for j in range(len(Z)):
  ix=np.arange(n)!=j
  inner=operators(Z[ix],K[ix][:,ix])
  sums=np.array([np.sum((Y[:,ix]@op.T)**2,axis=1) for op in inner])
  best=np.argmax(sums<=sums.min(axis=0)[None,:]+1.e-13*(n-1),axis=0)
  sel[j]=grid[best]
  err[j]=(Y@ops[:,j,:].T)[np.arange(len(Y)),best]
 return np.mean((ops[0]@Y.T)**2,axis=0),np.mean(err**2,axis=0)
import sys
N=99999 if '--ampliar' in sys.argv else 9999
rng=np.random.default_rng(20261219)
pi=np.array([rng.permutation(n) for _ in range(N)])
K=G@G.T/G.shape[1]
merged=[];sim=[]
for b,features in [('basico',base),('ampliado',base+['late','lewy','microinfartos','tauLog','pmi','ph','rin'])]:
 for add in [False,True]:
  Z=np.column_stack([np.ones(n),a[features+(['Sst'] if add else [])].to_numpy(float)])
  eps=Qproj(Z)@y
  Y=np.vstack([y,(y-eps)[None,:]+eps[pi]])
  basic,ml=np.concatenate([np.array(test(Z,part,K)) for part in np.array_split(Y,len(Y)//10000)],axis=1)
  exp=out[out.base==b].set_index('modelo')
  assert np.allclose(np.sqrt([basic[0],ml[0]]),exp.loc[['Sst','Sst_ARN'] if add else ['referencia','ARN_global'],'RMSE'],atol=1.e-10,rtol=1.e-10)
  delta=basic-ml
  pp=(1+(delta[1:]>=delta[0]-1.e-14).sum())/(N+1)
  merged.append([b,int(add),1-np.sqrt(ml[0]/basic[0]),delta[0],*np.quantile(delta[1:],[.025,.5,.975]),pp])
  sim.append(delta)
  print(merged[-1],flush=True)
f=pd.DataFrame(merged,columns=['base','Sst','reduccion_relativa_RMSE','delta_MSE','nulo025','mediana','nulo975','p_aumento'])
order=np.argsort(f.p_aumento.values)
f.loc[order,'holm']=np.minimum(1,np.maximum.accumulate((len(f)-np.arange(len(f)))*f.p_aumento.values[order]))
data=pd.DataFrame(np.array(sim).T,columns=['basico','basico_Sst','ampliado','ampliado_Sst'])
if N==99999:
 assert np.allclose(data.iloc[:10000],read(O/'nulo_arn_permutaciones.tsv'))
 save(f,'nulo_arn_extendido')
 save(data,'permutaciones_extendido')
else:
 save(f,'nulo_arn')
 save(data,'nulo_arn_permutaciones')
print(f.to_string(index=False))
