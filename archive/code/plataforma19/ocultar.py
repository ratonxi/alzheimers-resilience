from base import *
from scipy.special import expit
sp=totals(C)
cols=[k for k in sp if k not in ['N','I','E']]
assert len(cols)==18 and set(cols)==set(mtg)-{'N','I','E'}
n=len(sp);u=mtg.loc[sp.index]
X=np.column_stack([odds(u,k).values for k in cols])
Y=np.column_stack([odds(sp,k).values for k in cols])
truth=sp[cols].values/sp.N.values[:,None]
def mean(v):return (v.sum(axis=-2,keepdims=True)-v)/(n-1)
def rmse(e):return np.sqrt((e**2).mean(axis=-2))
def linear(x):
 b=(mean(x*Y)-mean(x)*mean(Y))/(mean(x**2)-mean(x)**2)
 return mean(Y)+b*(x-mean(x))
outmean=mean(Y)
outlin=linear(X)
for i in range(n):
 ix=np.arange(n)!=i
 for j in range(len(cols)):
  slope,inc=np.polyfit(X[ix,j],Y[ix,j],1)
  assert abs(outlin[i,j]-(slope*X[i,j]+inc))<1e-8
R=np.log(u[cols].values+.5)
R-=R.mean(axis=1,keepdims=True)
grid=np.r_[np.inf,10.**np.arange(4,-5,-1)]
outreg=np.zeros_like(Y)
for i in range(n):
 ix=np.arange(n)!=i
 ri=R[ix];yi=Y[ix]
 m=ri.mean(axis=0);z=ri-m
 U,D,V=np.linalg.svd(z,full_matrices=False)
 w=D[None,:]**2/(D[None,:]**2+len(cols)*grid[:,None])
 fit=(U[None,:,:]*w[:,None,:])@U.T+1/len(yi)
 err=(yi[None,:,:]-fit@yi)/(1-np.diagonal(fit,axis1=-2,axis2=-1)[:,:,None])
 best=np.argmin((err**2).mean(axis=1),axis=0)
 Vbeta=V.T@((D[None,:]/(D[None,:]**2+len(cols)*grid[best,None])).T*(U.T@yi))
 outreg[i]=yi.mean(axis=0)+(R[i]-m)@Vbeta
 if i==0:
  for j in [1,5,8,11,14,17]:
   beta=np.zeros(len(cols)) if best[j]==0 else np.linalg.solve(z.T@z+len(cols)*grid[best[j]]*np.eye(len(cols)),z.T@yi[:,j])
   assert abs(yi[:,j].mean()+(R[i]-m)@beta-outreg[i,j])<1e-9
ref=rmse(Y-outmean)
gain=1-rmse(Y-outlin)/ref
rng=np.random.default_rng(20261219)
idx=np.stack([rng.permutation(n) for _ in range(9999)])
null=np.concatenate([1-rmse(linear(X[b])-Y)/ref for b in np.array_split(idx,32)])
print(null.shape)
p0=(1+(null>=gain).sum(axis=0))/10000
pmax=(1+(null.max(axis=1)[:,None]>=gain).sum(axis=0))/10000
data=[]
for nm,ii in [('todos',np.ones(n,bool)),('elegibles',sp.index.isin(S))]:
 rec={}
 for algo,pred in [('media',outmean),('sin_calibrar',X),('lineal',outlin),('cresta',outreg)]:
  rec['rmse_'+algo]=rmse((Y-pred)[ii])
  rec['mae_pp_'+algo]=np.abs((truth-expit(pred))[ii]).mean(axis=0)*100
 for algo in ['lineal','cresta','sin_calibrar']:
  rec['reduccion_'+algo]=1-rec['rmse_'+algo]/rec['rmse_media']
 d=pd.DataFrame(rec)
 d['muestra']=nm;d['n']=ii.sum();d['tipo']=cols;d['mediana_espacial_pct']=100*np.median(truth[ii],axis=0)
 if nm=='todos':
  d['p_lineal']=p0;d['p_lineal_max18']=pmax
 data.append(d)
q=pd.concat(data).sort_values(['muestra','reduccion_lineal'],ascending=[False,False])
save(q,'ocultacion')
print(q[(q.muestra=='todos')|q.tipo.isin(['Sst','Pvalb','Vip'])][['tipo','n','reduccion_lineal','reduccion_cresta','mae_pp_media','mae_pp_lineal','p_lineal_max18']].round(4).to_string(index=False))
assert np.isfinite(outreg).all() and len(q)==36
print('n mejor lineal, multivariable, +que lineal', (data[0].reduccion_lineal>0).sum(),(data[0].reduccion_cresta>0).sum(), (data[0].reduccion_cresta>data[0].reduccion_lineal).sum())
