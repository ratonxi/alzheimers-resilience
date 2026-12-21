from ca1_giro import *
import time,os
def agrupa(v,x):
 # Una variable a la vez. Primeras tres, tasa, variación y SNR. Conservar grupos finales de 5 a 10 neuronas.
 a=np.log1p(np.stack(x).T)
 s=np.nan_to_num(v['snr'],nan=np.nanmedian(v['snr']))
 q=np.column_stack([a.mean(1),s,a[:,2]-a[:,0],a[:,1]-.5*(a[:,0]+a[:,2]),v['area']])
 def split(I,k):
  if len(I)<11:return [I]
  j=I[np.argsort(q[I,k%q.shape[1]],kind='stable')]
  return split(j[:len(j)//2],k+1)+split(j[len(j)//2:],k+1)
 groups=split(np.arange(len(s)),0)
 group=np.zeros(len(s))
 for i,g in enumerate(groups):group[g]=i
 return group,np.argsort(np.argsort(group))
def feature(Y):
 # cross products by rotation using the 8x8 cross-tabulation
 n=Y.shape[1];m=Y.shape[0]
 Z=Y.reshape(m,n*n)
 W=np.zeros((n*n,n))
 for i in range(n):
  W[np.arange(n)*n+(np.arange(n)-i)%n,i]=1.
 return Z@W
def fastcur(z,x,y):
 n=z.sum(1)
 diag=feature(x[:,:,None]*y[:,None,:])
 v=feature((z@x)[:,:,None]*(z@y)[:,None,:])
 return 100*((z@diag)-v/n[:,None])/(n[:,None]-1)
def fastval(z,x):
 n=len(z)//2
 curves=[fastcur(z,x[i],x[j]) for i,j in [(0,1),(1,2),(0,2)]]
 shifts=[u.argmax(1) for u in curves]
 q=(shifts[0]+shifts[1])%x[0].shape[1]
 b=np.roll(curves[2],n,axis=0)
 raw=b[:,0].mean()
 f=b[np.arange(2*n),shifts[2]].mean()
 g=b[np.arange(2*n),q].mean()
 return np.array([raw,f,f-raw,g,g-raw,np.mean(q==shifts[2]),np.mean(curves[2].max(1)),
    np.mean(np.roll(curves[0],n,axis=0)[np.arange(2*n),shifts[0]]),np.mean(np.roll(curves[1],n,axis=0)[np.arange(2*n),shifts[1]])])
NAMES=['directo13','alineado13','ganancia13','alineadocomp','gananciacomp','trans','max_ajuste','alineado12','alineado23']
def run(i,td,nrep):
 a=triplet(td)
 z=particion(a[0]['n'],seed=15402+i).astype(float)
 ms=[make(v) for v in a]
 x,y=zip(*(coord(m) for m in ms))
 g,order=agrupa(a[0],y)
 obs=fastval(z,x)
 u=validacion(z.astype(bool),x)
 assert np.allclose(obs[[p for p in range(len(NAMES)) if p!=6]],[u[k] for k in NAMES if k!='max_ajuste'])
 rng=np.random.default_rng(85592+i)
 Z=np.empty((nrep,3,len(obs)))
 for j in range(nrep):
  yc=[coord(m,shift=int(rng.integers(int(.05*m['nt']),int(.95*m['nt']))))[0] for m in ms]
  Z[j,0]=fastval(z,yc)
  yc=[x[0]]+[b[np.argsort(g+rng.random(len(g)))[order]] for b in x[1:]]
  Z[j,1]=fastval(z,yc)
  yc=[x[0]]+[b[rng.permutation(len(g))] for b in x[1:]]
  Z[j,2]=fastval(z,yc)
 return obs,Z
def resu(obs,Z,animal):
 for j,ctrl in enumerate(['tiempo','tasa_snr','identi']):
  for i,key in enumerate(NAMES):
   v=Z[:,j,i];y=obs[i];n=len(v)
   pmas=(np.sum(v>=y-1e-12)+1)/(n+1)
   pmen=(np.sum(v<=y+1e-12)+1)/(n+1)
   yield dict(raton=animal,control=ctrl,valor=key,real=y,nrep=n,media=np.mean(v),std=np.std(v),li=np.quantile(v,.025),ls=np.quantile(v,.975),
              p_mas=pmas,p_menos=pmen,p=min(1.,2*min(pmas,pmen)))
def go(nrep=999):
 d=tabla();start=time.time()
 s=[];b=[];res=[]
 for i,(animal,td) in enumerate(d.groupby('raton')):
  p=CACHE/(f'nulorot_{i:02d}_{nrep}.npz')
  if not p.exists():
   x,y=run(i,td,nrep)
   tmp=p.with_suffix('.tmp.npz');np.savez(tmp,obs=x,sim=y);tmp.replace(p)
  with np.load(p) as data:x,y=data['obs'],data['sim']
  s.append(x);b.append(y)
  res.extend(resu(x,y,animal))
  print(i,'dur',round(time.time()-start,1),flush=True)
 u=pd.DataFrame(resu(np.mean(s,axis=0),np.mean(b,axis=0),'conjunto'))
 assert np.allclose(u.query("control=='tiempo' and valor=='alineado13'").real.iloc[0],tab('ca1_giros').alineado13.mean())
 j=u.valor.isin(['alineado13','ganancia13','alineadocomp','gananciacomp'])
 u.loc[j,'holm12']=holm(u.loc[j,'p'])
 save(res,'ca1_nulo_raton')
 save(u,'ca1_nulo')
 print(u[j].round(5).to_string(index=False))
if __name__=='__main__':go()
