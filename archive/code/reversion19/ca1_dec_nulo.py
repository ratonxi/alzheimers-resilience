from ca1_dec import *
from ca1_nulo import agrupa
def binstat(p,y):
 # Obtiene correlación tras centrar en el tiempo.
 a=p-p.mean(0)
 b=y-y.mean(0)
 if b.ndim==2:b=b[:,None,:]
 return np.sum(a*b,axis=(0,2))/np.maximum(1e-14,np.sqrt(np.sum(a*a,axis=(0,2))*np.sum(b*b,axis=(0,2))))
def many(p,y,t):
 c=np.zeros_like(p)
 for i,j in fold(t):
  X=p[i]-p[i].mean(0);Y=y[i]-y[i].mean(0)
  x=X[:,:,0]+1j*X[:,:,1];u=Y[:,0]+1j*Y[:,1]
  z=x.conj().T@u
  rot=z/np.maximum(abs(z),1e-14)
  v=(p[j,:,0]+1j*p[j,:,1])*rot
  c[j]=np.stack([v.real,v.imag],axis=2)
 direct=binstat(p,y);cal=binstat(c,y)
 return np.column_stack([direct,cal,cal-direct])
def simultaneous(b,w,order):
 N,M=order.shape
 # w es la predicción de movimiento de las tasas según entrenamiento para cada instante de prueba; se resta antes de permutar.
 ans=w@b[order].transpose(1,0,2).reshape(M,2*N)
 return ans.reshape(len(w),N,2)
def control(tr,te,order,shift):
 q,y,z,b,e=fit(tr,te)
 main=many(q[:,None,:],y,te['t'])[0]
 a=np.arange(len(y))[:,None]
 sim1=many(q[(a-shift)%len(y)],y,te['t'])
 sim2=many(simultaneous(b,te['X']-e,order),y,te['t'])
 return main,sim1,sim2
def day_perms(te,order,rng):
 nrep=len(order)
 Y=np.zeros((len(te['t']),2))
 A=np.zeros((len(te['t']),nrep,2))
 B=np.zeros_like(A)
 op=np.zeros_like(Y)
 for i,j in fold(te['t']):
  h=pick(te,j)
  p,y,z,b,e=fit(pick(te,i),h)
  op[j]=p;Y[j]=y
  B[j]=simultaneous(b,h['X']-e,order)
  sh=rng.integers(len(y)//10,9*len(y)//10,nrep)
  A[j]=p[(np.arange(len(y))[:,None]-sh)%len(y)]
 return cr(op,Y),binstat(A,Y),binstat(B,Y)
def power(a,ii,row,rep=999):
 rng=np.random.default_rng(954150+ii)
 w=[area(v) for v in a]
 g,r=agrupa(a[0],[coord(make(v))[1] for v in a])
 rand=np.argsort(rng.random((rep,len(g)))+g,axis=1)[:,r]
 assert np.all(g[rand]==g)
 V=[];M={};scores=[]
 for i,j in [(0,2),(0,1),(1,2)]:
  key=10*(i+1)+(j+1)
  if j not in M:M[j]=day_perms(w[j],rand,rng)
  n=len(w[j]['t']);shift=rng.integers(1+n//20,n-n//20,rep)
  obs,t,per=control(w[i],w[j],rand,shift)
  u,y,pr=M[j]
  m=np.r_[obs,u,u-obs[1]]
  v=np.stack([np.c_[t,y,y-t[:,1]],np.c_[per,pr,pr-per[:,1]]])
  scores.append(v)
  V.append(m)
 return np.stack(V),np.stack(scores)
def test(nrep=999):
 t=tabla();start=time.time()
 keys=['directo','calibrado','gana','nuevo','ventaja']
 d=[];r=[];s=[]
 for ii,(animal,td) in enumerate(t.groupby('raton')):
  row=mkbase(td.iloc[0]);a=triplet(td)
  vv,jj=power(a,ii,row,nrep)
  r.append(vv);s.append(jj)
  print(ii,round(time.time()-start,1),flush=True)
 x=np.stack(r);z=np.stack(s)
 act=tab('ca1_lectura').query("modo=='inicial'")
 for k,p in enumerate([13,12,23]):
  assert np.allclose(x[:,k],act[act.par==p].sort_values('raton')[keys].to_numpy(),atol=1.e-10)
  for c,m in enumerate(['tiempo','tasa_snr']):
   for q,name in enumerate(keys):
    null=z[:,k,c,:,q].mean(0)
    obs=x[:,k,q].mean()
    pp=(np.sum(null>=obs-1.e-12)+1)/(len(null)+1)
    pm=(np.sum(null<=obs+1.e-12)+1)/(len(null)+1)
    d.append(dict(par=p,control=m,metrica=name,real=obs,media=null.mean(),li=np.quantile(null,.025),ls=np.quantile(null,.975),p_mas=pp,p_menos=pm,p=min(1.,2*min(pp,pm))))
 g=pd.DataFrame(d)
 g['holm30']=holm(g.p)
 g['repeticiones']=nrep
 save(g,'ca1_lectura_nulo' if nrep==999 else 'ca1_lectura_nulo_'+str(nrep))
 print(g[g.par==13].round(5).to_string(index=False))
if __name__=='__main__':
 for reps in [999,4999]:test(reps)
