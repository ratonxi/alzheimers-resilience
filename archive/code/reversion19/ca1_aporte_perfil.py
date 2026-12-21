from ca1_aporte_nulo import *
# Sensitivity after observing 499 random draws. No assumption of cell independence.
def run():
 rng=np.random.default_rng(20261221)
 d=tabla();ctrl=tab('ca1_aporte_control').query("grupo=='sin'").set_index('raton')
 total=np.zeros((100000,3));individual=[];assign=[];S=[];tic=time.time()
 Ns=9999
 for ii,(animal,td) in enumerate(d.groupby('raton')):
  a=triplet(td);s,r,rate=splitd(a[0])
  z=area(a[2]);z['X']=z['X'][:,s]
  H=[(design(z,t),[design(z,v) for v in subs]) for t,subs in parts(z)]
  offsets=np.arange(len(z['X']))
  w=timing(z,H,offsets)
  perms=np.array([np.arange(len(s))]+[rng.permutation(len(s)) for j in range(Ns)])
  v=np.vstack([labels(z,H,k) for k in np.array_split(perms,32)])
  assert np.allclose(v[0],w[0],atol=1.e-9) and np.allclose(w[0],ctrl.loc[animal,['grados','mse','cos']].to_numpy(float),atol=1.e-9)
  w2=w[np.r_[0,rng.integers(len(w),size=len(total)-1)]]
  total+=w2;S.append(w2);assign.append(v)
  for cat,m in [('tiempo',w),('identidad',v)]:
   for j,key in enumerate(['grados','mse','cos']):
    h=m[:,j]
    individual.append(dict(raton=animal,control=cat,medida=key,real=h[0],n=len(m),media=h.mean(),li=np.quantile(h,.025),ls=np.quantile(h,.975),
     percentil=np.mean(h<=h[0])*100))
  print(ii,round(time.time()-tic,2),flush=True)
 save(individual,'ca1_aporte_nulo_unidad')
 out=[]
 for k,(name,L) in enumerate([('tiempo',S),('identidad',assign)]):
  a=np.sum(L,axis=0)
  for j,key in enumerate(['grados','mse','cos']):
   def prob(z):
    return min(1.,2*min(np.mean(z<=z[0]+1.e-10),np.mean(z>=z[0]-1.e-10)))
   z=a[:,j]/len(L);q=z[0];b=z[1:]
   om=[prob((a[:,j]-s[:,j])/(len(L)-1)) for s in L]
   out.append(dict(hipotesis=name,medida=key,real=q,media=b.mean(),li=np.quantile(b,.025),ls=np.quantile(b,.975),p=prob(z),
     p_min_omite=min(om),p_max_omite=max(om),repeticiones=len(b),superior=sum(s[0,j]>np.mean(s[:,j]) for s in L)))
 f=pd.DataFrame(out)
 f['holm6']=holm(f.p)
 save(f,'ca1_aporte_ampliado')
 print(f.round(6).to_string(index=False))
if __name__=='__main__':run()
