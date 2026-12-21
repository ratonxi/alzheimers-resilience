from motores import *
def robust(z,X,K=9999):
 def norm(x):
  x=stats.rankdata(x,axis=0);x-=x.mean(0)
  return x/np.linalg.norm(x,axis=0)
 y=norm(z);xx=norm(X);t=y@xx
 ge=np.zeros(len(t));rng=np.random.default_rng(108658)
 for j in range(0,K,1024):
  idx=rng.random((min(K-j,1024),len(y))).argsort(axis=1)
  ge+=(np.abs(y[idx]@xx)>=np.abs(t)-1.e-10).sum(0)
 return t,(ge+1)/(K+1)
def go():
 a=tab('trayectoria_externa',A/'res');ws,ap=weights()
 t=a[(a.ajuste=='lesiones')&a.unico].set_index('gen')
 assert t.index.is_unique
 rows=[];joint=[];details=[];people=[]
 for setting,d in a.groupby('ajuste'):
  d=d[d.unico].set_index('gen')
  labs=['Banner','BLSA','meta']
  s=pd.DataFrame({lab:np.sign(d['beta_'+lab])*stats.norm.isf(d['p_'+lab]/2) for lab in labs},index=d.index)
  assert np.isfinite(s).all().all()
  for name,w in ws.items():
   idx=w.index.intersection(d.index)
   x=w.loc[idx].to_numpy()
   y=s.loc[idx].to_numpy()
   v,p=robust(x,y)
   for i,lab in enumerate(labs):
    rows.append(dict(ajuste=setting,perfil=name,cohorte=lab,n=len(idx),rho=v[i],p_gen=p[i],positivos=np.sum(x*y[:,i]>0)))
   if name not in MAIN or setting!='lesiones':continue
   for gen in idx:
    joint.append(dict(perfil=name,gen=gen,peso=w[gen],**s.loc[gen].to_dict(),proteina=d.loc[gen,'proteina']))
  for gene in list(MOT)+['MYH9','MYO5B','LAMB1','NADK2','LRP1','NRN1','VGF','NPTX2','DLG4']:
   if gene in d.index:
    people.append(dict(gen=gene,**d.loc[gene].to_dict()))
 t=pd.DataFrame(rows)
 save(t,'motor_trayectorias');save(joint,'motor_inventario_otros')
 u=pd.DataFrame(people)
 save(u,'motor_individuales')
 print(report(t[t.perfil.isin(MAIN)&t.ajuste.eq('lesiones')],'perfil cohorte n rho p_gen'))
 print(report(u[u.gen.isin(MOT)&u.ajuste.eq('lesiones')],'proteina beta_Banner p_Banner beta_BLSA p_BLSA beta_meta p_meta'))
if __name__=='__main__':go()
