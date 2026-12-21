"""Reproduce the scale of S2K and compute an illustrative distributional reference on that scale."""
from tau73_frecuencia import *
from scipy.special import roots_legendre
@lru_cache(None)
def rule(g):
 x,w=roots_legendre(g);u=(x+1)*.5
 return (u/(1-u))**2,w*.5/(u*u)/np.sqrt(np.pi)
def root_mean(n,p,g=96):
 # E[sqrt(Binomial(n,p)/n)]. Use integral of the Laplace transform for a half moment.
 x,w=rule(g)
 n,p=np.broadcast_arrays(n,p)
 assert np.min(n)>=1 and np.max(p)<1 and np.min(p)>=0
 r=-np.expm1(n[...,None]*np.log1p(p[...,None]*np.expm1(-x/n[...,None])))@w
 return r
def other():
 rows=[]
 for n in [30,200,600,3000,35000,83000]:
  z=np.arange(n+1)
  for p in [0,.0001,.001,.02,.1,.4,.7]:
   y=np.dot(stats.binom.pmf(z,n,p),np.sqrt(z/n))
   a=root_mean(n,p);b=root_mean(n,p,192)
   rows.append(dict(n=n,p=p,error_96=abs(a-y),error_192=abs(b-y)))
 t=pd.DataFrame(rows)
 print('Errores',t.error_96.max(),t.error_192.max(),flush=True)
 assert t.error_192.max()<2.e-8
 out(t,'elli_raiz_binomial')
def curves(d):
 v=[];changes=[];ref=[]
 for zone,key in [('sup','left'),('prof','middle'),('ca1','right')]:
  table=raw(F,'S2','S2K_'+key)[0].astype(float).to_numpy()
  h=table[:,0]/1000
  assert np.array_equal(table[:,0],np.arange(4,13))
  for j,stage in enumerate(('WT','antes')):
   actual=table[:,1+3*j]
   for state in ['reposo','mov']:
    knots=d[state,'RS',zone,stage]
    for rho in [0,.002,.005]:
     predicted=[];approx=[];index=[]
     for x in knots:
      r=10.**x
      n=np.rint(600*r)-1
      p=-np.expm1(-r[None,:]*np.maximum(0,(h[:,None]-rho))/(1-rho*r[None,:]))
      ag=root_mean(n,p,192);lo=root_mean(n,p,96)
      assert np.all(ag<=np.sqrt(p)+1.e-6)
      predicted.append(ag.mean(axis=1));approx.append(lo.mean(axis=1));index.append(p.mean(axis=1))
     mu,check,bi=[np.mean(y,axis=0)for y in [predicted,approx,index]]
     info=dict(area=zone,etapa=stage,estado=state,rho_ms=rho*1000)
     for k in range(len(h)):
      v.append(dict(**info,ms=int(table[k,0]),observado=actual[k],sd=table[k,2+3*j],n_listado=table[k,3+3*j],
          n_bloques=len(knots),esperado=mu[k],diferencia=actual[k]-mu[k],media_fisica=bi[k],error_cuadratura=abs(mu[k]-check[k])))
     for k in [0,2,4,8]:
      changes.append(dict(**info,ms=int(table[k,0]),observado_a_10=actual[k]/actual[6],esperado_a_10=mu[k]/mu[6],
                           delta=actual[k]-actual[6],delta_est=mu[k]-mu[6]))
 a=pd.DataFrame(v);out(a,'elli_forma_isi');out(changes,'elli_forma_relativa')
 for (zone,state,rho,t),x in a.groupby(['area','estado','rho_ms','ms']):
  b,c=[x[x.etapa==s].iloc[0]for s in ('antes','WT')]
  ref.append(dict(area=zone,estado=state,rho_ms=rho,ms=t,observado=b.observado-c.observado,estimado=b.esperado-c.esperado,
   diferencia=b.diferencia-c.diferencia))
 r=pd.DataFrame(ref);out(r,'elli_forma_cambio')
 print(a.query("rho_ms==2 and ms in (4,10)and area!='prof'")[['area','etapa','estado','ms','observado','esperado','diferencia']].round(5).to_string(index=False),flush=True)
 print(r.query("rho_ms==2 and ms==10").round(6).to_string(index=False))
if __name__=='__main__':other();curves(freq(True))
