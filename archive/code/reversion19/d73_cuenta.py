"""Cohortes de memoria. Actividad por imagen y por zona con controles temporales.
Las unidades de inferencia son personas. Pseudónimos y eventos permanecen en la caché local."""
from d73_rafagas_otra import delayed,delayed4,groups,key
from d73_base import *
def inspect_set(n):
 seen={};counts=[];stats0=[]
 for i,h,q in ids(n):
  v=trains(q);a=areas(q)
  for j,u in enumerate(v):
   seen.setdefault(key(u),[]).append(i)
   m=np.unique(u,return_counts=True)[1]
   counts.append(dict(datos=n,region=a[j]if a[j]in REG else 'otra',unidades=1,duplicados_todos=int(np.all(m==2)),duplicados_alguno=int(np.any(m>=2)),sobrantes=len(u)-len(m),desorden=quality(u)['desorden'],depurar=quality(u)['depurar']))
  if n=='000469':continue
  if n=='000004':
   d=delayed4(q);dur=q['stim_off_time'][d.vez]-d.salida
  else:
   d=delayed(n,q);t=clocks(q)
   dur=np.column_stack([t[k]for k in 'DEF'])[d.vez.to_numpy(),d.pos.to_numpy()-1]-d.salida
  stats0.append(dict(datos=n,sesiones=1,total=len(d),menos_1s=int((dur<1.).sum()),menos_08=int((dur<.8).sum()),menos_06=int((dur<.6).sum()),sin_error=int(d.acierto.nunique()==1)))
 return {i for lst in seen.values()if len(lst)>1 for i in lst},counts,stats0
def counts(u,t,start,end):
 return np.stack([np.diff(np.searchsorted(s,np.stack([t+start,t+end],axis=1)),axis=1).ravel()for s in u],axis=1)
def corr_per_trial(x,z):
 # Per observation, z is a group. Estimate all means and sample SDs using the other observations.
 m,k=x.shape
 if k<2:return np.full(m,np.nan)
 groups=np.unique(z,return_inverse=True)[1]
 n=np.bincount(groups)[groups,None]-1
 def others(y):
  g=np.zeros((groups.max()+1,k));np.add.at(g,groups,y)
  return g[groups]-y
 t=others(x);s=others(x*x)
 mean=t/np.maximum(n,1)
 sd=np.sqrt(np.maximum(0,(s-t*mean)/np.maximum(1,n-1)))
 r=(x-mean)/np.maximum(sd,1.)
 assert not np.isnan(r).any()
 g=r.sum(1,keepdims=True)
 val=np.sum(r*(g-r),axis=1)/(k*(k-1))
 val[n[:,0]<3]=np.nan
 return val
def groups_key(d):
 return (100*d.clase+10*d.carga+d.prueba).to_numpy(int)
def center_vector(x,keys):
 u=np.unique(keys,return_inverse=True)[1]
 return x-(np.bincount(u,x)/np.bincount(u))[u]
def compute(y,hit,stratum,timea,timeb,variant):
 ok=np.isfinite(y)
 if ok.sum()<3 or len(np.unique(hit[ok]))<2:return None
 g=stratum[ok]
 x=np.array(hit[ok],float);y=y[ok].astype(float)
 a,b=timea[ok],timeb[ok]
 if variant=='bloques':
  g=g*100+np.floor((a-a.min())/max(1.,a.max()-a.min()+1.e-6)*4).astype(int)
 def cent(x):return center_vector(x,g)
 z,v=cent(x),cent(y)
 if variant in ['linear','cuadrada','bloques']:
  cols=[]
  for t in (a,b):
   s=(t-t.mean())/max(t.std(),1.)
   cols.append(cent(s))
   if variant=='cuadrada':cols.append(cent(s*s))
  m=np.column_stack(cols)
  z=z-m@np.linalg.lstsq(m,z,rcond=None)[0]
 if z@z<=1.e-7:return None
 return z@v/(z@z)
def prepare(n,i,h,q,bad):
 d=delayed4(q)if n=='000004'else delayed(n,q)
 s=trains(q);a=areas(q)
 region={r:np.flatnonzero(a==r)for r in REG}
 vis=d.salida.to_numpy()
 post=d.posterior.to_numpy()
 assert np.isfinite(vis).all()and np.isfinite(post).all()and (post>vis).all()
 u=[np.sort(t)for t in s];ok=np.array([not quality(t)['depurar']for t in s])
 x=counts(u,vis,.2,1.);y=counts(u,vis,-.8,0.)
 strict=i not in bad and(n!='000004'or groups(n,q))
 hit=d.acierto.to_numpy();high=d.alta.to_numpy();g=groups_key(d)
 raw=[];exclude=[]
 choices=[('completa',np.ones(len(u),bool)),('limpias',ok)]
 if strict:choices.append(('estricta',ok))
 for st,mask in choices:
  regions={}
  for name,k in region.items():
   j=k[mask[k]]
   if len(j)==0:continue
   j=j[np.ptp(x[:,j],axis=0)>0]
   if len(j)==0:continue
   v=x[:,j].mean(1);w=y[:,j].mean(1)
   t=dict(vista=v,previa=w,cambio=v-w)
   if len(j)>1:
    p=corr_per_trial(x[:,j],g);b=corr_per_trial(y[:,j],g)
    t.update(sincronia=p,sincronia_pre=b,sincronia_cambio=p-b)
   regions[name]=t
  if len(regions)==2:
   h1,h2=map(regions.get,REG)
   regions['amygdala_menos_hipocampo']={k:h2[k]-h1[k]for k in sorted(h1.keys()&h2.keys())}
  for name,series in regions.items():
   for desc,v in series.items():
    for how in ['mismo','linear','cuadrada','bloques','alta']+(['una']if n=='001187'else []):
     ind=d.carga.to_numpy()==1 if how=='una'else np.ones(len(d),bool)
     b=compute(v[ind],high[ind] if how=='alta'else hit[ind],g[ind],vis[ind],post[ind],how)
     if b is None:continue
     raw.append(dict(datos=n,ses=i,per=h,region=name,grupo=st,tipo=desc,modelo=how,b=b,n=int(np.sum(ind&np.isfinite(v)))))
 return raw
def run():
 if "--solo_tabla" in sys.argv:return analyze(pd.read_parquet(C/"cuenta.parquet"))
 cells=[];trials=[];rows=[]
 for n in ['000004']+DATA:
  bad,x,y=inspect_set(n);cells+=x;trials+=y
  if n=='000469':continue
  for i,h,q in ids(n):rows+=prepare(n,i,h,q,bad)
  print(n,len(rows),flush=True)
 save(pd.DataFrame(cells).groupby(['datos','region']).sum().reset_index(),'relojes')
 save(pd.DataFrame(trials).groupby(['datos']).sum().reset_index(),'duracion')
 w=pd.DataFrame(rows)
 w.to_parquet(C/'cuenta.parquet',index=False)
 analyze(w)
def analyze(w):
 tests=[]
 cols=['datos','region','grupo','tipo','modelo']
 for key1,t in w.groupby(cols):
  m=t.groupby('per').b.mean()
  if len(m)<3:continue
  tests.append(dict(**dict(zip(cols,key1,strict=True)),**est(m.values),sesiones=len(t),estimulos=t.n.sum()))
 s=pd.DataFrame(tests)
 s['familia']=np.where(s.tipo.str.startswith('sincronia'),'covariacion','recuento')
 s['holm']=s.groupby(['datos','familia']).p.transform(adjust)
 s['holm_todo']=s.groupby('datos').p.transform(adjust)
 # Independent recalculation of earlier unit-specific fixed effects.
 prev=db('tasa_memoria').query("ventana=='completa' and categoria")
 comp=s.query("modelo=='mismo' and tipo=='vista' and grupo=='completa' and region!='amygdala_menos_hipocampo'").copy()
 comp.datos=comp.datos.astype(int)
 t=comp.merge(prev,on=['datos','region'],validate='1:1')
 assert len(t)==4 and np.max(np.abs(t.media_x-t.media_y))<1.e-10,t[['media_x','media_y']]
 save(s,'cuenta')
 print(s.query("modelo in ['mismo','linear'] and tipo in ['vista','cambio','previa'] and grupo in ['completa','estricta'] and (region=='amygdala' or region=='amygdala_menos_hipocampo')")[['datos','region','grupo','tipo','modelo','personas','media','li','ls','p','holm']].round(5).to_string(index=False))
if __name__=='__main__':run()
