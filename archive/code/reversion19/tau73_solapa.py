"""Partial identification of measured burst-index changes. Unit labels not present in the repository."""
from tau73_elli import *
from scipy.optimize import linear_sum_assignment
def check_denom(frac,n,z):
 # Independent dynamic programming at integer precision of 6D/S7H, retaining a path only for a unique fit.
 f=[int(round(x*1.e6))for x in frac]
 assert np.max(abs(np.array(f)*1.e-6-frac))<1.e-10
 d={(0,0):(1,[])}
 for p in f:
  e={}
  for k in range(1,n+1):
   q=((1000000-p)*k+500000)//1000000
   if 2*abs(q*1000000-(1000000-p)*k)>k:continue
   for (v,w),(cnt,path)in d.items():
    if v+k>n or w+q>z:continue
    ix=(v+k,w+q)
    e[ix]=(cnt+e.get(ix,(0,[]))[0],path+[(k,q)])
  d=e
 m,y=d[n,z]
 assert m==1
 return np.array(y)
def summary_arrays(d,area,stage):
 v,f=d[(area,stage)]
 s=check_denom(f,len(v),sum(v==0))
 return v,s
def overlap(x,y,k):
 a=x[:,0]-x[:,1];b=y[:,0]-y[:,1];z=x[:,1];w=y[:,1]
 assert ((k>=0)&(k<=np.minimum(x[:,0],y[:,0]))).all()
 return np.stack([np.maximum(0,k-a-w),np.minimum(np.minimum(z,b),k),np.maximum(0,k-z-b),np.minimum(np.minimum(a,w),k)],axis=1)
def exact_coverage(x,y):
 # Enumerate how many of the k shared observations were positive on each occasion.
 q,z=x;r,w=y
 a=q-z;b=r-w;t=[]
 for k in range(min(q,r)+1):
  pa=np.arange(max(0,k-z),min(a,k)+1)[:,None]
  pb=np.arange(max(0,k-w),min(b,k)+1)[None,:]
  both_min=np.maximum(0,pa+pb-k);both_max=np.minimum(pa,pb)
  lo,hi=(pb-both_max).min(),(pb-both_min).max()
  revlo,revhi=(pa-both_max).min(),(pa-both_min).max()
  pred=overlap(x[None,:],y[None,:],np.array([k]))[0]
  assert np.array_equal(pred,[lo,hi,revlo,revhi])
  t.append([k,lo,hi,revlo,revhi])
 return np.array(t)
def pairs(a,b,check=False):
 maximum=np.minimum(a[:,0],b[:,0])
 p=a[:,0]-a[:,1];q=b[:,0]-b[:,1]
 z=a[:,1];w=b[:,1]
 lim=np.minimum(p+w,maximum)
 lim2=np.minimum(z+q,maximum)
 nomove=np.minimum(p,q)+np.minimum(z,w)
 assert (nomove==np.minimum(lim,lim2)).all()
 steps=overlap(a,b,maximum)
 if check:
  for i,(l,r)in enumerate(zip(a,b,strict=True)):
   u=exact_coverage(l,r)
   assert np.array_equal(u[-1,1:],steps[i])
   assert u[u[:,1]==0,0].max()==lim[i]and u[(u[:,1]+u[:,3])==0,0].max()==nomove[i]
 return dict(n0=sum(a[:,0]),n1=sum(b[:,0]),positivas0=sum(p),positivas1=sum(q),
        max_comunes=sum(maximum),min_altas=sum(b[:,0]-maximum),min_bajas=sum(a[:,0]-maximum),
        max_sin_ganancia=sum(lim),max_sin_cambio=sum(nomove),
        min_altas_sin_ganancia=sum(b[:,0]-lim),min_bajas_sin_ganancia=sum(a[:,0]-lim),
        margen_perdida_permitida=sum(maximum-lim),
        suben_obligadas=sum(steps[:,0]),suben_posibles=sum(steps[:,1]),bajan_obligadas=sum(steps[:,2]),bajan_posibles=sum(steps[:,3]),
        ratones_suben_obligados=sum(steps[:,0]>0),ratones_bajan_obligados=sum(steps[:,2]>0))
def identify(groups0):
 t=[];intervals=[];counts=[];limits=[];changes=[];options=[];thresholds=[]
 for area in ('sup','ca1'):
  v,x=summary_arrays(groups0,area,'antes')
  u,y=summary_arrays(groups0,area,'tras')
  z=pairs(x,y,True);t.append(dict(area=area,orden='publicado',**z))
  b=pd.DataFrame([pairs(x,y[list(ix)])for ix in itertools.permutations(range(len(x)))])
  t.append(dict(area=area,orden='min',**b.min().to_dict()))
  t.append(dict(area=area,orden='max',**b.max().to_dict()))
  for j in range(len(x)):
   rr=pairs(x[j:j+1],y[j:j+1])
   counts.append(dict(area=area,fila_anonima=j+1,**rr))
  for k in range(z['max_comunes']+1):
   step=dict(area=area,comunes=k,proporcion=k/z['max_comunes'],min_ganancias=max(0,k-z['max_sin_ganancia']),
             max_ganancias=min(k,z['suben_posibles']),min_cambios=max(0,k-z['max_sin_cambio']))
   intervals.append(step)
  yy={}
  for name,vec,den in [('antes',v,x),('tras',u,y)]:
   for which in ['todas','positivas']:
    ww=den[:,0] if which=='todas'else den[:,0]-den[:,1]
    obs=den[:,0]-den[:,1]
    values=np.sort(vec[vec>0])
    weights=np.repeat(1/ww,obs)/len(ww)
    assert len(weights)==len(values)
    lower=values@np.sort(weights)[::-1]
    upper=values@np.sort(weights)
    # Independent assignment optimization over all positive positions.
    cost=weights[:,None]*values[None,:]
    for maximize,answer in [(True,upper),(False,lower)]:
     row,col=linear_sum_assignment(cost,maximize=maximize)
     assert np.isclose(answer,cost[row,col].sum(),rtol=0,atol=1.e-12)
    means=[];arrays=[]
    for p in possible_orders(vec,den):
     idx=list(p)
     mice=np.split(vec,den[idx,0].cumsum()[:-1])
     assert all(int(np.sum(r==0))==int(den[j,1]) for j,r in zip(idx,mice,strict=True))
     vv=np.array([r.sum()/ww[j]for r,j in zip(mice,idx,strict=True)])[np.argsort(idx)]
     means.append(vv.mean());arrays.append(vv)
    yy[name,which]=(lower,upper,np.array(arrays))
    limits.append(dict(area=area,etapa=name,unidades=which,minimo=lower,maximo=upper,
             n_secuencias=len(means),bloques_minimo=min(means),bloques_maximo=max(means)))
  for which in ['todas','positivas']:
   lo,hi,r=yy['antes',which];ll,hh,q=yy['tras',which]
   dif=(q[:,None]-r[None,:,:]).reshape(-1,len(x))
   changes.append(dict(area=area,unidades=which,min_delta=ll-hi,max_delta=hh-lo,contiguos_min=dif.mean(axis=1).min(),
                 contiguos_max=dif.mean(axis=1).max(),min_mejoran=(dif>0).sum(axis=1).min(),max_mejoran=(dif>0).sum(axis=1).max(),n=len(dif)))
   p=v[v>0]if which=='positivas'else v
   b=u[u>0]if which=='positivas'else u
   h=np.sort(p)[-len(b):]
   assert len(p)>=len(b)
   options.append(dict(area=area,unidades=which,n0=len(p),n1=len(b),m0=p.mean(),m1=b.mean(),mejor_recorte=h.mean(),
         diferencia=b.mean()-h.mean(),cubre_cambio=(h.mean()-p.mean())/(b.mean()-p.mean())))
  for v0 in [0,.025,.05,.1,.15,.2,.3,.4,.5]:
   # More extreme than only comparing means. How many post values cannot fit below
   # the intact pre distribution at the stated threshold, even if rows can be dropped?
   thresholds.append(dict(area=area,umbral=v0,pre=sum(v>v0),post=sum(u>v0),exceso=sum(u>v0)-sum(v>v0)))
  grid=np.unique(np.r_[0,v,u])
  delta=np.array([sum(u>l)-sum(v>l)for l in grid])
  thresholds.append(dict(area=area,umbral='maximo',pre=np.nan,post=np.nan,exceso=max(delta)))
 for name,tab in [('solapa',t),('limites_solapa',intervals),('solapa_filas',counts),('limites',limits),('posibles',changes),('recorte',options),('colas',thresholds)]:
  out(tab,'elli_'+name)
 for d in (t,changes,options):print(pd.DataFrame(d).round(5).to_string(index=False),flush=True)
if __name__=='__main__':identify(groups())
