"""Counts for predeclared 3-session comparisons, including diagnostics on dropout and low event rate."""
from c74_control import *
from scipy.special import gammaln
from scipy import stats
def counts(z,lo,hi):
 if hi is not None:assert z['t'][0]<=lo and z['t'][-1]>=hi
 v=z['t'][z['frame']]
 b=np.ones(len(v),bool)if hi is None else (lo<=v)&(v<hi)
 return np.bincount(z['com'][b],minlength=len(z['gid']))
def number(g,lo=5,hi=665):
 return np.stack([counts(z,lo,hi)for z in g],axis=1)
def masks(g):
 a=g[0];accepted=a['accepted'];measured=np.logical_and.reduce([x['has']for x in g])
 assert np.all(measured[accepted])
 q=a['ml_keep_probability'];other=(~accepted)&measured
 return dict(aceptadas=accepted,rechazadas=other,todas_medibles=measured,alta=(q>=.9)&accepted,
      borde_sup=(q>=.72)&(q<.8)&measured,borde_inf=(q>=.64)&(q<.72)&measured)
def trajectory(y):
 s=(y>0).astype(int)@np.array([4,2,1])
 h=np.bincount(s,minlength=8)
 assert h.sum()==len(y)
 return {'n'+bin(i+8)[3:]:int(x)for i,x in enumerate(h)}
def describe(y,tag='cero'):
 a,b,c=y.T
 if tag=='cero':pos=a>0;off=b==0;back=c>0
 elif tag=='cinco':pos=a>=5;off=b==0;back=c>=5
 elif tag=='dos':pos=a>=5;off=b<=2;back=c>=5
 elif tag=='quinto':pos=a>=5;off=5*b<=a;back=c>=5
 elif tag=='mitad':pos=a>=5;off=5*b<=a;back=2*c>=a
 elif tag=='diez':pos=a>=10;off=b==0;back=c>=10
 else:raise KeyError(tag)
 p=int(pos.sum());q=int(sum(pos&off));r=int(sum(pos&off&back))
 return dict(n=len(a),a=p,b=q,r=r,sin_volver=q-r,cero=q/p if p else np.nan,
       respuesta=r/p if p else np.nan,frac_entre_ceros=r/q if q else np.nan,inicio=sum(a),durante=sum(b),final=sum(c))
def comb_ratio(a,b,n):
 # choose(a,n)/choose(b,n) with n>0. a and b are scalar totals.
 assert 0<=a<=b and n.max()<=b
 f=lambda k:gammaln(k+1)
 x=np.where(n<=a,f(a)-f(np.maximum(a-n,0))-f(b)+f(b-n),-np.inf)
 return np.exp(x)
def expected(y,mode='igual'):
 y=y[y.sum(axis=1)>0];n=y.sum(axis=1);m=y.sum(axis=0);u=m.sum();cnt=(y[:,0]>0).sum()
 if not len(n)or cnt==0:return {}
 if mode=='fijo':
  def prob(pattern):return comb_ratio(m[pattern].sum(),u,n)
 else:
  z=np.ones_like(y)/3 if mode=='igual'else (m-y)/(u-n[:,None])
  assert np.allclose(z.sum(1),1)
  def prob(pattern):return z[:,pattern].sum(axis=1)**n
 a=1-prob([1,2])
 b=prob([0,2])-prob([2])
 r=b-prob([0])
 assert np.all(r>-1.e-8)
 return dict(esp_positivas=a.sum(),esp_con_cero=b.sum(),esp_respuestas=r.sum(),esp_razon=r.sum()/a.sum(),
             esp_fijo_den=r.sum()/cnt,esp_entre_ceros=r.sum()/b.sum()if b.sum()>0 else np.nan)
def mc(y,seed,steps=999):
 y=y[y.sum(axis=1)>0]
 n=y.sum(axis=1);m=y.sum(axis=0);u=m.sum();assert u<2**31
 a=np.repeat(np.arange(len(y),dtype=np.int32),n)
 answers=[]
 rng=np.random.default_rng(seed)
 for b in range(steps):
  rng.shuffle(a)
  c0=np.bincount(a[:m[0]],minlength=len(y))
  c1=np.bincount(a[m[0]:m[0]+m[1]],minlength=len(y))
  c2=n-c0-c1
  assert c2.min()>=0 and c2.sum()==m[2]
  answers.append([(c0>0).sum(),np.count_nonzero((c0>0)&(c1==0)&(c2>0))])
 x=np.asarray(answers);p=x[:,1]/x[:,0]
 o=describe(y)['respuesta'];lo,hi=np.quantile(p,[.025,.975])
 return dict(mc_esp=p.mean(),mc_min=lo,mc_max=hi,mc_var=p.var(ddof=1),
      mc_pmas=(1+sum(p>=o))/(steps+1),mc_pmenos=(1+sum(p<=o))/(steps+1),
      mc_cuenta=x[:,1].mean(),mc_error=x[:,1].std(ddof=1)/np.sqrt(steps))
def private(t,key):
 if not isinstance(t,pd.DataFrame):t=pd.DataFrame(t)
 root=C/'resumen';root.mkdir(parents=True,exist_ok=True)
 a=root/(key+'.parquet');b=a.with_suffix('.partial')
 t.to_parquet(b,index=False);b.replace(a)
def private_read(key):return pd.read_parquet(C/'resumen'/(key+'.parquet'))
def go():
 hist=[];sums=[];cond=[];exposure=[];segments=[]
 for meta,g,ix in groups():
  aa=masks(g);y=number(g)
  assert len(y)==len(g[0]['gid'])
  ini=np.logical_and.reduce([u['has']for u in g])
  assert np.all(ini[aa['aceptadas']])
  edges=[5,225,445,665]
  bins=[number(g,edges[i],edges[i+1])for i in range(3)]
  assert np.array_equal(sum(bins),y)
  a,l,b=aa['aceptadas'],aa['rechazadas'],aa['todas_medibles']
  ses=dict(principal=y,centro=number(g,185,485),completa=number(g,0,None))
  if all(u['t'][-1]>=705 for u in g):ses['larga']=number(g,5,705)
  for part,t in enumerate(bins,1):ses['parte'+str(part)]=t
  for key,mat in ses.items():
   for name,mask in aa.items():
    if not mask.sum():continue
    z=mat[mask]
    header=dict(**meta,ventana=key,muestra=name)
    r=trajectory(z)
    hist.append(dict(**header,**r))
    if key=='principal':
     for day in range(3):
      k=z[:,day]
      exposure.append(dict(**header,dia=day+1,n=len(k),media=k.mean(),mediana=np.median(k),p10=np.quantile(k,.1),p90=np.quantile(k,.9),frac_cero=np.mean(k==0),cinco=np.mean(k>=5)))
    for tag in ['cero','cinco','dos','quinto','mitad','diez']:
     h=describe(z,tag)
     if tag=='cero':assert h['r']==r['n101']and h['b']==r['n100']+r['n101']
     sums.append(dict(**header,regla=tag,**h))
    if name not in ('aceptadas','rechazadas','todas_medibles')or key!='principal':continue
    for how in ['igual','poblacion','fijo']:
     q=expected(z,how)
     if how=='fijo'and name=='aceptadas':
      q.update(mc(z,44019+meta['animal']))
      assert abs(q['mc_cuenta']-q['esp_respuestas'])<max(.04,q['mc_error']*6)
     obs=describe(z)['respuesta']
     if 'esp_razon'in q:
      cond.append(dict(**header,metodo=how,obs=obs,exceso=obs-q['esp_razon'],**q))
  print('Procesado',meta['animal']+1,flush=True)
 for key,r in [('patrones',hist),('respuestas',sums),('esperado',cond),('recuentos',exposure)]:private(r,key)
if __name__=='__main__':go()
