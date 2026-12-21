"""Animal is the unit of analysis. All contrasts descriptive. Exact enumeration assumes exchangeability."""
from c74_secuencia import *
import itertools
from math import comb
from functools import lru_cache
def holm(p):
 x=np.asarray(p,dtype=float);x=np.where(np.isfinite(x),x,1.)
 i=np.argsort(x)
 return np.minimum(1,np.maximum.accumulate(x[i]*np.arange(len(x),0,-1))[np.argsort(i)])
@lru_cache(None)
def exchange(n,k):
 a=np.zeros((comb(n,k),n))
 for i,x in enumerate(itertools.combinations(range(n),k)):a[i,list(x)]=1
 return a/k-(1-a)/(n-k)
@lru_cache(None)
def rev(n,seed=170714,B=9999):
 return np.random.default_rng(seed).integers(0,n,(B,n),dtype=np.int16)
def orders(v):
 x=np.asarray(v);x=x[x!=0];n=len(x)
 if not n:return 1.
 if n>22:
  if n>40:raise ValueError(n)
  cut=abs(x.sum())-1.e-12
  if cut<=0:return 1.
  def sums(t):
   z=np.asarray([0.])
   for v in t:z=np.r_[z-v,z+v]
   return z
  a=sums(x[:n//2]);b=np.sort(sums(x[n//2:]))
  outside=np.searchsorted(b,-cut-a,'right')+len(b)-np.searchsorted(b,cut-a,'left')
  return float(outside.sum()/2**n)
 z=np.asarray([0.])
 for k in x:z=np.r_[z-k,z+k]
 return float(np.mean(abs(z)>=abs(x.sum())-1.e-12))
def fit(a,detail=True):
 x=np.asarray(a,dtype=float);x=x[np.isfinite(x)];n=len(x)
 d=dict(n_animales=n)
 if not n:return d
 m=x.mean();d.update(media=m,mediana=np.median(x),positivos=int(sum(x>0)),negativos=int(sum(x<0)),minimo=x.min(),maximo=x.max())
 if n>1:
  u=(x.sum()-x)/(n-1)
  d.update(sin_uno_min=u.min(),sin_uno_max=u.max(),sd=x.std(ddof=1))
  if detail:
   r=x[rev(n)].mean(1)
   d.update(li=np.quantile(r,.025),ls=np.quantile(r,.975),p_signos=orders(x))
 return d
def inference(cells):
 # Each tuple is (sign,values). The four-group reference tests exchangeability within genotype under no condition effect.
 parts=[np.asarray(z,float)for _,z in cells];weights=np.array([i for i,_ in cells])
 assert len(cells)in (2,4) and sum(weights)==0
 lens=np.array([len(z)for z in parts]);base=dict(tamanos=','.join(str(z)for z in lens),pruebas=0)
 if min(lens)==0:return base
 means=np.array([z.mean()for z in parts]);value=weights@means
 base.update(cambio=value)
 if np.min(lens)<2:return base
 loo=[];se=0;ss=0;sd=[]
 obs=np.zeros(9999);signs=[]
 for j,(s,a)in enumerate(cells):
  n=len(a)
  loo.extend(value+s*(a.mean()-a)/(n-1))
  c=a.var(ddof=1)/n;se+=c;ss+=c*c/(n-1)
  sd.append(a.var(ddof=1)/(n-1))
  obs+=s*a[rev(n,184615+j)].mean(1)
  signs.append((a-a.mean())*s/(n-1))
 dx=[]
 for i in range(0,len(cells),2):
  a,b=parts[i:i+2]
  assert weights[i]==-weights[i+1]
  mat=exchange(len(a)+len(b),len(a))
  dx.append(weights[i]*(mat@np.r_[a,b]))
 ref=dx[0]if len(dx)==1 else (dx[0][:,None]+dx[1][None,:]).ravel()
 assert abs(value-ref[0])<1.e-9
 p=np.mean(abs(ref)>=abs(value)-1.e-12)
 ci=stats.t.ppf(.975,se*se/ss)*np.sqrt(se)if ss>0 else np.nan
 pv=stats.t.sf(abs(value/np.sqrt(se)),se*se/ss)*2 if ss>0 else np.nan
 base.update(li_boot=np.quantile(obs,.025),ls_boot=np.quantile(obs,.975),li_welch=value-ci,ls_welch=value+ci,p_welch=pv,
  sin_uno_min=min(loo),sin_uno_max=max(loo),pruebas=len(ref),p_intercambio=p,ee_hc3=np.sqrt(sum(sd)))
 return base
def group_arrays(t,k):
 return {(g,c):z[k].dropna().to_numpy()for (g,c),z in t.groupby(['grupo','cond'])}
def contrast(t,k):
 assert not t.animal.duplicated().any()
 q=group_arrays(t,k)
 a,b,c,d=[q.get(key,np.empty(0)) for key in [('FAD','sal'),('WT','sal'),('FAD','MK'),('WT','MK')]]
 return [dict(comparacion=name,**inference(seq))for name,seq in [('FAD_WT_sal',[(1,a),(-1,b)]),
      ('MK_sal_FAD',[(1,c),(-1,a)]),('interaccion',[(1,c),(-1,a),(-1,d),(1,b)])]]
def present(t,cols,names,keys=(),whole=True,detail=False):
 r=[]
 for iv,x in t.groupby(cols,sort=True,dropna=False):
  if not isinstance(iv,tuple):iv=(iv,)
  tag=dict(zip(cols,iv,strict=True))
  u=([(('todos','todos'),x)]if whole else [])+list(x.groupby(['grupo','cond']))
  for (g,c),z in u:
   assert not z.animal.duplicated().any(),(list(cols),tag,g,c)
   info=dict(**tag,grupo=g,cond=c,ratones=len(z),**{'suma_'+j:z[j].sum()for j in keys})
   for k in names:r.append(dict(**info,medida=k,**fit(z[k],detail)))
 return pd.DataFrame(r)
def run():
 a=private_read('respuestas');b=private_read('prediccion');h=private_read('patrones')
 aa=a.query("ventana=='principal'and muestra=='aceptadas'and regla=='cero'")
 bb=b.query("malla=='6'and seleccion=='cero'and par=='13'")
 assert len(aa)==len(bb)==21
 assert np.array_equal(aa.sort_values('animal').r,bb.sort_values('animal').n)
 r=[]
 for src,k,t in [('secuencia','respuesta',aa),('espacio','ventaja',bb)]:
  r.extend(dict(variable=src,**v)for v in contrast(t,k))
 res=pd.DataFrame(r);res['holm_6']=holm(res.p_intercambio);res['holm_welch']=holm(res.p_welch)
 out(res,'principales')
 print(res[['variable','comparacion','tamanos','cambio','li_welch','ls_welch','sin_uno_min','sin_uno_max','p_intercambio','holm_6']].round(5).to_string(index=False),flush=True)
 x=private_read('esperado');e=x.query("muestra=='aceptadas' and metodo=='fijo'").copy()
 q=aa.set_index('animal');e=e.set_index('animal')
 assert q.index.equals(e.index)
 t=pd.concat([q,e[['esp_respuestas','mc_esp','mc_cuenta','esp_razon','exceso']]],axis=1).reset_index()
 t['obs_mc']=t['respuesta']-t['mc_esp']
 z=present(t,['regla'],['respuesta','cero','frac_entre_ceros','esp_razon','mc_esp','exceso','obs_mc'],['n','a','b','r','esp_respuestas','mc_cuenta'],detail=True)
 out(z,'pasos')
 print(z.query("grupo=='todos'")[['medida','n_animales','suma_r','suma_esp_respuestas','media','li','ls','mediana','positivos','negativos','p_signos']].round(6).to_string(index=False),flush=True)
 grouped=present(bb,['seleccion'],['propio','otros','giro','ventaja','orientacion'],['n'],detail=True)
 print(grouped.query("grupo=='todos'")[['medida','n_animales','media','li','ls','mediana','positivos','negativos','p_signos']].round(5).to_string(index=False))
 out(grouped,'espacio_cero')
 hp=h.groupby(['ventana','muestra','grupo','cond'],as_index=False)[[k for k in h if k.startswith('n')]].sum()
 out(hp,'patrones')
 out(present(a,['ventana','muestra','regla'],['respuesta','cero','frac_entre_ceros'],['n','a','b','r','sin_volver']),'respuestas')
 out(present(x,['muestra','metodo'],['obs','esp_razon','exceso'],['esp_respuestas']),'prevision')
 for prefix,columns,measure,counts0 in [
    ('prediccion',['malla','par','seleccion'],['propio','otros','giro','ventaja','orientacion'],['n']),
    ('ganancia',['malla','delta','seleccion'],['propio','otros','giro','ventaja','orientacion'],['n']),
    ('mismo_dia',['dia','seleccion'],['propio','otros','giro','ventaja','orientacion'],['n']),
    ('arena',['dia'],['exterior','extremo','pared','rapido','lento','velocidad','radio'],[]),
    ('recuentos',['dia','muestra'],['media','mediana','p10','p90','frac_cero','cinco'],['n'])]:
  vals=private_read(prefix)
  out(present(vals,columns,measure,counts0),prefix)
if __name__=='__main__':run()
