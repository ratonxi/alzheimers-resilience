"""Mouse-level associations. CPFE precedes OF, which precludes prospective interpretation."""
from c74_pruebas import *
import math
def data(task,mode='principal',measure='d_inmovil',time='total'):
 s=private_read('enlaces')[['animal','tarea','sub']]
 b=private_read('cpfe_conducta').query("ventana==@time").merge(s,on=['animal','tarea'],validate='one_to_one')
 if task=='OF'and mode=='principal':
  y=private_read('pares')
  a=y[(y.seg==1)&(y.senal=='eventos')&(y.ajuste=='completa')&(y['transform']=='distancia')&(y.seleccion=='tres')&(y.distancia=='lejanos')]
  a=a.rename(columns=dict(r13='r',pares='ambos'))
 else:
  tag='principal' if mode=='otro'else mode
  a=private_read('replica_'+task).query("variante==@tag and seleccion=='todos'and estado=='completa'and senal=='counts'and par=='13'")
 a=a.copy().merge(s,on=['animal','tarea'],validate='one_to_one')
 u=private_read('sesiones').query("tarea==@task").groupby('animal',as_index=False)[['eventos','n','n_ec']].sum()
 v=private_read('medibles').query("tarea==@task and senal=='counts'").set_index('animal')
 u['frecuencia']=u.eventos/u['n']
 u['retenida']=u.animal.map(v.activa/v.union)
 a=a.merge(u[['animal','frecuencia','retenida']],on='animal',validate='one_to_one')
 m=a.merge(b[['sub','grupo','cond','sex','fecha',measure]],on=['sub','grupo','cond','sex'],suffixes=('_medida','_cpfe'),validate='one_to_one')
 if mode=='principal':assert len(m)==(19 if task=='OF'else 25)
 m['estrato']=m.grupo+'_'+m.cond
 m['lote']=m.estrato+'_'+m.fecha_cpfe.astype(str)
 m['resultado']=m[measure]
 return m[m.r.notna()&m.resultado.notna()].sort_values(['estrato','animal']).reset_index(drop=True)
def ranks(x,y,strata,extra=None):
 x=stats.rankdata(x);y=stats.rankdata(y)
 g=np.unique(strata,return_inverse=True)[1]
 q=np.eye(g.max()+1)[g]
 if extra is not None:q=np.column_stack([q,stats.rankdata(extra)])
 p=np.column_stack([x,y]);h=p-q@np.linalg.lstsq(q,p,rcond=None)[0]
 scale=np.linalg.norm(h,axis=0)
 return (h/np.where(scale>1.e-10,scale,np.nan)).T
def perms(x,y,g,seed=740815):
 m=[np.flatnonzero(g==z)for z in np.unique(g)]
 n=math.prod(math.factorial(len(z))for z in m);r=x@y
 if n<=500000:
  t=np.array([0.])
  for z in m:
   s=np.array([x[z]@y[list(k)]for k in itertools.permutations(z)])
   t=(t[:,None]+s[None,:]).ravel()
  assert len(t)==n and abs(t[0]-r)<1.e-9
  return len(t),float(np.mean(np.abs(t)>=abs(r)-1.e-12)),True
 B=99999
 rng=np.random.default_rng(seed)
 t=np.zeros(B)
 for z in m:
  k=rng.permuted(np.broadcast_to(z,(B,len(z))),axis=1)
  t+=y[k]@x[z]
 return B,(1+sum(np.abs(t)>=abs(r)-1.e-12))/(1+B),False
def test(t,control,full):
 a=t.r.to_numpy();b=t.resultado.to_numpy();n=len(a)
 v=t[control].to_numpy()if control in('ambos','frecuencia','retenida','edad')else None
 s=t['lote'if control=='fecha'else'estrato'].to_numpy()if control!='libre'else np.zeros(n,int)
 x,y=ranks(a,b,s,v)
 def one(ix):
  l,r=ranks(a[ix],b[ix],s[ix],v[ix] if v is not None else None)
  return l@r
 loo=[one(np.arange(n)!=i) for i in range(n)]
 r=x@y
 if control=='libre':assert np.isclose(r,stats.spearmanr(a,b).statistic)
 tag=dict(n=n,estratos=len(np.unique(s)),rho=r,sin_uno_min=min(loo),sin_uno_max=max(loo),
          gl=n-np.unique(s).size-int(v is not None)-1)
 if full and v is None:
  t,p,exact=perms(x,y,s);tag.update(pruebas=t,p=p,exacta=exact)
 return tag
def run():
 rows=[]
 for task in ('OF','CPFE'):
  alt=['otro','sin_recorte']if task=='OF'else['movil','larga']
  primary=('principal','d_inmovil','total')
  cells=[primary]+[(m,'d_inmovil','total')for m in alt]+[('principal','d_inmovil',w)for w in ('calcio','temprano')]
  cells+=[('principal',m,'total')for m in ['b_inmovil','a_inmovil','d_solo_validos','d_rapidez05']]
  for s in cells:
   d=data(task,*s)
   for k in ['libre','grupo']+(['fecha','ambos','frecuencia','retenida','edad']if s==primary else []):
    rows.append(dict(tarea=task,version=s[0],respuesta=s[1],ventana=s[2],control=k,primario=s==primary and k=='grupo',**test(d,k,k=='grupo'or s==primary)))
 a=pd.DataFrame(rows)
 assert a.primario.sum()==2
 a.loc[a.primario,'holm2']=holm(a.loc[a.primario,'p'])
 a.loc[a.p.notna(),'holm_todos']=holm(a.loc[a.p.notna(),'p'])
 out(a,'enlace_conducta')
 print(a.query("version=='principal'and ventana=='total'and respuesta=='d_inmovil'")[['tarea','control','n','rho','sin_uno_min','sin_uno_max','p','holm2']].round(5).to_string(index=False),flush=True)
if __name__=='__main__':run()
