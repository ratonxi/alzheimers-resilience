"""Balance recording duration and time spent in different states without using neuronal activity for the selection."""
from c74_bloques import *
from c74_espacio import ofseries
def states_sec(x,z):
 t=np.floor(x['t']-5).astype(int);n=np.bincount(t,minlength=660);assert min(n)>0
 avg=lambda q:np.bincount(t,weights=q,minlength=660)/n
 speed=np.digitize(avg(x['speed']),[2,5]);wall=(avg(x['r'])>=.8).astype(int)
 xy=np.array([avg(q)for q in x['xy'].T])
 ix=np.floor((xy+1)*2).astype(int).clip(0,3)
 T=np.arange(660)+5.5
 moving=np.zeros(len(T),int)
 for a,b in z.get('locomotion',[]):
  moving[(T>=a)&(T<b)]=1
 return dict(velocidad=speed,borde=speed*2+wall,celda=speed*16+ix[0]*4+ix[1],locomocion=moving)
def select(t,rng,B):
 kmax=int(t.max())+1
 totals=np.asarray([np.bincount(z,minlength=kmax)for z in t])
 take=np.min(totals,axis=0);n=take.sum()
 pick=[]
 for v in t:
  a=np.zeros((B,660),dtype=np.int8);w=np.zeros_like(a)
  for k,N in enumerate(take):
   if not N:continue
   ids=np.flatnonzero(v==k)
   idx=ids[np.argsort(rng.random((B,len(ids))),axis=1)[:,:N]]
   a[np.arange(B)[:,None],idx]=1
   assert np.all(a[:,ids].sum(1)==N)
  idx=np.argsort(rng.random((B,660)),axis=1)[:,:n]
  w[np.arange(B)[:,None],idx]=1
  assert np.all(a.sum(1)==n)and np.all(w.sum(1)==n)
  pick.append((a,w))
 return np.array(pick),int(n)
def describe0(w):
 a,b,c=w
 x=(a>0)
 den=x.sum(axis=1);off=(x&(b==0)).sum(axis=1);back=(x&(b==0)&(c>0)).sum(axis=1)
 strong=((a>=5)&(5*b<=a)&(c>=5)).sum(axis=1)
 enough=(a>=5).sum(axis=1)
 valid=den>0;v=enough>0
 if not valid.any():return {}
 frac=back[valid]/den[valid];second=strong[v]/enough[v]
 return dict(a=den.mean(),b=off.mean(),r=back.mean(),frac=frac.mean(),sd=frac.std(),minimo=frac.min(),
   maximo=frac.max(),frac_moderada=second.mean() if len(second)else np.nan)
def run_bal(B=199):
 rows=[]
 for meta,g,ix in groups():
  sel=g[0]['accepted']
  y=np.stack([seconds_y(z,sel)for z in g]).astype(float)
  u=[states_sec(ofseries(z),z)for z in g]
  rng=np.random.default_rng(meta['animal']+903710)
  for kind in sorted(u[0]):
   labels=np.array([v[kind]for v in u])
   idx,sec=select(labels,rng,B)
   q=dict(**meta,criterio=kind,reps=B,segundos=sec)
   if sec>0:
    results=[]
    for j in range(2):
     a=np.array([idx[d,j].astype(float)@y[d]for d in range(3)])
     results.append(describe0(a))
    alt,base=results
    q.update(alt)
    q.update({'azar_'+k:v for k,v in base.items()})
    for k in ('frac','frac_moderada','r'):
     q['dif_'+k]=alt[k]-base[k]
   rows.append(q)
  print(meta['animal']+1,flush=True)
 a=pd.DataFrame(rows);private(a,'movimiento')
 res=[]
 for label,cutoff in [('todos',0),('min180',180)]:
  z=present(a.query('segundos>=@cutoff'),['criterio'],['segundos','frac','azar_frac','dif_frac','frac_moderada','azar_frac_moderada','dif_frac_moderada'],['r','azar_r'],detail=True)
  z['soporte']=label;res.append(z)
 h=pd.concat(res,ignore_index=True);out(h,'movimiento')
 print(h.query("grupo=='todos'and medida in ('segundos','dif_frac','frac','azar_frac')and soporte=='todos'")[['criterio','medida','n_animales','suma_r','suma_azar_r','media','minimo','maximo','li','ls','p_signos']].round(5).to_string(index=False),flush=True)
if __name__=='__main__':run_bal()
