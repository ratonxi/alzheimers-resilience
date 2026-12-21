"""Maximum compatible three-way ordered subsequence. No inferred identity is retained."""
from tau73_cronologia import *
def eventcounts(v,t):
 tol=np.where(v<0,5.00001e-6,5.00001e-7)
 a=np.ceil(10.**(v-tol)*t);b=np.floor(10.**(v+tol)*t)
 assert np.array_equal(a,b)and np.min(a)>=1
 return a.astype(int)
def alignment(m):
 # Keep two axes free for skips while scanning the third. Checking the prefix maxima separately allows skips in all three.
 a,b,c=m.shape
 M=np.zeros((b+1,c+1),np.int32)
 for z in m:
  y=np.maximum(M[1:,1:],M[:-1,:-1]+z)
  M[1:,1:]=np.maximum.accumulate(np.maximum.accumulate(y,axis=0),axis=1)
 return int(M[-1,-1])
def slow_check(m):
 @lru_cache(None)
 def solve(i,j,k):
  if not min(i,j,k):return 0
  return max(solve(i-1,j,k),solve(i,j-1,k),solve(i,j,k-1),int(m[i-1,j-1,k-1])+solve(i-1,j-1,k-1))
 return solve(*m.shape)
def opportunities(v,x,y,deltas,eps=5.00001e-7):
 p=np.maximum(0,v-eps)[:,None,None]**2
 q=np.minimum(1,v+eps)[:,None,None]**2
 tot=x[None,:,None]+y[None,None,:]
 e=np.zeros((len(v),len(x),len(y)),bool)
 for k in deltas:
  N=tot-k
  e|=(N>0)&(np.ceil(N*p-1.e-10)<=np.floor(N*q+1.e-10))
 return e
def run():
 rng=np.random.default_rng(20261221)
 for j in range(80):
  m=rng.random(tuple(rng.integers(1,8,3)))<rng.uniform(.01,.9)
  assert slow_check(m)==alignment(m)
 d=freq(True);ts=verify_locomotion(clocks(run_dur(d)));bu=read_burst();r=[]
 for zone in ('sup','prof','ca1'):
  for step in (('WT','antes','tras')if zone!='prof'else ('WT','antes')):
   obs=bu[zone,step][0];rest=d['reposo','RS',zone,step];mov=d['mov','RS',zone,step]
   ids=[0,1,3,4,5]if zone=='sup'and step!='WT'else list(range(6))
   for j,va,xa,ya in zip(ids,obs,rest,mov,strict=True):
    s,t=next((x,y)for ix,x,y in ts[step]if ix==j)
    x=eventcounts(xa,s);y=eventcounts(ya,t)
    for rule in ([1],[2],[0],[0,1,2]):
     z=opportunities(va,x,y,rule)
     for g,sel in [('todas',np.ones(len(va),bool)),('positivas',va>0)]:
      q=z[sel];n=min(q.shape);u=np.arange(n);same=int(np.all(np.array(q.shape)==n))
      r.append(dict(area=zone,etapa=step,bloque=j+1,seg_restantes=600-s-t,descuento='o'.join(str(i)for i in rule),
       muestra=g,n_indice=len(q),n_reposo=len(x),n_mov=len(y),tope=n,orden_con_saltos=alignment(q),aceptan_una=q.any((1,2)).sum(),
       tamanos_iguales=same,mismo_lugar=int(q[u,u,u].sum())if same else 0,positivas_mismo_lugar=int((q[u,u,u]&(va[sel]>0)).sum())if same else 0))
 T=pd.DataFrame(r)
 out(T,'elli_compatibles')
 B=T.groupby(['area','etapa','descuento','muestra'],as_index=False)[['n_indice','n_reposo','n_mov','tope','orden_con_saltos','aceptan_una','tamanos_iguales','mismo_lugar','positivas_mismo_lugar']].sum()
 out(B,'elli_compatibles_total')
 print(B.query("descuento=='1'and muestra=='positivas'").to_string(index=False),flush=True)
 print(B.groupby(['descuento','muestra']).sum(numeric_only=True).to_string(index=True),flush=True)
if __name__=='__main__':run()
