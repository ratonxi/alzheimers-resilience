"""Independent time-block checks of the positive, zero, positive pattern."""
from c74_pruebas import *
def seconds_y(z,sel):
 t=z['t'][z['frame']];keep=(t>=5)&(t<665)&sel[z['com']]
 loc=np.cumsum(sel)-1
 cc=loc[z['com'][keep]];ii=np.floor(t[keep]-5).astype(int);n=sel.sum()
 return np.bincount(ii*n+cc,minlength=660*n).reshape(660,n)
def none_all(y):
 return np.all(y==0,axis=(0,1))
def fixed_zero(n,m,u):
 # Probability that none of a cell's n events occupy the given m of u slots per block.
 # Defined as 1 in an empty block. Use log-factorials and multiply across blocks.
 x=u-m
 assert np.min(x)>=0 and n.max()<=u.max() and (n<=u[:,None]).all()
 f=lambda k:gammaln(k+1)
 lg=f(x[:,None])-f(np.maximum(x[:,None]-n,0))+f(u[:,None]-n)-f(u[:,None])
 lg[x[:,None]<n]=-np.inf;lg[n==0]=0
 assert lg.max()<1.e-7
 return np.exp(lg.sum(axis=0))
def estimates(y,t):
 day=y.sum(axis=1).T
 v=y.reshape(3,660//t,t,y.shape[2]).sum(2)
 hit=(v>0).sum(axis=0)
 p=np.prod((3-hit)/3,axis=0)
 q=np.prod(np.where(hit<2,(3-hit)*(2-hit)/6,0),axis=0)
 zero=none_all(v).astype(float)
 e=p-2*q+zero
 assert e.min()>-1.e-8 and e.max()<=1
 a=1-p
 yield 'permutar_bloques',dict(esp=a.sum(),casos=e.sum(),fraccion=e.sum()/a.sum())
 n=v.sum(0);m=v.sum(2);u=m.sum(0)
 b=fixed_zero(n,m[1],u);x=fixed_zero(n,m[0],u)
 c=fixed_zero(n,m[0]+m[1],u);d=fixed_zero(n,m[1]+m[2],u)
 e=b-c-d+zero
 assert e.min()>-1.e-7 and e.max()<1.00001
 a=1-x
 if t==660:
  assert abs(e.sum()-expected(day,'fijo')['esp_respuestas'])<2.e-6
  assert abs(p.sum()-(day==0).sum()/3)<1.e-6
 yield 'fijar_margenes',dict(esp=a.sum(),casos=e.sum(),fraccion=e.sum()/a.sum())
def mc_blocks(y,t,seed):
 v=y.reshape(3,660//t,t,y.shape[2]).sum(2)>0
 B=v.shape[1];m=v.shape[2]
 # Enumerate when 6^B is small. Otherwise permute whole day chunks for all recorded cells at once.
 p=np.array(list(itertools.permutations(range(3))),dtype=int)
 rng=np.random.default_rng(seed)
 if B<=4:u=np.array(list(itertools.product(range(6),repeat=B)))
 else:u=rng.integers(0,6,(1999,B))
 # Store words of activity. A bit is 1 iff the cell was detected at least once.
 packed=np.packbits(v,axis=2,bitorder='big')
 samples=[]
 for j in range(0,len(u),64):
  z=p[u[j:j+64]]
  hit=np.bitwise_or.reduce(packed[z,np.arange(B)[:,None]],axis=1)
  a=np.unpackbits(hit[:,0],axis=1,count=m).sum(axis=1)
  x=np.unpackbits(hit[:,0]&hit[:,2]&~hit[:,1],axis=1,count=m).sum(axis=1)
  samples.extend(zip(a,x,strict=True))
 a,e=np.array(samples).T
 return dict(repeticiones=len(a),exacto=B<=4,sim_casos=e.mean(),sim_error=e.std(ddof=1)/np.sqrt(len(e)),
          sim_frac=(e/a).mean(),sim_frac_sd=(e/a).std(ddof=1),sim_media=a.mean())
def calc():
 raw=[];order=[]
 for meta,g,ix in groups():
  for tag in ['aceptadas','rechazadas','alta']:
   sel=masks(g)[tag]
   if not sel.any():continue
   y=np.stack([seconds_y(z,sel)for z in g])
   day=y.sum(axis=1).T
   assert np.array_equal(day,number(g)[sel])
   h=describe(day)
   for t in (1,5,15,30,60,110,220,330,660):
    for method,s in estimates(y,t):
     if method=='permutar_bloques' and tag=='aceptadas'and t in (1,60,220,660):
      s.update(mc_blocks(y,t,79531+meta['animal']*31+t))
      assert abs(s['sim_casos']-s['casos'])<(1.e-7 if s['exacto']else max(.04,7*s['sim_error']))
     raw.append(dict(**meta,muestra=tag,duracion=t,control=method,n_inicio=h['a'],observado=h['r'],respuesta=h['respuesta'],
                 exceso=h['respuesta']-s['fraccion'],**s))
   a,b,c=day.T
   for cutoff in (1,5,10):
    eligible=(day>=cutoff).sum(1)==2
    n0,n1,n2=np.sum((day[eligible]==0),axis=0)
    order.append(dict(**meta,muestra=tag,corte=cutoff,n=len(day),primero=n0,medio=n1,fin=n2,
          primero_frac=n0/len(day),medio_frac=n1/len(day),fin_frac=n2/len(day),dif=(n1-.5*(n0+n2))/len(day)))
  print(meta['animal']+1,flush=True)
 a,b=pd.DataFrame(raw),pd.DataFrame(order)
 private(a,'bloques');private(b,'orden')
 h=present(a,['muestra','duracion','control'],['fraccion','exceso'],['n_inicio','observado','casos'],detail=True)
 j=present(b,['muestra','corte'],['primero_frac','medio_frac','fin_frac','dif'],['n','primero','medio','fin'],detail=True)
 mc=a[a.sim_casos.notna()].groupby('duracion',as_index=False).agg(esperados=('casos','sum'),simulados=('sim_casos','sum'),exacto=('exacto','min'),repeticiones=('repeticiones','min'),esperado=('fraccion','mean'),mc_fraccion=('sim_frac','mean'))
 out(h,'bloques');out(j,'orden');out(mc,'bloques_mc')
 print(h.query("muestra=='aceptadas'and medida=='exceso'and grupo=='todos'")[['duracion','control','suma_observado','suma_casos','media','li','ls','p_signos']].round(5).to_string(index=False),flush=True)
 print(j.query("muestra=='aceptadas'and medida=='dif'and grupo=='todos'")[['corte','suma_primero','suma_medio','suma_fin','media','p_signos']].round(5).to_string(index=False),flush=True)
if __name__=='__main__':calc()
