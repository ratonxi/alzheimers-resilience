from d73_verificar_otra import *
from d73_solapa import design
def timeline():
 d=defaultdict(list);a={};events=Counter();branch=[];pairs=Counter()
 for i,h,q in ids('000004'):
  l,r,use,match,truth,items,cat=core(q)
  t=q['stim_on_time'];v=trains(q);areas0=areas(q)
  tt=q['clk'];tr=q['ttl']
  mask=(tr>=31)&(tr<=36)
  assert len(tr[mask])==sum(r)and np.array_equal(tr[mask],q['response_value'][r])
  assert np.array_equal(tt[mask],q['response_time'][r])
  assert min(q['stim_off_time']-t)>.8
  times={k:(min(t[flags]),max(q['response_time'][flags]),key(t[flags]))for k,flags in [('L',l),('R',r)]}
  a[i]=(h,times,len(v))
  for u,z in enumerate(v):d[key(z)].append((i,h,len(z),str(areas0[u]),q['el'][u]))
 for k,g in d.items():
  if len(g)==1:continue
  assert len(g)==2
  x,y=g;assert x[0]!=y[0] and x[1:]==y[1:]
  pairs[tuple(sorted([x[0],y[0]]))]+=1
 rows=[];overlap=set()
 for (x,y),m in sorted(pairs.items(),key=lambda z:z[-1]):
  f=a[x][1];g=a[y][1];overlap.update([x,y])
  h=dict(compartidas=m,menor=min(a[x][-1],a[y][-1]),mayor=max(a[x][-1],a[y][-1]))
  for j,k in itertools.product('LR',repeat=2):
   t0,t1=f[j],g[k]
   h['interseccion_'+j+k]=max(0.,min(t0[1],t1[1])-max(t0[0],t1[0]))
   h['mismos_inicios_'+j+k]=t0[2]==t1[2]
  assert h['interseccion_RR']==0
  rows.append(h)
 save(rows,'bloques04')
 df=pd.read_parquet(C/'demora04.parquet')
 v=df.query('modo=="base" and grupo=="incluidas" and tiempo=="sonda"').copy()
 y=v[~v.ses.isin(overlap)&v.completa]
 res=[]
 for region,t in y.groupby('region'):
  res.append(dict(region=region,sesiones=len(t),unidades=t.unidades.sum(),**est(t.groupby('per').b.mean().to_numpy())))
 save(res,'exclusion04')
 print('Excluyendo bloques con trenes comunes',res)
 return overlap
def tie():
 rows=[]
 for n in DATA+['000004']:
  accu=Counter()
  for i,h,q in ids(n):
   cls=set()
   for b in design(n,q):
    a=b['a'];z=b['z'];g=b['u'];area=b['sitio']
    m=np.stack([a[z==k].sum(0)for k in range(1,6)])
    s=np.bincount(z,minlength=6)[1:].astype('int64')
    common=math.lcm(*map(int,s))
    ex=m*(common//s)[:,None]
    orig=np.stack([(a[z==k]/(.8-.2)).mean(0)for k in range(1,6)])
    exact=ex==ex.max(0);prev=orig==orig.max(0)
    extra=(prev.sum(0)==1)&(exact.sum(0)>1)
    err=(prev.sum(0)>1)&(exact.sum(0)==1)
    assert not err.any()
    for zone in REG:
     mask=area==zone;counts=mask.sum()
     rows.append(dict(datos=n,carga=b['load'],region=zone,unidades=counts,empatadas=(exact.sum(0)[mask]>1).sum(),sin_disparos=(m[:,mask].sum(0)==0).sum(),falsas_preferencias=extra[mask].sum(),empates_falsos=err[mask].sum()))
 v=pd.DataFrame(rows).groupby(['datos','carga','region']).sum().reset_index()
 print(v.to_string(index=False),flush=True);save(v,'empates')
if __name__=='__main__':timeline();tie()
