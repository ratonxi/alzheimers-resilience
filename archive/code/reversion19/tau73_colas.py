"""Bounds on the number of changed units, not an estimator of neuron survival or drug efficacy."""
from tau73_escala import *
from zipfile import ZipFile
from io import BytesIO,TextIOWrapper
import csv,json,statistics,math
from scipy.optimize import linear_sum_assignment
def io_check():
 tests={'2':{'2D':'Burst Index (sqrt)'},'6':{'6D_left':'Burst Index (sqrt)','6D_right':'Bursting cells (fraction)','6B':'MFR (log10Hz)','6C':'MFR (log10Hz)'},
        'S2':{'S2J_left':'Burst Index (sqrt)','S2J_right':'Bursting cells (fraction)'},'S7':{'S7H_left':'Burst Index (sqrt)','S7H_right':'Bursting cells (fraction)'}}
 info=[];independent=[]
 for name,want in tests.items():
  g={};graph={};data={}
  with ZipFile(prism(F,name))as w:
   for s in w.namelist():
    if not s.endswith('sheet.json'):continue
    q=json.loads(w.read(s));title=q.get('title','')
    if not isinstance(title,str):continue
    tag=title.removeprefix('Figure ')
    if tag not in want:continue
    if s.startswith('graphs/'):
     assert want[tag].encode('ascii') in w.read(s.removesuffix('sheet.json')+'data.bin')
     graph[tag]=q
    if s.startswith('data/'):
     data[tag]=q['table']
   assert set(want)==set(graph)==set(data)
   for k,what in want.items():
    gg=graph[k];tb=data[k]
    assert set(gg['inputDataSets'])<=set(tb['dataSets'])
    assert len(gg['inputDataSets'])>=2
    info.append(dict(libro=name,panel=k,eje=what,n_series=len(gg['inputDataSets']),entrada_verificada=True))
    if k not in ('6D_left','S7H_left'):continue
    s='data/tables/'+tb['uid']+'/data.csv'
    with TextIOWrapper(w.open(s),encoding='utf-8-sig',newline='')as f:
     raw0=list(csv.reader(f))
    for j in [0,1]:
     y=[float(row[j])**2 for row in raw0 if len(row)>j and row[j].strip()]
     a=[v for v in y if v>0]
     p=statistics.mean(y);q=statistics.mean(a)
     u=c(name,k,j)**2
     assert len(u)==len(y)and abs(p-u.mean())<1.e-12 and abs(q-u[u>0].mean())<1.e-12
     independent.append(dict(libro=name,panel=k,etapa='antes'if j==0 else'tras',n=len(y),positivas=len(a),media=p,media_condicional=q))
 out(info,'elli_ejes')
 out(independent,'elli_otro_lector')
 print(pd.DataFrame(independent).round(7).to_string(index=False),flush=True)
def fail(a,b,tol,independent=True):
 # Both in physical-scale proportions. We allow a final index up to pre + tolerance.
 a=np.asarray(a);b=np.asarray(b)
 y=np.sort(a)[::-1];x=np.sort(b)[::-1]
 i=0;bad=0
 for t in x:
  if i<len(y) and t<=y[i]+tol:i+=1
  else:bad+=1
 if independent:
  # Exact minimum unmatched over all permutations with a deficit represented by dummy rows.
  costs=b[:,None]>a[None,:]+tol
  idx,r=linear_sum_assignment(costs.astype(float))
  check=len(b)-len(idx)+int(costs[idx,r].sum())
  assert bad==check
 grid=np.unique(np.r_[0,a+tol,b])
 gap=(b[:,None]>grid).sum(axis=0)-(a[:,None]+tol>grid).sum(axis=0)
 expected=max(int(max(gap)),len(b)-len(a))
 assert expected==bad
 return int(bad),float(grid[gap.argmax()])
def available(a,den):
 r=[]
 for order in possible_orders(a,den):
  b=[None]*len(order)
  for j,t in zip(order,np.split(a,den[list(order),0].cumsum()[:-1]),strict=True):b[j]=t
  r.append(b)
 return r
def compatible(q,area):
 k='S2K_'+('right'if area=='ca1'else'left')
 w=raw(F,'S2',k)[0].astype(float)
 mu,sd,n=w.to_numpy()[6,4:7]
 m=[t.mean()for t in q]
 return sum(map(len,q))==n and abs(np.mean(m)-mu)<2.e-6 and abs(np.std(m,ddof=1)-sd)<2.e-6
def selection(d):
 pooled=[];blocks=[];profiles=[];hi=[]
 for area in ('sup','ca1'):
  v,x=summary_arrays(d,area,'antes');u,y=summary_arrays(d,area,'tras')
  m=np.minimum(x[:,0],y[:,0])
  r=available(v,x);s=available(u,y)
  assert len([p for p in r if compatible(p,area)])==1
  # The observed values have 6 decimals, squared into (0,1). Use exact envelopes for zero-tolerance.
  def lo(x):return np.maximum(0,x-5.00001e-7)**2
  def up(x):return (x+5.00001e-7)**2
  for delta in [0,.001,.005,.01,.02,.05]:
   excess,cutoff=fail(v*v,u*u,delta)
   optimistic,_=fail(up(v),lo(u),delta)
   pooled.append(dict(area=area,pp=100*delta,n0=len(v),n1=len(u),exceso=excess,exceso_redondeo=optimistic,
                corte_aprox=cutoff,limite_sin_aumento=len(u)-excess,limite_redondeo=len(u)-optimistic))
   groups=[]
   for b0,b1 in itertools.product(r,s):
    count=np.array([fail(up(l),lo(h),delta)[0]for l,h in zip(b0,b1,strict=True)])
    remainder=count-(y[:,0]-m)
    assert np.min(remainder)>=0 and count.sum()>=optimistic
    groups.append(dict(encaja=compatible(b0,area),extra=count.sum(),min_cambios=remainder.sum(),
              algun_cambio=sum(remainder>0),k_permitido=len(u)-count.sum()))
   tab=pd.DataFrame(groups)
   for key,z in [('todas',tab),('base_S2K',tab[tab.encaja])]:
    t=dict(area=area,pp=100*delta,orden=key,casos=len(z),max_posibles=m.sum())
    for name in ['extra','min_cambios','algun_cambio','k_permitido']:
     t['min_'+name]=z[name].min();t['max_'+name]=z[name].max()
    blocks.append(t)
  for stage,p in [('antes',v),('tras',u),('WT',d[area,'WT'][0])]:
   v1=p[p>0]
   prec=.50001e-9 if stage=='WT'else .50001e-6
   a=1/np.rint(1/(v1*v1))
   can=(a>=(v1-prec)**2)&(a<=(v1+prec)**2)
   profiles.append(dict(area=area,etapa=stage,n=len(p),activas=len(v1),media=(p*p).mean(),mediana=np.median(p*p),
        activas_media=(v1*v1).mean(),activas_mediana=np.median(v1*v1),compatible_con_uno=sum(can),
        positivas_seguras=len(v1)-sum(can),fraccion_si_uno=(len(v1)-sum(can))/len(p)))
  for name in ['todas','positivas']:
   a=v**2 if name=='todas'else v[v>0]**2;b=u**2 if name=='todas'else u[u>0]**2
   for lim in [1.,.10,.20]:
    f=np.minimum(a,lim);g=np.minimum(b,lim)
    prev=f.mean();new=g.mean()
    hi.append(dict(area=area,contexto=name,techo=lim,antes=prev,tras=new,delta=new-prev,
              delta_superior=np.maximum(0,b-lim).mean()-np.maximum(0,a-lim).mean(),
              p90_antes=np.quantile(a,.9),p90_tras=np.quantile(b,.9),
              p95_antes=np.quantile(a,.95),p95_tras=np.quantile(b,.95)))
 for name,tab in [('distribucion',pooled),('bloques',blocks),('perfil',profiles),('extremos',hi)]:out(tab,'elli_'+name)
 print(pd.DataFrame(profiles).round(6).to_string(index=False),flush=True)
 print(pd.DataFrame(pooled).round(5).to_string(index=False),flush=True)
 print(pd.DataFrame(blocks).query("pp in [0,1,5]").round(5).to_string(index=False),flush=True)
 print(pd.DataFrame(hi).iloc[:,:7].round(5).to_string(index=False),flush=True)
if __name__=='__main__':io_check();selection(groups())
