"""Time-at-risk checks for public rate tables. No spike times or cell identity imputed."""
from tau73_bloques import *
from functools import reduce
from scipy.special import gammaln
MAPPING={
 ('reposo','RS'):[('1','1F_left','1G_left'),('6','6B','6C')],
 ('reposo','FS'):[('1','1F_right','1G_right'),('S7','S7A','S7B')],
 ('mov','RS'):[('S2','S2A','S2C'),('S7','S7C','S7D')],
 ('mov','FS'):[('S2','S2B','S2D'),('S7','S7E','S7F')]}
def hasrate(fn,k):
 with ZipFile(prism(F,fn))as w:
  names=[s for s in w.namelist()if s.startswith('graphs/')and s.endswith('/sheet.json')and json.loads(w.read(s)).get('title')=='Figure '+k]
  assert len(names)==1,(fn,k,names)
  p=names[0]
  g=json.loads(w.read(p))
  assert set(g['inputDataSets'])<=set(readprism(fn,k)[0]['dataSets'])
  rawbin=w.read(p.removesuffix('sheet.json')+'data.bin')
  if b'MFR (log10Hz)'in rawbin:return 'MFR (log10Hz)'
  import re
  return ' '.join(s.decode('latin1') for s in re.findall(b'[ -~]{3,}',rawbin) if b'log'in s.lower()or b'Hz'in s)[:100]
def freq(quiet=False):
 d={};info=[];hits=[];ok=[]
 for (state,cell),desc in MAPPING.items():
  for area,row in [('ca1',0),('sup',0),('prof',1)]:
   for setno,(fn,cx,hp)in enumerate(desc):
    k=hp if area=='ca1'else cx
    title=hasrate(fn,k)
    ok.append(dict(libro=fn,panel=k,eje=title,area=area,estado=state,celula=cell))
    for j,key in enumerate(('WT','antes') if setno==0 else ('base2','tras','WT2')):
     blocks=split(fn,k,j,row)
     if not len(blocks):continue
     value=np.concatenate(blocks)
     d[state,cell,area,key]=blocks
     info.append(dict(libro=fn,panel=k,area=area,estado=state,celula=cell,etapa=key,
         bloques=len(blocks),n=len(value),media_log=value.mean(),media_geo=10.**value.mean(),media_hz=(10.**value).mean(),
         mediana_hz=np.median(10.**value),min_hz=10.**value.min(),max_hz=10.**value.max(),media_bloques=np.mean([v.mean()for v in blocks]),
         mediana_bloques=np.mean([np.median(10.**v)for v in blocks])))
   left,right=[d[state,cell,area,k]for k in ('antes','base2')]
   x,y=map(np.concatenate,(left,right))
   a=Counter(x);b=Counter(y)
   hits.append(dict(estado=state,celula=cell,area=area,n1=len(x),n2=len(y),coinciden=sum((a&b).values()),
              mismo_orden=np.array_equal(x,y),prefijo=np.array_equal(x[:len(y)],y),bloques1=len(left),bloques2=len(right),
              mismos_bloques=len(left)==len(right)and all(np.array_equal(i,j)for i,j in zip(left,right)),
              primero_completo=np.array_equal(left[0],y),media1=x.mean(),media2=y.mean()))
 if not quiet:
  out(info,'elli_tasas');out(ok,'elli_ejes_tasas');out(hits,'elli_tasas_cotejo')
  print(pd.DataFrame(ok).drop_duplicates(['libro','panel'])[['libro','panel','eje']].to_string(index=False),flush=True)
  print(pd.DataFrame(hits)[['estado','celula','area','n1','n2','coinciden','mismo_orden','prefijo','bloques1','bloques2','mismos_bloques','primero_completo']].to_string(index=False),flush=True)
 return d
def duration(x,mult=1):
 t=np.arange(2,601,2)
 r=10.**x
 prec=mult*np.where(x<0,5.00001e-6,5.00001e-7)
 low=10.**(x-prec);high=10.**(x+prec)
 mn=np.ceil(low[:,None]*t);mx=np.floor(high[:,None]*t)
 p=(mx>=mn).mean(0)
 return set(t[p==1]),p.max()
def joined(v):return ','.join(str(j)for j in sorted(v))
def run_dur(d):
 rows=[];by={};z=[]
 for (state,cell,area,stage),u in d.items():
  o=[]
  for j,x in enumerate(u,1):
   a,p=duration(x);b,r=duration(x,2)
   assert a<=b
   rows.append(dict(estado=state,celula=cell,area=area,etapa=stage,orden=j,n=len(x),compatibles=joined(a),opciones=len(a),
                       menor=min(a,default=np.nan),mayor=max(a,default=np.nan),p_max=p,ampliado=joined(b),p_max_ampliado=r))
   o.append(a)
  by[state,cell,area,stage]=o
  z.append(dict(estado=state,celula=cell,area=area,etapa=stage,bloques=len(o),encajan=sum(bool(p)for p in o),
               unicos=sum(len(p)==1 for p in o),menores=joined([])if not all(o)else ','.join(str(min(p))for p in o)))
 a=pd.DataFrame(z)
 out(rows,'elli_tiempos');out(a,'elli_tiempos_resumen')
 print(a.query("etapa in ('antes','tras')").to_string(index=False),flush=True)
 return by
def initial():
 d=freq()
 by=run_dur(d)
 return d,by


def possibilities(by,cell,stage):
 # The same 6 simultaneous blocks in CA1 and deep cortex. Search all ordered embeddings for individual smaller groups.
 refs=['ca1','prof']if cell=='RS'else ['ca1']
 opts=[];info=[]
 for s in ('reposo','mov'):
  v=[by[s,cell,r,stage]for r in refs]
  assert all(len(q)==6 for q in v)
  shared=[set.intersection(*t)for t in zip(*v,strict=True)]
  assert all(shared)
  opts.append(shared)
 combos=[sorted((a,b)for a in x for b in y if a+b<=600)for x,y in zip(*opts,strict=True)]
 assert all(combos)
 return combos
def clocks(by):
 q=[];blocks=[];checks=[];combos={}
 for stage in ['WT','antes','tras','WT2']:
  a=possibilities(by,'RS',stage);combos[stage]=a
  for j,cc in enumerate(a):
   t,y=zip(*cc)
   q.append(dict(etapa=stage,orden=j+1,seg_reposo=joined(set(t)),seg_mov=joined(set(y)),n=len(cc),
          resto_min=600-max(sum(g)for g in cc),resto_max=600-min(sum(g)for g in cc)))
  for st,num in [('reposo',0),('mov',1)]:
   for cell in ['RS','FS']:
    for zone in ['sup','ca1','prof']:
     opts=by[st,cell,zone,stage]
     orders=[r for r in itertools.combinations(range(6),len(opts))
       if all(v&{g[num]for g in a[i]}for i,v in zip(r,opts,strict=True))]
     checks.append(dict(etapa=stage,estado=st,celula=cell,area=zone,bloques=len(opts),ordenes_posibles=len(orders),
                   correspondencias='|'.join(joined(t+1 for t in r)for r in orders)))
     if cell=='RS':
      assert orders
      if st=='reposo':assert len(orders)==1,(st,stage,zone,orders)
      if zone=='sup':assert (tuple(range(6))if stage in ('WT','WT2')else(0,1,3,4,5))in orders
  if stage in ('antes','tras'):
   assert all(len(set(g[0]for g in c))==1 for c in a)
 cases=[]
 for metric,func in [('seg_reposo',lambda x:x[0]),('min_mov',lambda x:x[1]),('min_total',sum),('min_resto',lambda x:600-sum(x))]:
  for zone,ix in [('ca1',[0,1,2,3,4,5]),('sup',[0,1,3,4,5])]:
   t,v=[np.asarray([min(map(func,combos[s][i]))for i in ix])for s in ('antes','tras')]
   cases.append(dict(area=zone,medida=metric,**paired(t,v)))
 out(q,'elli_reloj');out(checks,'elli_reloj_cotejo');out(cases,'elli_reloj_pares')
 print(pd.DataFrame(q).query("etapa in ('antes','tras')").to_string(index=False),flush=True)
 return combos
def benchmark(r,t,rho):
 # Homogeneous reference only. For shifted exponential, E(TISI)=1/r.
 # Artificial independent comparisons with the same single-interval p.
 r=np.asarray(r);assert np.all((r>0)&(rho*r<1))and .01>rho
 delta=.010-rho;mu=t*r
 p=-np.expm1(-delta*r/(1-rho*r))
 n=np.rint(mu);k=np.maximum(n-1,0)
 logq=np.log1p(-p)
 fixed=-np.expm1(k*logq)
 poisson=1-(np.exp(-mu*p)-p*np.exp(-mu))/(1-p)
 # Uniform fixed n events over [0,T] with minimum internal distance rho.
 # Conditional simplex volume under all n-1 spacing constraints.
 ifree=t-k*rho
 assert np.all(ifree>0)
 single=np.where(n>=2,-np.expm1(n*np.log1p(-delta/ifree)),0.)
 anygap=-np.expm1(n*np.log1p(-np.minimum(1-1.e-15,k*delta/ifree)))
 anygap[k*delta>=ifree]=1.
 assert np.all((anygap>=single-1.e-11)&(poisson>=-1.e-11)&(poisson<=1.+1.e-11))
 return dict(indice=p,p_fija=fixed,p_poisson=poisson,indice_cond_n=single,p_cond_n=anygap,n_espigas=n)
def verify_benchmark():
 for u in [0,.002,.005]:
  y=np.array([.05,.5,2.,5.,100.])
  for f in [10,600]:
   z=benchmark(y,f,u)
   for i,x in enumerate(f*y):
    if x>4000:continue
    k=np.arange(0,int(np.ceil(2*x+100)))
    a=(np.exp(k*np.log(x)-x-gammaln(k+1))*(1-(1-z['indice'][i])**np.maximum(k-1,0))).sum()
    assert abs(a-z['p_poisson'][i])<1.e-11
def summary_fq(d,combos,burst):
 metrics=[];joint={};pairs=[];sx=[]
 for (state,cell,area,stage),u in d.items():
  if stage=='base2':continue
  if cell=='FS'and area!='ca1':continue
  ix=([0,1,3,4,5] if area=='sup'and stage in ('antes','tras')else list(range(6)))
  if cell=="FS"and len(ix)!=len(u):continue
  assert len(ix)==len(u),(state,cell,area,stage,len(ix),len(u))
  durations=[sorted({c[int(state=='mov')]for c in combos[stage][i]})for i in ix]
  if cell=='FS'and any(not duration(x)[0].intersection(t)for x,t in zip(u,durations,strict=True)):continue
  sizes=[len(x)for x in u];m=np.sum(sizes)
  w=[len(x)for x in burst[area,stage][0]]if (area,stage)in burst and cell=='RS'else None
  if w:
   assert len(sizes)==len(w)
   sx.append(dict(estado=state,celula=cell,area=area,etapa=stage,n=m,n_indice=sum(w),diferencia=sum(w)-m,p_dif=1-m/sum(w),
            min_tasas_extra=sum(np.maximum(0,np.array(sizes)-w)),min_indices_extra=sum(np.maximum(0,np.array(w)-sizes)),
            min_tasas_extra_sin_orden=sum(np.maximum(0,np.sort(sizes)-np.sort(w))),max_n=max(sizes),max_indice=max(w)))
  for tmode in ['600','min','max']:
   secs=[600]*len(u)if tmode=='600'else [(min if tmode=='min'else max)(t)for t in durations]
   for rho in [0,.002,.005]:
    vals=[];loss={k:[0.,0.]for k in ('indice','p_fija')}
    for ix0,(x,t) in enumerate(zip(u,secs,strict=True)):
     r=10.**x
     y=benchmark(r,t,rho)
     if w:
      for k in loss:
       rm=max(0,len(r)-w[ix0]);add=max(0,w[ix0]-len(r))
       loss[k][0]+=np.sort(y[k])[:len(r)-rm].sum()
       loss[k][1]+=np.sort(y[k])[rm:].sum()+add
     v=dict(log=x.mean(),media=r.mean(),mediana=np.median(r),geometrica=10.**x.mean(),**{k:z.mean()for k,z in y.items()})
     vals.append(v)
    df=pd.DataFrame(vals)
    for weight in ['unidad','bloque']:
     ws=np.ones(len(u))if weight=='bloque'else np.array(sizes)
     base=dict(estado=state,celula=cell,area=area,etapa=stage,n=m,peso=weight,tiempo=tmode,rho_ms=rho*1000)
     row={k:np.average(v,weights=ws)for k,v in df.items()}
     for k in ['mediana','geometrica']:
      row['media_de_'+k]=row.pop(k)
     if w and weight=='unidad':
      for k in ('indice','p_fija'):
       row[k+'_min_indice_faltante']=loss[k][0]/sum(w)
       row[k+'_max_indice_faltante']=loss[k][1]/sum(w)
     metrics.append(dict(**base,**row))
    if tmode=='600'and rho==.002:joint[state,cell,area,stage]=df
 for state,cell,area,stage in sorted(joint):
  if stage!='antes' or (state,cell,area,'tras')not in joint:continue
  x,y=[joint[state,cell,area,k]for k in ('antes','tras')]
  for k in x:
   row=paired(x[k].to_numpy(),y[k].to_numpy())
   pairs.append(dict(estado=state,celula=cell,area=area,medida=k,**row))
 out(sx,'elli_tasas_margen');out(metrics,'elli_esperado');out(pairs,'elli_esperado_pares')
 print(pd.DataFrame(sx).query("etapa in ('antes','tras')").to_string(index=False),flush=True)
 print(pd.DataFrame(pairs).query("medida in ('indice','p_fija','log')and area!='prof'")[['estado','celula','area','medida','antes','tras','delta','p_signos','suben']].round(5).to_string(index=False),flush=True)
def bridge(d):
 r=[]
 for stage,z in [('WT','WT'),('antes','APP_PS1_rTg4510')]:
  u=get('2E');v=u.loc[u.Genotype==z,'MFR(Hz)'].to_numpy()
  for state in ['reposo','mov']:
   g=d[state,'RS','ca1',stage]
   for nm,f in [('media',np.mean),('mediana',np.median),('geometrica',stats.gmean)]:
    w=np.array([f(10.**x)for x in g])
    delta=abs(v[:,None]-w[None,:])/v[:,None]
    i,j=linear_sum_assignment(delta)
    r.append(dict(etapa=stage,estado=state,medida=nm,n_H=len(v),n_E=len(w),min_dif_rel=delta.min(),
          n_coinciden_a_12ppm=sum(delta.min(axis=1)<=.000012),media_error_asignacion=np.mean(delta[i,j])))
 out(r,'elli_enlace')
def complete():
 d,by=initial();cc=clocks(by)
 verify_benchmark();bridge(d);summary_fq(d,cc,read_burst())


if __name__=='__main__':complete()
