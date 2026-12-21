"""Independent aggregate contrasts, Meftah et al. 2026. No redistribution of source tables."""
from tau73_curvas import *
from math import comb
from scipy.optimize import linear_sum_assignment
from collections import Counter
import json
NAME='tau73_dpy4jt7d7v.xlsx'
H='a749cbe4b2048c560be3d5399f07cdb843ad48e81de4141e334b1029e2936f9c'
def raw():
 from python_calamine import CalamineWorkbook
 f=F/NAME
 if not f.exists():
  import requests
  url='https://data.mendeley.com/public-api/datasets/dpy4jt7d7v/files?folder_id=root&version=1'
  r=requests.get(url,timeout=45);r.raise_for_status()
  o,=r.json();s=o['content_details']
  assert s['sha256_hash']==H and s['download_url'].startswith('https://data.mendeley.com/')
  r=requests.get(s['download_url'],timeout=60);r.raise_for_status()
  assert hashlib.sha256(r.content).hexdigest()==H
  f.parent.mkdir(exist_ok=True,parents=True)
  with f.open('xb')as g:g.write(r.content)
 assert hashlib.sha256(f.read_bytes()).hexdigest()==H
 w=CalamineWorkbook.from_path(str(f))
 def sheet(n):
  d=w.get_sheet_by_index(n-1)
  assert d.name.strip()=='Figure '+str(n)
  return d.to_python()
 return sheet(1),sheet(6),sheet(7)
def collect():
 t,q,b=raw()
 v=pd.DataFrame(t[2:],columns='raton edad gen E I EI amp_E frec_E amp_I frec_I'.split())
 for col in v.columns[3:]:v[col]=v[col].mask(v[col].eq('')).astype(float)
 v['tg']=v.gen.str.endswith('+/-')
 assert v.tg.sum()==27 and len(v)==65 and len(v.gen.unique())==2
 assert v.groupby('raton').tg.nunique().max()==1
 names=['pir_baja','pir_media','pir_alta','int_baja','int_media','int_alta']
 u=pd.DataFrame([r[:8]for r in q[2:18]],columns=['raton','gen']+names)
 u['tg']=u.gen.str.endswith('+/-')
 assert u.tg.sum()==7 and u.raton.nunique()==16 and len(u.gen.unique())==2
 sets=u.set_index('raton').tg.to_dict()
 for s in (2,22):
  assert {r[11].upper():r[12]=='TG'for r in q[s:s+16]}==sets
 def grab(i):
  s=pd.DataFrame([r[i:i+6]for r in b[2:]if r[i]!=''],columns='raton gen ses isi indice tasa'.split())
  s['tg']=s.gen.eq('tg')
  assert s.groupby('raton').tg.nunique().max()==1 and s.tg.equals(s.raton.map(sets))
  assert (s[['isi','indice','tasa']].min()>0).all() and s.indice.max()<=1
  return s
 return v,u,names,{'reposo':grab(0),'movimiento':grab(7)}
def empirical(t,field):
 q=t.dropna(subset=[field])
 x=q[q.tg][field].to_numpy(dtype=float);y=q[~q.tg][field].to_numpy(dtype=float)
 t,wt=len(x),len(y)
 assert len(x)>1 and len(y)>1
 a=np.r_[x,y];n=t+wt
 d=x.mean()-y.mean()
 rng=np.random.default_rng(733134)
 boot=x[rng.integers(0,t,(19999,t))].mean(1)-y[rng.integers(0,wt,(19999,wt))].mean(1)
 center=t*a.mean()
 if comb(n,t)<150000:
  alloc=np.array(list(itertools.combinations(range(n),t)))
  p=exact(a[alloc].sum(1)-center);q_method='exacta'
 else:
  r=abs(x.sum()-center)-1.e-10
  num=1
  for m in [9999]+4*[10000]:
   idx=np.argsort(rng.random((m,n)),axis=1)[:,:t]
   num+=(abs(a[idx].sum(1)-center)>=r).sum()
  p=num/50000;q_method='MC'
 loo=np.r_[[(np.delete(x,j).mean()-y.mean())for j in range(len(x))],[(x.mean()-np.delete(y,j).mean())for j in range(len(y))]]
 return dict(medida=field,ap=t,wt=wt,m_ap=x.mean(),m_wt=y.mean(),d=d,li=np.quantile(boot,.025),ls=np.quantile(boot,.975),p=p,prueba=q_method,
  p_welch=stats.ttest_ind(x,y,equal_var=False).pvalue,min_sin_uno=loo.min(),max_sin_uno=loo.max())
def summarize():
 v,u,names,event=collect()
 stats0=[];pool=[];support=[]
 def note(fig,method,area,t,feat):
  for key in feat:
   stats0.append(dict(figura=fig,metodo=method,estado=area,**empirical(t,key)))
 v['logEI']=np.log(v.EI)
 assert np.allclose(v.E/v.I,v.EI,rtol=1.e-5,equal_nan=True)
 flds=['E','I','EI','logEI','amp_E','frec_E','amp_I','frec_I']
 for kind in ['mean','median']:
  note('1',kind,'anestesia',v.groupby(['raton','tg'])[flds].agg(kind).reset_index(),flds)
 note('6','proporcion','sesion',u,names)
 keys=['isi','indice','tasa'];hold={}
 for state,v0 in event.items():
  g=v0.tg
  for key in keys:
   a=v0.loc[g,key].to_numpy();b=v0.loc[~g,key].to_numpy()
   w=stats.mannwhitneyu(a,b,method='asymptotic')
   sa=np.sort(a)[::-1];sb=np.sort(b)[::-1]
   pool.append(dict(estado=state,medida=key,n_ap=len(a),n_wt=len(b),m_ap=a.mean(),m_wt=b.mean(),mediana_ap=np.median(a),mediana_wt=np.median(b),
     sem_ap=stats.sem(a),sem_wt=stats.sem(b),p_u=w.pvalue,prop_max_ap=sa[0]/a.sum(),prop_max_wt=sb[0]/b.sum(),min_ap=sa[-1],min_wt=sb[-1],max_ap=sa[0],max_wt=sb[0],
     sin_max_ap=sa[1:].mean(),sin_max_wt=sb[1:].mean(),mayor_suma_ap=v0[g].groupby('raton')[key].sum().max()/a.sum(),mayor_suma_wt=v0[~g].groupby('raton')[key].sum().max()/b.sum()))
  pv=v0.groupby(['raton','tg'])[keys].mean().reset_index()
  session=v0.groupby(['raton','tg','ses'])[keys].mean().reset_index()
  ss=session.groupby(['raton','tg'])[keys].mean().reset_index()
  vm=v0.groupby(['raton','tg'])[keys].median().reset_index()
  for method,s in [('media',pv),('sesion',ss),('mediana',vm)]:
   note('7',method,state,s,keys)
   hold[method,state]=s
  for val,subset in v0.groupby('tg'):
   n=subset.groupby('raton').size()
   support.append(dict(estado=state,tg=val,animales=len(n),sesiones=len(subset[['raton','ses']].drop_duplicates()),filas=n.sum(),minimo=n.min(),maximo=n.max(),efectivo=1/np.sum((n/n.sum())**2)))
 for method in ('media','sesion','mediana'):
  a=hold[method,'reposo'].set_index(['raton','tg'])
  b=hold[method,'movimiento'].set_index(['raton','tg'])
  note('7',method,'movimiento_menos_reposo',(b-a).dropna().reset_index(),keys)
 t=pd.DataFrame(stats0);t['holm']=t.groupby(['figura','metodo']).p.transform(holm)
 out(t,'meftah_animales');out(pool,'meftah_celulas');out(support,'meftah_soporte')
 print(t.query("(figura=='7' and metodo=='media') or (figura=='1'and metodo=='mean') or medida in ['pir_baja','int_baja']")[['estado','medida','ap','wt','m_ap','m_wt','d','li','ls','p','holm','min_sin_uno','max_sin_uno']].round(5).to_string(index=False))
 print(pd.DataFrame(pool).query("medida=='tasa'").round(6).to_string(index=False))

def denominator(name,e,nmax):
 N=np.arange(1,nmax+1,dtype=int);r0=e*N[:,None];r=np.rint(r0)
 good=(abs(r/N[:,None]-e).max(1)<.00005000005)&(r.sum(1)==N)
 return N[good]
def solve(options,total,cap=3000):
 counts=Counter({0:1})
 for a in options:
  new=Counter()
  for k in a:
   for j,v in counts.items():
    if j+k<=total:new[int(j+k)]+=v
  counts=new
 if counts[total]>cap:return counts[total],None
 valid=[]
 def tree(idx,remain,prev):
  if idx==len(options):
   if remain==0:valid.append(prev)
   return
  rest=sum(int(z.min())for z in options[idx+1:])
  for v in options[idx]:
   if remain-v<rest:break
   tree(idx+1,int(remain-v),prev+[v])
 if all(len(x)>0 for x in options):tree(0,total,[])
 assert len(valid)==counts[total]
 return len(valid),np.array(valid,dtype=int)
def possible():
 v,u,names,ev=collect()
 _,q,_=raw()
 census=[];rows=[];cases={};tests=[]
 for area,nmax,start,keys in [('piramidales',948,2,names[:3]),('interneuronas',264,22,names[3:])]:
  index=u.raton.to_numpy();grp=u.tg.to_numpy()
  d=u[keys].to_numpy(float)
  a=[denominator(area,z,nmax)for z in d]
  seen=np.max([t.groupby('raton').size().reindex(index,fill_value=0)for t in ev.values()],axis=0)if area=='piramidales'else np.zeros(16)
  hist={}
  for j in q[start:start+16]:
   prop=np.array([v for v in j[13:] if v!=''],float)
   assert abs(prop.sum()-1)<1.e-10
   k=np.arange(1,nmax+1)
   ok=np.max(abs(np.rint(k[:,None]*prop)/k[:,None]-prop),axis=1)<1.e-10
   hist[j[11].upper()]=int(min(k[ok]))
  histlo=np.array([hist[s]for s in index])
  for method,lim in [('tasas',np.ones(16)),('con_soporte',seen),('con_histograma',np.maximum(seen,histlo))]:
   options=[opts[opts>=low]for opts,low in zip(a,lim,strict=True)]
   n,poss=solve(options,nmax)
   info=dict(clase=area,regla=method,minimo=sum(int(x.min())for x in options),objetivo=nmax,soluciones=n)
   if n and poss is not None:
    assert np.all(poss.sum(1)==nmax)
    info.update(min_TG=(poss[:,grp].sum(1)).min(),max_TG=(poss[:,grp].sum(1)).max(),fijos=(np.ptp(poss,axis=0)==0).sum())
    if method!='tasas'and area=='piramidales':cases[method]=poss
   census.append(info)
  costs=np.full((16,16),1000000,int)
  for i0,x in enumerate(a):
   for j,h in enumerate(histlo):
    opts=x[x>=h]
    if len(opts):costs[i0,j]=min(opts)
  # Lower bound even if rows could be reassigned. No reassignment is actually made.
  for level,excl in [('exacta',np.logical_not(np.eye(16,dtype=bool))),('dentro_grupo',grp[:,None]!=grp[None,:]),('libre',np.zeros((16,16),bool))]:
   allow=np.where(excl,1000000,costs)
   i,j=linear_sum_assignment(allow)
   tests.append(dict(clase=area,orden=level,minimo=int(allow[i,j].sum()),objetivo=nmax,suma_minima_histograma=histlo.sum()))
 out(census,'meftah_denominadores');out(tests,'meftah_limites')
 for state,w in ev.items():
  rx=u.raton.to_numpy();grp=u.tg.to_numpy();y=w.groupby('raton')
  obs=y.size().reindex(rx,fill_value=0).to_numpy()
  for method,h in cases.items():
   assert (h>=obs).all()and h.shape[1]==16
   for key in ['indice','tasa']:
    tt=y[key].sum().reindex(rx,fill_value=0).to_numpy()
    missing=1-obs/h;sp=tt/h
    b=sp[:,grp].mean(1);c=sp[:,~grp].mean(1)
    f=missing[:,grp].mean(1);g=missing[:,~grp].mean(1)
    # Full-population difference if both missing sets have common mean U is b-c+U(f-g).
    for desc,array in [('delta_si_cero',b-c),('m_ap',b),('m_wt',c),('delta_cobertura',g-f),
        ('umbral_controles_solo',(b-c)/g),('umbral_comun',np.where(abs(g-f)>1.e-13,(b-c)/(g-f),np.nan)),
        ('delta_misma_media_global',b-c+w[key].mean()*(f-g)),
        ('cobertura_ap',1-f),('cobertura_wt',1-g)]+([('inf_no_restringido',b-c-g),('sup_no_restringido',b-c+f)]if key=='indice'else []):
     rows.append(dict(estado=state,regla=method,medida=key,estadistico=desc,n=len(array),minimo=np.min(array),maximo=np.max(array),no_pos=int((array<=0).sum())))
 out(rows,'meftah_ausentes')
 print(pd.DataFrame(census).to_string(index=False))
 print(pd.DataFrame(tests).to_string(index=False))
 print(pd.DataFrame(rows).query("estado=='reposo'and medida=='indice'").round(6).to_string(index=False))
def shape_control():
 v,u,names,ev=collect()
 info=[];top=[]
 for state,t in ev.items():
  for g in [True,False]:
   x=t[t.tg.eq(g)]
   for key in ['tasa','indice']:
    z=x[key].to_numpy()
    h=x.groupby('raton')[key].sum()
    top.append((state,g,key,h.idxmax()))
    h1=x.groupby(['raton','ses'])[key].sum()
    sub=x[x.raton.ne(h.idxmax())]
    means=x.groupby('raton')[key].mean()
    info.append(dict(estado=state,tg=g,medida=key,n=len(x),media=z.mean(),sd=z.std(ddof=1),se=z.std(ddof=1)/np.sqrt(len(z)),
        mayor_raton=h.max()/z.sum(),mayor_sesion=h1.max()/z.sum(),
        prop_top3=np.sort(z)[-3:].sum()/z.sum(),sin_mayor_raton=sub[key].mean(),media_ratones=means.mean(),
        media_ratones_sin_mayor=sub.groupby('raton')[key].mean().mean(),celdas_del_mayor=sum(x.raton.eq(h.idxmax()))))
 for q in info:
  q['mismo_mayor_entre_estados']=len({r for s,g,k,r in top if k==q['medida']and g==q['tg']})==1
 out(info,'meftah_extremos')
 print(pd.DataFrame(info).query("tg and medida=='tasa'").round(5).to_string(index=False))
if __name__=='__main__':summarize();possible();shape_control()
