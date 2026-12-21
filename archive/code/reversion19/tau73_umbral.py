"""Independent aggregate reanalysis of Meftah 2026. Data are never bundled or reissued."""
from tau73_meftah import *
from math import sqrt
from python_calamine import CalamineWorkbook
from scipy import stats
import math
STATS_FILE='PMC13195132__42003_2026_9918_MOESM3_ESM.xlsx'
STATS_URL='https://pmc-oa-opendata.s3.amazonaws.com/PMC13195132.1/42003_2026_9918_MOESM3_ESM.xlsx'
SHA='998dff954210e6a168778bce43e80128a9f2706cb36d0ca08197bd990b99535b'
STATES=['reposo','movimiento']
def verify():
 import openpyxl,statistics
 raw()
 p=F/STATS_FILE
 if not p.is_file():
  import requests
  b=requests.get(STATS_URL,timeout=60);b.raise_for_status()
  assert hashlib.sha256(b.content).hexdigest()==SHA
  with p.open('xb')as f:f.write(b.content)
 assert hashlib.sha256(p.read_bytes()).hexdigest()==SHA
 x=CalamineWorkbook.from_path(str(p))
 stat=[x.get_sheet_by_index(k).to_python()for k in range(2)]
 v,u,keys,d=collect()
 w=openpyxl.load_workbook(F/NAME,read_only=True,data_only=True)
 records=[];ranks=[]
 for i,ms,state,offset in [(6,5,STATES[0],0),(6,5,STATES[1],7),(12,10,STATES[0],0),(12,10,STATES[1],7),(12,15,STATES[0],14),(12,15,STATES[1],22)]:
  kw=(ms==5);rest=state==STATES[0]
  q=[r[1:]for r in list(w.worksheets[i].values)[1:]];n=6 if kw else 5
  gvals=[r[offset:offset+n]for r in q[2:]if r[offset]is not None]
  y=stat[int(not kw)]
  keys=['isi','indice','tasa']if kw else['indice','tasa']
  for j,key in enumerate(keys):
   row=(109 if rest else 112)if kw else(107 if rest else 114)
   src=y[row+j][0 if ms!=15 else 16:]
   assert key in ('tasa','indice')and ('index'if key=='indice'else'rate') in src[1]or key=='isi'and 'ISI'in src[1]
   a=[]
   for flag,tag in enumerate(['wt','tg']):
    sub=[r for r in gvals if r[int(not kw)+1]==tag]
    t=[r[3+j]for r in sub];a.append(np.array(t));num=len({r[int(not kw)]for r in sub})
    m=statistics.mean(t);sd=statistics.stdev(t);se=sd/sqrt(len(t))
    st=2+flag*4
    assert (len(t),num)==tuple(src[st+2:st+4])
    assert abs(m-src[st])<.000051 and abs(se-src[st+1])<.000051,(state,key,ms,m,se,src[st],src[st+1])
    if kw:assert np.allclose(t,d[state].loc[d[state].tg.eq(bool(flag)),key].to_numpy(),rtol=0,atol=1.e-13)
    records.append(dict(estado=state,ms=ms,medida=key,grupo=tag,filas=len(t),animales=num,media=m,sem=se,
            error_media_abs=abs(m-src[st]),error_sem_abs=abs(se-src[st+1]),p_jerarquica_suplemento=src[14]))
   for dec in [None,15,12,10,9,8,7,6,5,4,3]:
    wt,tg=[x if dec is None else np.round(x,dec)for x in a]
    r=stats.mannwhitneyu(tg,wt,method='asymptotic')
    ranks.append(dict(estado=state,ms=ms,medida=key,decimales=dec if dec!=None else 'archivo',U=r.statistic,p=r.pvalue,
          unicos=len(np.unique(np.r_[wt,tg])),p_sin_continuidad=stats.mannwhitneyu(tg,wt,method='asymptotic',use_continuity=False).pvalue))
 w.close()
 out(records,'meftah_segundo');out(ranks,'meftah_rangos')
 print('Cotejo de medias y errores',len(records),'max error',pd.DataFrame(records).error_sem_abs.max(),flush=True)
 print(pd.DataFrame(ranks).query("estado=='reposo'and ms==5 and medida=='tasa'").round(6).to_string(index=False),flush=True)
def source():
 v,u,names,ev=collect()
 w=CalamineWorkbook.from_path(str(F/NAME))
 events={(s,5):q for s,q in ev.items()}
 by=u.set_index('raton').tg.to_dict()
 b=w.get_sheet_by_name('Figure S5').to_python()
 for col,s,ms in [(0,'reposo',10),(7,'movimiento',10),(14,'reposo',15),(22,'movimiento',15)]:
  t=pd.DataFrame([r[col:col+5]for r in b[2:]if r[col]!=''],columns='ses raton gen indice tasa'.split())
  t['tg']=t.gen.eq('tg')
  assert t.tg.equals(t.raton.map(by))and (t[['indice','tasa']]>0).all().all()and t.indice.max()<=1
  events[(s,ms)]=t
 for s in events.values():
  s['ses']=s.ses.astype(str).str.strip()
 return u,names,events,w
def sets():
 u,names,y,w=source()
 rows=[];dist=[]
 for state in STATES:
  for a,b in [(5,10),(10,15),(5,15)]:
   for unit in [['raton'],['raton','ses']]:
    z=y[state,a];v=y[state,b]
    def groups(t):
     return {k if isinstance(k,tuple)else (k,):g.indice.to_numpy()for k,g in t.groupby(unit)}
    p,q=groups(z),groups(v)
    ds=[]
    for k in sorted(p.keys()|q.keys()):
     g=p.get(k,np.array([]));h=q.get(k,np.array([]))
     old=np.sort(g)[::-1];new=np.sort(h)[::-1]
     n=min(len(old),len(new))
     # Minimum omissions under the best order-preserving assignment, computed greedily.
     j=0;miss=len(g)
     for x in old:
      if j<len(new)and x<=new[j]+1.e-12:
       j+=1;miss-=1
     ds.append(dict(extra=len(new)-len(old),omision=miss,deficit=max(0,len(old)-len(new)),exceso=max((old[:n]-new[:n]).max(initial=0),0),
       mala=int(miss>0),no_monotono=int(len(new)<len(old)),falta=int(k not in q),adicional=int(k not in p)))
    t=pd.DataFrame(ds)
    rows.append(dict(estado=state,unidad='_'.join(unit),a=a,b=b,n_a=len(z),n_b=len(v),n=len(ds),
        menos_unidades=t.no_monotono.sum(),filas_sin_cupo=t.deficit.sum(),extra=t.adicional.sum(),ausente=t.falta.sum(),
        violaciones_indice=t.mala.sum(),filas_sin_pareja_posible=t.omision.sum(),exceso_max=t.exceso.max()))
 out(rows,'meftah_conjuntos')
 print(pd.DataFrame(rows).query("unidad=='raton_ses'").round(6).to_string(index=False),flush=True)

def denominator_checks():
 u,names,y,w=source()
 by=u.set_index('raton').tg
 ind=by.index
 allp={};den={};results=[];counts=[];cases=[]
 for name,sheet,start,j,N,bin1 in [
         ('6D','Figure 6 ',2,11,948,1),('6E','Figure 6 ',22,11,264,5),
         ('S4A','Figure S4',2,0,948,1),('S4B','Figure S4',22,0,264,5),
         ('S4C','Figure S4',42,0,948,1),('S4D','Figure S4',63,0,264,5),
         ('S10E','Figure S10',2,0,264,5),('S10F','Figure S10',21,0,264,5),('S10G','Figure S10',40,0,264,5)]:
  b=w.get_sheet_by_name(sheet).to_python()
  idx=np.array([i for i in range(j+2,len(b[start-1]))if b[start-1][i]!=''])
  if name.startswith('S10'):
   assert all(r[idx[-1]]=='' for r in b[start:start+16])
   idx=idx[:-1] # unpopulated 60 Hz header, not imputed
  e=np.array([b[start-1][i]for i in idx],float)
  assert e[0]==bin1 and np.array_equal(e,np.arange(len(e))+bin1)
  t=b[start:start+16]
  assert len(t)==16 and {r[j].upper():r[j+1].lower()=='tg'for r in t}==by.to_dict()
  a=np.array([[r[k]for k in idx]for r in t],float)
  x=pd.DataFrame(a,index=[r[j].upper()for r in t],columns=e).loc[ind]
  assert x.isna().all(axis=1).sum()==(2 if name.startswith('S10')else 0)
  assert np.max(abs(x.dropna().sum(axis=1)-1))<.0000001
  lim=[]
  for p in x.to_numpy():
   if np.isnan(p).all():
    lim.append(0);continue
   k=np.arange(1,N+1)
   ok=np.max(abs(np.rint(k[:,None]*p)/k[:,None]-p),axis=1)<1.e-10
   lim.append(int(k[ok].min()))
  den[name]=np.array(lim)
  allp[name]=x
  results.append(dict(panel=name,celdas=40 if name.startswith('S10')else N,n_animales=sum(np.array(lim)>0),intervalos=len(e),primero=e[0],ultimo=e[-1],minimo=sum(lim),minimo_ap=sum(den[name][by]),minimo_wt=sum(den[name][~by])))
 out(results,'meftah_histo')
 print(pd.DataFrame(results).to_string(index=False),flush=True)
 comp=[]
 for n in ('6D','6E'):
  q=allp[n]
  lev=1 if n=='6D'else 25
  ceil=5 if lev==1 else 40
  front=u[names[:3] if lev==1 else names[3:]].to_numpy(dtype=float)
  for delta in [-1,0,1]:
   i=np.array(q.columns<=lev+delta)
   k=np.array(q.columns>ceil+delta)
   v=np.column_stack([q.loc[:,m].sum(axis=1)for m in (i,~(i|k),k)])
   err=np.max(abs(v-front),axis=1)
   comp.append(dict(panel=n,ajuste=delta,maximo_error=err.max(),mediana= np.median(err),n_al_4decimal=sum(err<.0000500001)))
 out(comp,'meftah_compatibilidad')
 for kind,N,tags,extra in [('piramidales',948,['6D','S4A','S4C'],names[:3]),('interneuronas',264,['6E','S4B','S4D'],names[3:])]:
  q=u[extra].to_numpy(dtype=float)
  opts=[denominator(kind,a,N)for a in q]
  # Disjoint session IDs. Only the maximum across states from one session can be asserted as a minimum.
  states=[t.groupby('raton').size().reindex(ind,fill_value=0) for t in y.values()]
  ses=[t.groupby(['raton','ses']).size() for t in y.values()]
  sm=pd.concat(ses,axis=1).max(axis=1).groupby(level=0).sum().reindex(ind,fill_value=0).to_numpy()
  h5=np.maximum(states[0],states[1]).to_numpy();assert list(y)[:2]==[('reposo',5),('movimiento',5)]
  mx=np.max(states,axis=0)
  first=den[tags[0]];allh=np.max([den[k]for k in tags],axis=0)
  rules=[('banda',np.ones(16)),('hist_sesion',first),('hist_estados',allh)]
  if kind=='piramidales':
   rules+=[('siete',h5),('siete_hist',np.maximum(h5,first)),('s5',mx),('s5_hist',np.maximum(mx,first)),('sesiones',sm),('sesiones_hist',np.maximum(sm,first)),('hist_todos',np.maximum(sm,allh))]
  for label,lim in rules:
   poss=[x[x>=m]for x,m in zip(opts,lim)]
   if all(len(x)>0 for x in poss):
    n,arr=solve(poss,N)
   else:n=0;arr=None
   val=dict(clase=kind,regla=label,minimo=sum([min(x)if len(x)else N+1 for x in poss]),limite_inicial=sum(lim),soluciones=n)
   if n>0 and arr is not None:
    val.update(n_fijos=(np.ptp(arr,axis=0)==0).sum(),min_tg=arr[:,by.values].sum(1).min(),max_tg=arr[:,by.values].sum(1).max())
    if kind=='piramidales':
     cases.append((label,arr))
     if len(arr)==1:
      for side in ['6D','S4A','S4C']:
       m=allp[side].values
       err=np.max(abs(np.rint(m*arr[0][:,None])-m*arr[0][:,None]),axis=1)
       val['exactos_'+side]=sum(err<1.e-6)
   counts.append(val)
 out(counts,'meftah_pisos')
 print(pd.DataFrame(counts).round(5).to_string(index=False),flush=True)
 print(pd.DataFrame(comp).round(6).to_string(index=False),flush=True)
 return cases,allp

def truncation(n,ps):
 u,names,ev,w=source()
 rows=[];alloc=[]
 # Enumerate **secondary** hypothesis that 6D suppresses the upper tail and renormalises.
 q=ps['6D'].to_numpy()
 f=u[names[:3]].to_numpy(dtype=float)
 grp=u.tg.to_numpy()
 for j,(nn,part,cut)in enumerate(zip(n,q,f,strict=True)):
  nb=np.rint(cut*nn)
  assert nb.sum()==nn
  labels=np.arange(1,nn+1)
  y=np.rint(labels[:,None]*part)
  allow=np.max(abs(labels[:,None]*part-y),axis=1)<1.e-6
  ok=allow&(y[:,0]==nb[0])&(y[:,1:5].sum(1)==nb[1])&(y[:,5:].sum(1)+nn-labels==nb[2])
  rem=nn-labels[ok]
  alloc.append(dict(tg=grp[j],n=nn,soluciones=len(rem),fuera_min=rem.min()if len(rem)else np.nan,fuera_max=rem.max()if len(rem)else np.nan,solo_si_trunca=any(ok)and not ok[-1]))
 for g in [True,False]:
  a=pd.DataFrame(alloc);t=a[a.tg.eq(g)]
  rows.append(dict(tg=g,n_animales=len(t),total=t.n.sum(),compatibles=(t.soluciones>0).sum(),únicas=(t.soluciones==1).sum(),
          faltan_barras=t.solo_si_trunca.sum(),suma_omitidos_min=t.fuera_min.sum(),suma_omitidos_max=t.fuera_max.sum()))
 out(rows,'meftah_cola');print(pd.DataFrame(rows).to_string(index=False),flush=True)
def parts(ns):
 u,names,ev,w=source()
 m=u.set_index('raton').tg
 den=pd.Series(ns,index=m.index);rows=[];frame={};stats0=[];compare=[];contributions=[]
 for state in STATES:
  for ms in [5,10,15]:
   z=ev[state,ms];p=z.groupby('raton');q=m.to_frame()
   q['n']=p.size().reindex(m.index,fill_value=0)
   q['entrada']=q.n/den;assert q.entrada.max()<=1
   for k in ('tasa','indice'):
    q[k]=p[k].mean()
    q[k+'_cero']=p[k].sum().reindex(m.index,fill_value=0)/den
    q[k+'_suma']=p[k].sum().reindex(m.index,fill_value=0)
    assert np.allclose(q[k].fillna(0)*q.entrada,q[k+'_cero'])
   frame[state,ms]=q
   for key in ('entrada','indice','indice_cero','tasa','tasa_cero'):
    rr=empirical(q,key)
    stats0.append(dict(estado=state,ms=ms,**rr))
   for key in ('indice','tasa'):
    x=q.loc[q.tg];y=q.loc[~q.tg]
    # The decomposition is at group level on the common set of all assumed population denominators, not only listed animals.
    def calc(r):
     c=r.entrada.mean();z=r[key+'_cero'].mean()
     return c,z,z/c
    a,b,c=calc(x);d,e,f=calc(y)
    c1=(a-d)*(c+f)*.5
    c2=(c-f)*(a+d)*.5
    assert abs(c1+c2-b+e)<1.e-12
    contributions.append(dict(estado=state,ms=ms,medida=key,cobertura_T=a,cobertura_W=d,activo_ponderado_T=c,activo_ponderado_W=f,
                  diferencia=b-e,parte_cobertura=c1,parte_positivo=c2))
  p=frame[state,5].copy();t=frame[state,15]
  q=m.to_frame()
  q['proporcion']=p.n/t.n
  for k in ('indice','tasa'):
   q[k+'_razon_sumas']=p[k+'_suma']/t[k+'_suma']
   q[k+'_resta']=p[k]-t[k]
   q[k+'_cero_resta']=p[k+'_cero']-t[k+'_cero']
  for key in q.columns[1:]:
   if key!='tasa_razon_sumas'and 'resta' not in key:assert q[key].between(0,1.00001).all()
   compare.append(dict(estado=state,**empirical(q,key)))
 for obj in [stats0,compare]:
  s=pd.DataFrame(obj)
  # Contrast for one outcome over two states and three thresholds. Also report full family.
  s['holm']=s.groupby('medida').p.transform(holm);s['holm_global']=holm(s.p)
  if obj is stats0:
   out(s,'meftah_umbral')
   print(s.query("estado=='reposo'")[['ms','medida','m_ap','m_wt','d','p','holm']].round(5).to_string(index=False),flush=True)
  else:
   out(s,'meftah_compara')
   print(s[['estado','medida','m_ap','m_wt','d','p','holm']].round(5).to_string(index=False),flush=True)
 out(contributions,'meftah_partes')
 return frame
def all0():
 cases,ps=denominator_checks()
 n=dict(cases)['s5'][0]
 assert all(np.array_equal(n,q[0])for label,q in cases if len(q)==1)
 truncation(n,ps)
 return parts(n)

def bounds(cases):
 u,names,ev,w=source()
 rows=[];xx=u.set_index('raton');idx=xx.index
 rats={k:t.groupby('raton').size().reindex(idx,fill_value=0).to_numpy() for k,t in ev.items()}
 total=rats[STATES[0],5]+rats[STATES[1],5]
 per=pd.concat({k:v.groupby(['raton','ses']).size() for k,v in ev.items()},axis=1).fillna(0)
 small=per.max(axis=1)
 minimum=small.groupby(level=0).sum().reindex(idx)
 mins=per.loc[:,[(s,5) for s in STATES]].max(axis=1).groupby(level=0).sum().reindex(idx)
 five=per.loc[:,[(s,5)for s in STATES]].sum(axis=1)
 # At least this many duplicates if a session has more reported rows than its minimal 15 ms capacity.
 mandatory=np.maximum(five-small,0).groupby(level=0).sum().reindex(idx)
 cond=total/(minimum.to_numpy()+mandatory.to_numpy()) # largest union fraction across all allowed session denominators
 cases=dict(cases)
 for g,p0 in [(True,.784),(False,.777)]:
  tag=xx.tg.values==g
  for key in ['siete','s5','sesiones','sesiones_hist']:
   n=cases[key];nm=len(n);aa=total[None,:]
   lo=np.maximum(rats[STATES[0],5],rats[STATES[1],5])/n
   hi=np.minimum(aa/n,1.)
   ok=(n>=minimum.to_numpy()).all(1)
   scores=hi[:,tag].mean(1)
   a=n[ok,:]
   info={}
   if len(a)>0:
    # Any extra capacity can accommodate another 5 ms row, until all 5 ms appearances are accounted for.
    hi_session=np.minimum(aa,a-minimum.to_numpy()+aa-mandatory.to_numpy())/a
    lo_session=mins.to_numpy()/a
    assert (hi_session<=hi[ok]+1e-10).all()and(hi_session>=lo_session-1.e-10).all()
    info.update(max_union_sesiones=hi_session[:,tag].mean(1).max(),min_union_sesiones=lo_session[:,tag].mean(1).min())
   rows.append(dict(tg=g,regla=key,referencia_texto=p0,soluciones=nm,total_grupo_min=n[:,tag].sum(1).min(),
     total_grupo_max=n[:,tag].sum(1).max(),min_union=lo[:,tag].mean(1).min(),max_union=scores.max(),
     margen=scores.max()-p0,capaces=int(sum(scores>=p0-.0005)),cota_sin_948_por_raton=np.minimum(aa/np.max(list(rats.values()),axis=0),1.)[:,tag].mean(),
     cota_sin_948_por_sesion=cond[tag].mean(),**info))
 out(rows,'meftah_union')
 print(pd.DataFrame(rows).round(5).to_string(index=False),flush=True)

def association(df):
 z=df.dropna()
 x=z.x.to_numpy(dtype=float);y=z.y.to_numpy(dtype=float)
 ix=z.tg.to_numpy(bool)
 a=np.column_stack([np.ones(len(z)),ix]);h=np.eye(len(z))-a@np.linalg.pinv(a)
 l=std(h@x);b=std(h@y)
 assert abs(l.sum())<1.e-7 and abs(b.sum())<1.e-7
 rng=np.random.default_rng(85508)
 lp=np.zeros((19999,len(z)))
 for k in (ix,~ix):
  lp[:,k]=l[k][np.argsort(rng.random((len(lp),int(k.sum()))),axis=1)]
 r=l@b
 loo=[]
 for j in range(len(x)):
  sel=np.arange(len(x))!=j
  p=np.eye(sel.sum())-a[sel]@np.linalg.pinv(a[sel])
  loo.append(std(p@x[sel])@std(p@y[sel]))
 rank=std(h@stats.rankdata(x))@std(h@stats.rankdata(y))
 return dict(ap=ix.sum(),wt=(~ix).sum(),sin_ajuste=std(x)@std(y),r=r,r_rangos=rank,
         min_loo=min(loo),max_loo=max(loo),p=(1+sum(abs(lp@b)>=abs(r)-1.e-11))/20000)
def inhibition(cases,ps):
 u,names,ev,w=source();n=dict(cases)['s5'][0]
 v,_,_,_=collect()
 cov=u.set_index('raton')[['tg','int_media','int_baja','pir_alta']]
 frame=parts(n)
 rows=[];support=[]
 for (s,ms),q in frame.items():
  for k in ['entrada','indice','tasa','indice_cero','tasa_cero']:
   t=cov[['tg','int_media']].rename(columns={'int_media':'x'}).copy()
   t['y']=q[k]
   r=association(t)
   rows.append(dict(estado=s,ms=ms,medida=k,**r))
 x=pd.DataFrame(rows)
 x['holm']=holm(x.p);out(x,'meftah_inhibicion')
 print(x.loc[x.ms==5].round(5).to_string(index=False),flush=True)
 shots=w.get_sheet_by_name('Figure S7').to_python();bundles={};effects=[]
 def note(df,name,cols):
  for col in cols:
   t=df.dropna(subset=[col]);rs=empirical(t,col)
   p=stats.ttest_ind(t.loc[t.tg,col],t.loc[~t.tg,col]).pvalue
   effects.append(dict(panel=name,**rs,porc=100*(rs['m_ap']/rs['m_wt']-1),p_t=p))
 for name,col in [('pv',0),('sst',11)]:
  data=[]
  for j in range(3,len(shots),8):
   id0,flag,age=shots[j][col:col+3]
   assert age.strip().startswith(('4 months','5 months'))and flag.endswith(('+/-','+/+'))
   p,adj,area,vol=shots[j+4][col+4:col+8]
   den=shots[j+1][col+8]
   assert p==sum(shots[j+i][col+4]for i in [1,2,3])and adj==p*12
   assert abs(den-adj/vol)<1.e-6
   data.append(dict(raton=id0.strip(),tg=flag.endswith('+/-'),densidad=den,positivas=p))
  t=pd.DataFrame(data);bundles[name]=t.set_index('raton')
  note(t,name,['densidad','positivas'])
 syn=w.get_sheet_by_name('Figure S8').to_python();info=[]
 columns=['vgat','gef','sinapsis','tam_vgat','tam_gef']
 for i in range(2,len(syn),3):
  id0,f=syn[i][:2]
  assert f.endswith(('+/-','+/+'))
  a=np.array([r[3:6]for r in syn[i:i+3]],float)
  orig=syn[i][6:]
  assert np.allclose(a.mean(0),orig[:3])
  info.append(dict(raton=id0.strip(),tg=f.endswith('+/-'),**dict(zip(columns,orig,strict=True))))
 t=pd.DataFrame(info)
 note(t,'S8',columns);bundles['S8']=t.set_index('raton')
 x=pd.DataFrame(effects);x['holm']=holm(x.p)
 out(x,'meftah_marcadores')
 print(x[['panel','medida','ap','wt','porc','p','p_t','holm']].round(5).to_string(index=False),flush=True)
 bundles['sesion']=cov;bundles['corrientes']=v.groupby('raton').tg.first().to_frame()
 for (k,t),(l,q) in itertools.combinations(bundles.items(),2):
  common=t.index.intersection(q.index)
  support.append(dict(serie1=k,serie2=l,primera=len(t),segunda=len(q),claves_iguales=len(common),
           grupos_iguales=sum(t.loc[common,'tg'].values==q.loc[common,'tg'].values)))
 out(support,'meftah_claves')
 print(pd.DataFrame(support).to_string(index=False),flush=True)
 hist=[]
 for k,z in ps.items():
  e=z.columns.to_numpy()
  mask=np.isfinite(z.to_numpy()).all(1)
  t=cov[['tg']].loc[z.index[mask]].copy()
  for delta in [0,-1] if e[0]==5 else [0]:
   cut=(25,40)if e[0]==5 else (1,5)
   i=(e>cut[0]+delta)&(e<=cut[1]+delta)
   t['media']=z[mask].loc[:,i].sum(axis=1)
   t['promedio_barras']=z[mask].values@e
   for f in (['media','promedio_barras'] if delta==0 else['media']):
    hist.append(dict(panel=k,offset=delta,**empirical(t,f)))
 hh=pd.DataFrame(hist);hh['holm']=holm(hh.p);out(hh,'meftah_barras')
 print(hh.query("medida=='media'")[['panel','offset','ap','wt','m_ap','m_wt','p','holm']].round(4).to_string(index=False),flush=True)
def main():
 verify();sets()
 cases,ps=denominator_checks();bounds(cases)
 n=dict(cases)['s5'][0];assert all(np.array_equal(n,q[0])for label,q in cases if len(q)==1)
 truncation(n,ps);inhibition(cases,ps)
if __name__=='__main__':main()
