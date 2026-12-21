"""Reanálisis de las tablas públicas de Selten et al., Nature 2025, doi.org/10.1038/s41586-025-08933-z."""
import numpy as np,pandas as pd,math,sys,re,itertools
from scipy import stats
from functools import lru_cache
from pathlib import Path
from python_calamine import CalamineWorkbook
D=Path(__file__).parent.resolve()
R=D/('replica' if (D/'tablas').is_dir() else 'res');R.mkdir(exist_ok=True)
def write(rows,name):
 m=pd.DataFrame(rows);m.to_csv(R/(name+'.tsv'),sep='\t',index=False,float_format='%.12g',lineterminator='\n');return m
def array(m,name):
 fn=f'PMC12222018__41586_2025_8933_MOESM{m}_ESM.xlsx'
 w=CalamineWorkbook.from_path(str(D/'fuentes'/fn));return w.get_sheet_by_name(name).to_python()
def holm(p):
 r=np.argsort(p);a=np.asarray(p)[r]*(len(p)-np.arange(len(p)))
 return np.minimum(1,np.maximum.accumulate(a)[np.argsort(r)])
def stat(arr,signs):
 a=[np.asarray(z,float) for z in arr]
 s=np.array(signs,float);m=np.array([v.mean() for v in a]);n=np.array([len(v) for v in a])
 v=np.array([w.var(ddof=1) for w in a])*s*s/n
 se=float(np.sqrt(v.sum()));b=float(m@s);nu=v.sum()**2/np.sum(v*v/(n-1))
 lim=stats.t.ppf(.975,nu)*se
 dl=[]
 for j,g in enumerate(a):dl.extend(b+s[j]*(g.mean()-g)/(len(g)-1))
 return dict(efecto=b,se=se,gl=nu,li=b-lim,ls=b+lim,p=stats.t.sf(abs(b/se),nu)*2,omitir_min=min(dl),omitir_max=max(dl))
def recalc():
 group=[];changes=[];tables={}
 for design,k,t in [('CNO',6,'4c'),('vehiculo',15,'ED8b')]:
  a=array(k,t)
  for j,name in enumerate(['shLacZ','shScg2','shVgf']):
   off=j*5
   dat=pd.DataFrame([row[off:off+4]+[row[15+j]] for row in a[8:] if row[off]!=''],columns=['animal','referencia','marcada','indice','cambio'])
   assert dat.animal.is_unique and np.allclose(dat.marcada/dat.referencia,dat.indice)
   assert np.allclose((dat.indice-1)*100,dat.cambio)
   # Verificación de las celdas que alimentan ambos gráficos de barras.
   eb=array(15,['ED8d','ED8f','ED8h'][j]);offset=4 if design=='CNO' else 0
   sec=pd.DataFrame([r[offset:offset+3]for r in eb[8:]if r[offset]!=''],columns=dat.columns[:3])
   assert sorted(dat.animal)==sorted(sec.animal)
   assert np.allclose(dat.set_index('animal').loc[sec.animal,['referencia','marcada']].values,sec[['referencia','marcada']].values.astype(float))
   dat['log']=np.log(dat.indice);dat['dif']=dat.marcada-dat.referencia
   tables[design,name]=dat
   group.append(dict(estado=design,marca=name,n=len(dat),media=dat.cambio.mean(),sem=dat.cambio.sem(),alza=int((dat.cambio>0).sum()),p_cero=stats.ttest_1samp(dat.cambio,0).pvalue,p_pareada=stats.ttest_rel(dat.marcada,dat.referencia).pvalue))
 assert len(set.union(*(set(x.animal) for x in tables.values())))==sum(len(v) for v in tables.values())
 for name in ['shScg2','shVgf']:
  a=tables['CNO',name];b=tables['CNO','shLacZ'];c=tables['vehiculo',name];d=tables['vehiculo','shLacZ']
  for what in ['cambio','log','dif']:
   v=[x[what].to_numpy() for x in [a,b,c,d]]
   for k,i,s in [('activadas',[0,1],[1,-1]),('vehiculo',[2,3],[1,-1]),('interaccion',[0,1,2,3],[1,-1,-1,1]),('activacion',[0,2],[1,-1])]:
    obj=stat([v[t] for t in i],s)
    if k=='activadas':
     obj['p_media_fija']=stats.ttest_1samp(v[0],v[1].mean()).pvalue
     obj['p_var_comun']=stats.ttest_ind(v[0],v[1],equal_var=True).pvalue
    changes.append(dict(marca=name,escala=what,contraste=k,**obj))
  z=pd.concat([x.assign(est=i in [0,1],interv=i in [0,2]) for i,x in enumerate([a,b,c,d])],ignore_index=True)
  W=np.c_[np.ones(len(z)),z.est,z.interv,z.est&z.interv,z.referencia].astype(float)
  bb=np.linalg.pinv(W);r=z.marcada.to_numpy();b=bb@r
  res=(r-W@b)/(1-np.diag(W@bb));se=np.linalg.norm(res*bb[3]);df=len(z)-5
  e=stats.t.ppf(.975,df)*se
  changes.append(dict(marca=name,escala='covariable',contraste='interaccion',efecto=b[3],se=se,li=b[3]-e,ls=b[3]+e,p=2*stats.t.sf(abs(b[3]/se),df),gl=df))
 f=pd.DataFrame(changes);f['holm2']=f.groupby(['escala','contraste']).p.transform(holm)
 g=write(group,'r6_pv_densidad');write(f,'r6_pv_interaccion')
 print(g.round(6).to_string(index=False),flush=True)
 print(f[f.escala=='cambio'].round(6).to_string(index=False),flush=True)
 # Fig. 4f, potencial etiqueta repetida.
 a=array(6,'4f')
 arms=[]
 for j in [0,1]:
  ix=j*5
  ef=pd.DataFrame([r[ix:ix+4] for r in a[7:] if r[ix]!=''],columns=['animal','ref','marcada','indice'])
  assert np.allclose(ef.marcada/ef.ref,ef.indice)
  b=array(16,['ED9e','ED9g'][j])
  assert np.allclose(np.array([r[1:3] for r in b[6:]],float),ef[['ref','marcada']])
  arms.append(ef)
 u,v=arms
 assert u.animal.nunique()==4 and v.animal.nunique()==5
 data=[];ii=np.flatnonzero(u.animal.duplicated(keep=False))
 for lbl,t in [('filas',u),('promedio',u.groupby('animal').mean(numeric_only=True)),('sin_1',u.drop(ii[0])),('sin_2',u.drop(ii[1]))]:
  for what in ['cambio','log','dif']:
   fun={'cambio':lambda q:(q.indice-1)*100,'log':lambda q:np.log(q.indice),'dif':lambda q:q.marcada-q.ref}[what]
   xa=fun(t).values;xb=fun(v).values
   data.append(dict(control=lbl,escala=what,n0=len(xa),n1=len(xb),media0=xa.mean(),media1=xb.mean(),**stat([xb,xa],[1,-1]),p_var_comun=stats.ttest_ind(xa,xb,equal_var=True).pvalue))
 o=write(data,'r6_pv_suficiencia')
 print(o[o.escala=='cambio'].round(5).to_string(index=False),flush=True)
def partitions(n,k=4):
 def rec(t,used):
  if len(t)==n:
   if used==k:yield t
   return
  if len(t)+k-used>n:return
  for x in range(min(k,used+1)):yield from rec(t+[x],max(used,x+1))
 return np.array(list(rec([0],1)),dtype=int)
@lru_cache(None)
def parts(n):
 p=partitions(n)
 assert len(p)=={7:350,9:7770,10:34105}[n]
 return p
def minmean(x,m):
 # Un máximo posible usa m-1 individuos con una observación, las mayores; el resto se promedia.
 n=len(x);assert 0<m<=n
 u=np.sort(x)
 return np.array([(u[:m-1].sum()+u[m-1:].mean())/m,(u[n-m+1:].sum()+u[:n-m+1].mean())/m])
def solve(x,date,mode):
 if mode=='libre':return minmean(x,4)
 ds=sorted(set(date));a=[]
 for k in itertools.product(range(1,5),repeat=len(ds)):
  if sum(k)!=4:continue
  if any(k[i]>(date==d).sum() for i,d in enumerate(ds)):continue
  if mode=='fecha':a.append(sum(m*minmean(x[date==d],m) for m,d in zip(k,ds))/4)
  else:
   levels=[]
   for m,d in zip(k,ds):
    v=x[date==d]
    y=[sum(z.mean() for z in np.split(v,cut)) for cut in itertools.combinations(range(1,len(v)),m-1)]
    levels.append([min(y),max(y)])
   a.append(np.sum(levels,axis=0)/4)
 v=np.array(a);return np.r_[v[:,0].min(),v[:,1].max()]
def assign(x,date,mode):
 p=parts(len(x))
 if mode!='libre':
  keep=np.ones(len(p),bool)
  for i,t in enumerate(date):
   other=p[:,date!=t];keep&=np.all(other!=p[:,i,None],axis=1)
  if mode=='contigua':keep&=np.all(np.diff(p,axis=1)>=0,axis=1)
  p=p[keep]
 v=np.stack([(a@x)/a.sum(axis=1) for a in [p==k for k in range(4)]],axis=1)
 m=v.mean(axis=1)
 assert np.allclose(solve(x,date,mode),[m.min(),m.max()])
 return v

def activity():
 data={};days={}
 for key,a in [('exc','ED9i'),('inh','ED9k'),('par','ED9n')]:
  u=array(16,a)
  for j in [0,1]:
   pos=j*(3 if key=='par' else 4)
   v=[r[pos:] for r in u[6:]if r[pos]!='']
   day=np.array([re.search(r'2023_(\d\d_\d\d)',r[0])[1] for r in v])
   if (j,key=='par') in days:assert np.array_equal(days[j,key=='par'],day)
   days[j,key=='par']=day
   for i,x in enumerate(['PPR'] if key=='par' else [key+'_amplitud',key+'_frecuencia']):
    data.setdefault(x,[]).append(np.array([r[i+1]for r in v],float))
 for j in [0,1]:
  a=array(16,'ED9l')
  v=np.array([r[j*4:j*4+3]for r in a[6:]if r[j*4]!=''],float)
  assert np.allclose(v[:,0]/v[:,:2].sum(axis=1),v[:,2])
  for k,key in enumerate(['integrada_E','integrada_I','E_total']):data.setdefault(key,[]).append(v[:,k])
 out=[];ranges=[];notes=[]
 for name,(u,v) in data.items():
  dn0=days[0,name=='PPR'];dn1=days[1,name=='PPR']
  assert len(dn0)==len(u) and len(dn1)==len(v)
  test=stat([v,u],[1,-1]);margin=stat([v,u],[1,-1.2])
  out.append(dict(variable=name,n0=len(u),n1=len(v),control=u.mean(),sem0=stats.sem(u),vgf=v.mean(),sem1=stats.sem(v),pct=100*(v.mean()/u.mean()-1),**test,p_filas=stats.ttest_ind(u,v,equal_var=True).pvalue,contra_20_li=margin['li'],contra_20_ls=margin['ls']))
  for mode in ['libre','fecha','contigua']:
   a=assign(u,dn0,mode);b=assign(v,dn1,mode);x=a.mean(axis=1);y=b.mean(axis=1)
   rec=dict(variable=name,modo=mode,fechas0=len(set(dn0)),fechas1=len(set(dn1)),repartos0=len(x),repartos1=len(y),control_min=x.min(),control_max=x.max(),vgf_min=y.min(),vgf_max=y.max(),dif_min=y.min()-x.max(),dif_max=y.max()-x.min())
   if min(x)>0:
    rec.update(pct_min=100*(min(y)/max(x)-1),pct_max=100*(max(y)/min(x)-1))
   # Dos asignaciones concretas que dan las medias extremas.
   for ix,iy,case in [(x.argmin(),y.argmax(),'mayor'),(x.argmax(),y.argmin(),'menor')]:
    conf=stat([b[iy],a[ix]],[1,-1.2])
    rec['lim20_'+case+'_li']=conf['li'];rec['lim20_'+case+'_ls']=conf['ls']
   if len(a)*len(b)<=2.e6:
    X=x[None,:];Y=y[:,None];A=a.var(axis=1,ddof=1)[None,:]/4;B=b.var(axis=1,ddof=1)[:,None]/4
    for scale,k in [(1.,'dif'),(1.2,'mas20')]:
     d=Y-X*scale
     s=B+scale**2*A
     df=s**2/((B**2+scale**4*A**2)/3)
     step=np.sqrt(s)*stats.t.ppf(.975,df)
     rec[k+'_ic_min']=(d-step).min();rec[k+'_ic_max']=(d+step).max()
     rec[k+'_ic_cruza']=int(((d-step<=0)&(d+step>=0)).any())
   ranges.append(rec)
 u=write(out,'r6_pv_funcion');v=write(ranges,'r6_pv_reparto')
 print(u[['variable','n0','n1','control','sem0','vgf','sem1','pct','p_filas','p','contra_20_li','contra_20_ls']].round(5).to_string(index=False),flush=True)
 print(v[v.modo.ne('libre')][['variable','modo','repartos0','repartos1','dif_min','dif_max','pct_min','pct_max','dif_ic_cruza','mas20_ic_cruza']].round(4).to_string(index=False),flush=True)
if __name__=='__main__':recalc();activity()
