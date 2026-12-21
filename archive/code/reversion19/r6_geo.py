from r6_geo_in import *
from r6_doble import detect
from scipy.special import ndtri,ndtr
PRIMARY='SST VGF SLC32A1 GAD1 GAD2 NTRK2'.split()
ADDITIONAL='LHX6 GRIA1 GRIA2 RBFOX3'.split()
BASIC=PRIMARY+ADDITIONAL
GROUPS=['referencia','segura','BA9','SFG','1500','autores','capa','ancho','sin_ajuste']
def link(n):
 u=old(n)
 q=pd.read_parquet(file(n)); c=n==A46
 check(u,q,'counts_' if c else '')
 if c:
  y=pd.DataFrame(dict(i=u.id,dx=u.braak,region=u.reg,age=u.age,sex=u.sex.eq('M').astype(int),n=u.counts_n,g=u.genes,sel=u.ok,qc=u.qc,tc=u.tech,autor=u.authorS,cl=u.pred,mt=u.frac_mito))
  for mode in ['spliced','unspliced']:
   y[mode+'_n']=u[mode+'_n']
   for v in BASIC:
    if mode+'_'+v in u:y[mode+'_'+v]=u[mode+'_'+v]
  y['v2']=u.tech.eq('10X-Chr-V2').astype(float)
  y['v3']=u.tech.eq('10X-Chr-V3').astype(float)
  y['vis']=u.reg.eq('BA17').astype(float)
  y['pre']=u.reg.eq('BA7').astype(float)
 else:
  y=pd.DataFrame(dict(i=u.persona,dx=u.dx,region=u.region,n=u.n,g=u.g,sel=u.acepta,qc=u.qc,cl=u.pred,mt=u.mt))
  assert len(u)==len(q) and set(y.dx.unique())<={0,1,2,6}
 assert y.groupby('i',observed=True).dx.nunique().max()==1
 y=y.join(q.drop(columns='n'))
 return y
def cohort(t,n,mode):
 if n=='GSE147528': t=t[t.region==('SFG' if mode=='SFG' else 'EC')]
 if n==A46 and mode=='BA9':t=t[t.region=='BA9']
 t=t[t.qc].copy()
 if mode=='segura':t=t[t.sel]
 if mode=='1500':t=t[t.n.between(1500,15000)]
 c=n==A46
 mask=t.autor if c and mode=='autores' else t.cl.eq(0)
 f=t[mask].copy()
 minimum=10 if c else 5
 f=f[f.groupby('i',observed=True).dx.transform('size')>=minimum]
 f['bin']=np.floor(2*np.log2(f.n))
 cols=f.groupby('i',observed=True)
 d=cols.agg(x=('dx','first'),nuc=('SST','size'),dep=('n','median'),g=('g','median'),lib=('n','sum'),mt=('mt','median'))
 if c:
  d=d.join(cols[['age','sex','v2','v3','pre','vis']].mean())
  d['age']=d.age.fillna(d.age.median());d['spdep']=cols.spliced_n.median()
 d['caso']=d.x.eq(6 if n=='GSE147528' else 1);d['control']=d.x.eq(0)
 if c:d['caso']=d.x>=5;d['control']=d.x<=2
 # Todas las tasas y los recuentos se resumen por persona antes de relacionarlos con el estado.
 v=GENES if mode=='referencia' else BASIC
 counts=f[v].astype(float)
 g=counts.groupby(f.i,observed=True)
 m=g.sum(min_count=1)
 logexp=np.log1p(counts.div(f.n,axis=0)*1.e4).groupby(f.i,observed=True).mean()
 d=d.join(logexp.add_prefix('R_')).join(np.log2((m+.5).div(d.lib+1,axis=0)*1.e6).add_prefix('B_')).copy()
 if c:
  for v in BASIC:
   if v=='VGF':continue
   d['R_sp_'+v]=np.log1p(1.e4*f['spliced_'+v]/np.maximum(f.spliced_n,1)).groupby(f.i,observed=True).mean()
   d['R_un_'+v]=np.log1p(1.e4*f['unspliced_'+v]/np.maximum(f.unspliced_n,1)).groupby(f.i,observed=True).mean()
 m0=1500 if mode=='1500' else 1000
 for pref,depth in [('P',0),('D',m0)]:
  z=f[['i','bin']].copy()
  for a in BASIC:
   if f[a].isna().any():continue
   z[a]=detect(f.n,f[a],depth)
  z['cero']=1-detect(f.n,f.SST+f.VGF,depth)
  z['soloV']=1-z.SST-z.cero
  z['ambos']=z.VGF-z.soloV
  z['soloS']=z.SST-z.ambos
  assert z[['soloV','ambos','soloS']].min().min()>-1.e-7
  expected=1-z.groupby(['i','bin'],observed=True)[['SST','VGF']].transform('mean')
  z['exc']=z.cero-expected.SST*expected.VGF
  out=z.drop(columns='bin').groupby('i',observed=True).mean()
  d=d.join(out.add_prefix(pref+'_'))
 assert np.allclose(d.P_soloV+d.P_SST+d.P_cero,1.)
 aux=t.assign(neu=t.cl.lt(18).astype(float),sst=mask.astype(float)).groupby('i',observed=True)
 s=aux.agg(x=('dx','first'),nuc=('cl','size'),dep=('n','median'),n_sst=('sst','sum'),n_neu=('neu','sum'),g=('g','median'),mt=('mt','median'))
 s['caso']=s.x.eq(6 if n=='GSE147528' else 1);s['control']=s.x.eq(0)
 if c:
  s=s.join(aux[['age','sex','v2','v3','pre','vis']].mean())
  s['age']=s.age.fillna(s.age.median())
  s['caso']=s.x>=5;s['control']=s.x<=2
 s['F_qc']=s.n_sst/s.nuc;s['F_neuronas']=s.n_sst/s.n_neu.clip(lower=1)
 if c and mode=='autores':s=s.drop(columns='F_neuronas')
 return d,s
def component(df,cc):
 L=np.c_[np.ones(len(df)),df[cc].to_numpy(float)]
 i=np.linalg.matrix_rank(L)
 Q=np.eye(len(df))-L@np.linalg.pinv(L)
 assert np.allclose(Q@Q,Q,atol=1.e-8)
 return Q,len(df)-i-1
def unit(u):
 a=np.linalg.norm(u,axis=0)
 return np.divide(u,a,out=np.zeros_like(u),where=a>1.e-9)
def metric(t,k,z,mode,cols):
 # Producto normalizado por persona. Se controlan los grados de libertad perdidos al proyectar covariables.
 c=k==A46
 p=['dep']+(['age','sex'] if c else [])
 if c and mode in ['capa','ancho']:p+=['v2','v3','vis','pre']
 if mode=='ancho':p+=['mt','g']
 if mode=='sin_ajuste':p=[]
 if z=='spliced':p=['spdep' if x=='dep' else x for x in p]
 if len(t)<5 or t.x.nunique()<2 or len(cols)==0:return None
 R,df=component(t,p)
 if df<2:return None
 y=t[cols].to_numpy(float);x=t.x.to_numpy(float)
 ranks=stats.rankdata(y,axis=0)
 u=unit(R@stats.rankdata(x));w=unit(R@ranks)
 if np.linalg.norm(u)<.9:return None
 r=u@w
 raw=unit(stats.rankdata(x)-np.mean(stats.rankdata(x)))@unit(ranks-ranks.mean(axis=0))
 def calc(nu,rr):return np.clip(2*stats.t.sf(np.abs(rr)*np.sqrt(nu/np.maximum(1-rr**2,1.e-15)),nu),1.e-14,1.)
 p0=calc(len(t)-2,r);pa=calc(df,r)
 beta=np.ravel(x@R@y)/(x@R@x)
 assert t.caso.any() and t.control.any()
 m1=y[t.caso].mean(axis=0);m0=y[t.control].mean(axis=0)
 res=pd.DataFrame(dict(serie=k,modelo=mode,n=len(y),nucleos=t.nuc.sum(),casos=t.caso.sum(),controles=t.control.sum(),medida=cols,cov='+'.join(p),gl=df,media_casos=m1,media_controles=m0,cambio=m1-m0,b=beta,r=r,rho=raw,p=pa,p_inicial=p0,p_bruta=calc(len(t)-2,raw),varia=np.linalg.norm(w,axis=0)>.9))
 # Componentes para la prueba de sensibilidad de permutación y para el control de varianza por persona.
 return res,(u,w,R,cols,r)
def bounds(t,mode,n):
 rows=[];checks=[]
 assert n in SERIES and mode in GROUPS
 d,s=cohort(t,n,mode)
 for data,pfx in [(s,'F'),(d,'exp'),(d,'spliced')]:
  if pfx=='spliced' and n!=A46:continue
  if pfx=='F':tags=['F_']
  elif pfx=='exp':tags=['R_','B_','P_','D_']
  else:tags=['R_sp_']
  cols=[y for y in data.columns if any(y.startswith(k) for k in tags) and data[y].notna().all() and (pfx=='spliced' or not y.startswith(('R_sp_','R_un_')))]
  out=metric(data,n,pfx,mode,cols)
  if out is not None:rows.append(out[0]);checks.append(out[1])
 return pd.concat(rows,ignore_index=True),checks
def combine(d):
 rows=[]
 for (mode,feat),g in d.groupby(['modelo','medida']):
  w=g[g.varia]
  if len(w)<2:continue
  p=w.p.to_numpy();r=w.r.to_numpy();s=np.sqrt(w.n.to_numpy())
  zz=-np.sign(r)*ndtri(p/2)
  z=zz@s/np.linalg.norm(s);z0=zz.sum()/np.sqrt(len(zz))
  ii=~np.eye(len(zz),dtype=bool)
  loo=(ii@(s*zz))/np.sqrt(ii@(s*s))
  rows.append(dict(modelo=mode,medida=feat,k=len(w),n=w.n.sum(),nucleos=w.nucleos.sum(),inferior=int((w.cambio<0).sum()),r_neg=int((w.r<0).sum()),r_min=w.r.min(),r_max=w.r.max(),z=z,p=2*ndtr(-abs(z)),p_igual=2*ndtr(-abs(z0)),z_omitir_min=loo.min(),z_omitir_max=loo.max(),p_peor=np.max(2*ndtr(-abs(loo)))))
 x=pd.DataFrame(rows)
 for c,prefix in [('cuatro',['P_SST','P_VGF','P_soloV','P_exc']),('cuatro_d',['D_SST','D_VGF','D_soloV','D_exc']),('seis',['R_'+i for i in PRIMARY]),('seis_b',['B_'+i for i in PRIMARY]),('seis_d',['D_'+i for i in PRIMARY])]:
  m=x.medida.isin(prefix)
  x.loc[m,c]=x[m].groupby('modelo').p.transform(holm)
 x['familia']=x.medida.str[0]
 x['q_familia']=x.groupby(['modelo','familia']).p.transform(bh)
 return x
