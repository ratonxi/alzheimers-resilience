from ndu_panel import *
from itg_fondo import group_fit
from sea_matriz import massfit
from scipy.special import stdtr
EXTRA_N=['HNRNPR','GRHPR','NDUFS4','CI','Q4','Q3','N3','S8_QA','Q4_vs','Q3_vs','S8_ar','S8_med','S8_ars','S8_N','S8_CI23']
def add_n(x,ann,pre,full=True):
 t=x.copy();t.columns=ann.uniprot
 z,ref=n_measures(t,full=full,allow=not full)
 if 'NDUFS8' not in z:return z
 norm=ann.gen
 for label,pat in [('II','^SDH[ABCD]$'),('III','^UQCR|^CYC1$'),('IV','^COX[45678]'),('V','^ATP5')]:
  use=ann.uniprot[norm.str.contains(pat,regex=True,na=False)].tolist()
  all0=t[use].dropna(axis=1)
  if all0.shape[1]>=2:
   z['C'+label]=all0.mean(axis=1)
   z['S8_C'+label]=z.NDUFS8-z['C'+label]
 for s in ['PRE','VGF','GFAP','mediana','calidad','neuronal','MAPT','APP','PLD3','mielina','flip','traza','SYP']:
  if s in pre:z[s]=pre[s]
  elif (norm==s).sum()==1:z[s]=x[ann.index[norm.eq(s)][0]]
  if s in z and s not in ['calidad','mediana']:z['S8_'+s]=z.NDUFS8-z[s]
 return z
@lru_cache(None)
def map_n(year):
 d,pa,nb,_=tables(year)
 if year==2026:
  _,a,b,r,_=inputs()
  for z in [a,b]:assert d.index.equals(z.index)
 else:
  _,a,b,r,_=(eo25 if year==2025 else eo22)()
 a=a.loc[d.alta].copy()
 x=add_n(a,r,pa,year!=2022)
 y=add_n(b,r,nb,year!=2022)
 # Use only shared entries. Plaque tissue exists only for those with pathology.
 cols=x.columns.intersection(y.columns)
 return d.copy(),x[cols],y[cols]
def groups0(yr,d):
 if yr==2026:
  return [('AD_MCI',d.alta,'dem'),('AD_control',~d.dx.eq('MCI'),'dem'),('MCI_control',~d.dx.eq('AD'),'mci')]
 if yr==2025:
  return [(name+'_control',d.dx.isin([name,'Control']),'dem') for name in ['LOAD','EOAD','DS']]+[('todas_control',pd.Series(True,index=d.index),'dem')]
 return [('EOAD_DS',d.alta,'dem')]
def run():
 stats0=[];limits=[];models=[];cov=[];chk=[]
 for year in [2026,2025,2022]:
  d,x,y=map_n(year)
  if year==2022:d['dem']=d.dx.eq('EOAD').astype(float)
  print(year,x.shape,y.shape,flush=True)
  cut=x-y.loc[x.index]
  for name in x:
   cov.append(dict(serie=year,senal=name,n=x[name].count(),m=y[name].count(),todo_x=len(x),todo_y=len(y)))
  for name in list(d.loc[d.alta,'dx'].drop_duplicates())+['todas']:
   sel=d.index[d.alta if name=='todas' else d.dx.eq(name)]
   for g in x:
    r=pa_test(x.loc[sel,g],y.loc[sel,g])
    if r:stats0.append(dict(serie=year,grupo=name,senal=g,**r))
  for k,ok,status in groups0(year,d):
   sub=d[ok].copy()
   for tejido,data in [('placa',x),('vecina',y),('enriquecimiento',cut)]:
    if 'control' in k and tejido!='vecina':continue
    ix=sub.index.intersection(data.index);t=sub.loc[ix].copy()
    f=data.loc[ix].dropna(axis=1)
    if not len(f.columns):continue
    levels=[('sin',[])]
    if year==2026:
     plain=CORE0 if k=='AD_MCI' else CORE0[:-1]
     levels+=[('base',plain),('otras',plain+['macro','micro','tdp','arteriolas','lewy','caa']),
      ('PRE',plain+['PRE']),('carga',plain+['braak','cerad']),('tecnico',plain+['mediana','calidad']),
      ('neuronal',plain+['neuronal','GFAP','mielina']),('APP',plain+['APP','MAPT']),('VGF',plain+['VGF','PRE','GFAP'])]
    for model,adj in levels:
     if not set(adj)<=set(f)|set(t):continue
     names=[g for g in f if g not in adj and (g in CAND+EXTRA_N or model in ['sin','base'])]
     a=t.join(f)
     rank=massfit(a,names,status,adj,True)
     if not len(rank):
      # Variables of the panel are occasionally constant within a profile. Omit only those.
      if len(t)>=len(adj)+14:chk.append(dict(serie=year,grupo=k,modelo=model,tejido=tejido,n=len(t)))
      continue
     for code,col in [('b','cambio'),('li','cambio_li'),('ls','cambio_ls')]:rank[col]=100*np.expm1(rank[code]*np.log(2))
     models.append(rank.assign(serie=year,grupo=k,tejido=tejido,modelo=model))
   # Bounds are exact for the individual log ratios and a valid envelope for a ratio in which all components can vary
   # only if the total of a panel, or an extremum over each member separately, is used. Do not equate the endpoint
   # of a geometric denominator with a tight maximum over mixtures. S8_CI is evaluated separately below.
   for name in CAND+EXTRA_N:
    if name not in x:continue
    f=sub.join(x[name].rename('x')).join(y[name].rename('y'))
    f.loc[~f.alta,'x']=f.loc[~f.alta,'y'];f=f.dropna(subset=['x','y'])
    plus=f[status].eq(1)
    if min(plus.sum(),(~plus).sum())<3:continue
    mx=f[['x','y']].max(axis=1);mn=f[['x','y']].min(axis=1)
    high=mx[plus].mean()-mn[~plus].mean();low=mn[plus].mean()-mx[~plus].mean()
    bound=dict(serie=year,grupo=k,senal=name,n1=plus.sum(),n0=(~plus).sum(),minimo=100*np.expm1(low*np.log(2)),maximo=100*np.expm1(high*np.log(2)),
     p=stats.ttest_ind(mx[plus],mn[~plus],equal_var=False,alternative='less').pvalue,norden=(mx[plus].to_numpy()[:,None]<mn[~plus].to_numpy()).mean())
    limits.append(bound)
 a=pd.concat(models,ignore_index=True);a['q_global']=bh(a.p)
 z=pd.DataFrame(stats0);z['q_global']=bh(z.p)
 save(z,'ndu_local');save(a,'ndu_diagnostico');save(limits,'ndu_extremos');save(cov,'ndu_cobertura')
 p=a[a.senal.isin(CAND+['CI','HNRNPR','GRHPR','Q3','S8_QA','S8_ar','S8_PRE','S8_VGF'])&(a.modelo.eq('base')|a.serie.eq(2025)&a.modelo.eq('sin'))&a.grupo.isin(['AD_MCI','MCI_control','AD_control','LOAD_control','EOAD_control','DS_control'])]
 print('sin estimar',len(chk),chk[:2])
 print(p[p.tejido.eq('vecina')].pivot(index='senal',columns='grupo',values='cambio').round(2).to_string())
 print(report(pd.DataFrame(limits).query("grupo in ['AD_MCI','LOAD_control'] and senal in ['NDUFS8','S8_CI','S8_QA','S8_ar','S8_GR','S8_HR','S8_S4']"),'grupo senal n1 n0 minimo maximo p norden',5))
if __name__=='__main__':run()
