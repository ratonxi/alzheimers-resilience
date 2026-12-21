from cv_tecnica_placa import *
from razon_composicion import REFS
from gvd_cognicion import mapped,genes,accessions,ALL_H,partial,permute
PANEL=['GRIN1','GRIN2A','GRIN2B','GRIN3A','HOMER1','HOMER2','SHANK2','SHANK1','DLG4','DLG3','GRIA1','GRIA2','CAMK2A','SYNGAP1','GRIP1','NPTX2','SYN1','SYP']
PRIMARY=['GRIN1_HOMER1','GRIN1_SHANK2']
def mat(z):
 r=[g for g in PANEL if g in z]
 idx=[c for c in r if c in ['HOMER1','HOMER2','SHANK2','DLG4','DLG3','SYNGAP1','SHANK1']]
 pre=[c for c in z if c in ['SYT1','SYN1','SYN2','SYP','STXBP1','SNAP25']]
 posts=[c for c in idx if c not in ['HOMER1','SHANK2']]
 t={g:z[g] for g in r}
 t.update({'presin':z[pre].mean(axis=1),'posresto':z[posts].mean(axis=1),'fondo':z[[c for c in z if c not in r and c not in pre]].mean(axis=1)})
 y=t.copy()
 for g in r:
  for c in ['HOMER1','HOMER2','SHANK2','DLG4','GRIA2','GRIN2B','posresto','presin','fondo']:
   if c!=g and c in t and (c in ['presin','fondo','posresto'] or g in ['HOMER1','SHANK2','GRIN1','GRIN2A','GRIN2B','GRIA1','GRIA2']):
    y[g+'_'+c]=t[g]-t[c]
 if 'GRIN2B' in t:
  y['N1_N2B_media']=(z.GRIN1+z.GRIN2B)/2
  for term in ['HOMER1','SHANK2','DLG4','presin','posresto','GRIA2']:
   if term in t:y['N1_N2B_media_'+term]=y['N1_N2B_media']-t[term]
 vec=pd.DataFrame(y)
 assert np.isfinite(vec.values).all() and (vec.std()>1.e-10).all()
 return vec
def fac(d,y,ad,lot=True,tar='libre',perm=False):
 res=[]
 h=cleanfit(d,ad,key=tar,lot=lot)
 if h is None:return []
 v,W,fr=h;Y=y.loc[v.index];l=v[tar].to_numpy(dtype=float)
 r=run_matrix(Y.to_numpy(),l,W)
 r2=run_matrix(Y.rank().to_numpy(),l,W)
 for i,k in enumerate(Y):
  t=r.iloc[i]
  a=dict(senal=k,n=len(v),n1=int(l.sum()) if tar in ('libre','int') else np.nan,frac=fr,gl=len(v)-W.shape[1]-1,**routine(t,None),r_rango=r2.r.iloc[i],p_rango=r2.p.iloc[i])
  if tar not in ('libre','int'):
   for name in ['cambio','cambio_li','cambio_ls']:a[name]=np.nan
  if perm and k in PRIMARY:
   a.update(permute(Y[k].values,l,W,v.groupby("lote").indices if lot else None,14781,9999))
  res.append(a)
 b=r.b.set_axis(Y.columns)
 for name in PRIMARY:
  if name in b:
   g1,g2=name.split('_')
   assert abs(b[name]-b[g1]+b[g2])<1.e-10
 return res
def locations():
 rows=[];gr=[];reform=[]
 for year in [2026,2025,2022]:
  d,x,y=read_case(year)
  z=pd.concat([x,y],ignore_index=True)
  s=mat(z)
  p=s.iloc[:len(x)].set_axis(x.index);q=s.iloc[len(x):].set_axis(y.index)
  u=p-q.loc[p.index];v=d.loc[p.index]
  for grp in ['todos']+sorted(set(v.dx)):
   w=u if grp=='todos' else u.loc[v.dx.eq(grp)]
   for k in w:
    a=w[k].to_numpy()
    r=tp(a)
    om=(sum(a)-a)/(len(a)-1)
    rows.append(dict(serie=year,grupo=grp,senal=k,**r,mediana=np.median(a),om_min=om.min(),om_max=om.max(),p_wil=stats.wilcoxon(a).pvalue))
  ref=[c for c in z if c not in PANEL]
  S=z[ref].std(1);m=z[ref].mean(axis=1)
  averages=np.sort(z.values,axis=1).mean(0)
  quant=pd.DataFrame(np.interp(z.rank(axis=1)-1,np.arange(z.shape[1]),averages),index=z.index,columns=z.columns)
  for label,ar in [('ordinal',z.rank(axis=1,pct=True)),('normalizada',z.sub(m,axis=0).div(S,axis=0)*S.mean()),('cuantiles',quant)]:
   t=mat(ar)
   a=t.iloc[:len(x)].set_axis(x.index)-t.iloc[len(x):].set_axis(y.index).loc[x.index]
   for k in a:
    w=a[k].values;se=stats.sem(w)
    reform.append(dict(serie=year,tipo=label,senal=k,n=len(w),b=w.mean(),se=se,p=stats.ttest_1samp(w,0).pvalue,positivos=sum(w>0)))
  tasks=[]
  if year==2026:
   tasks=[('MCI','AD','media'),('MCI','AD','diferencia'),('MCI','AD','placa'),('MCI','AD','vecina'),('Control','AD','vecina'),('Control','MCI','vecina')]
  if year==2025:tasks=[('Control',g,'vecina') for g in ['LOAD','EOAD','DS']]
  for f,z0,material in tasks:
   j=d[d.dx.isin([f,z0])].copy()
   j['libre']=j.dx.eq(f).astype(float)
   m={'placa':p,'diferencia':u,'media':(p+q.loc[p.index])/2,'vecina':q}[material]
   controls={'sin':[]}
   if year==2026:controls.update(basico=CORE0,tau=CORE0+['braak'],lesiones=CORE0+['braak','cerad','educ','lewy','tdp','arteriolas','macro','micro'])
   for how,c in controls.items():
    gr.extend(dict(serie=year,contraste=f+'_'+z0,material=material,modelo=how,**rr) for rr in fac(j,m,c,False))
  print('espacial',year,len(u),flush=True)
 a,b,c=map(pd.DataFrame,[rows,gr,reform])
 sel=a.grupo.eq('todos')&(a.senal.eq(PRIMARY[0])|(a.senal.eq(PRIMARY[1])&a.serie.eq(2026)))
 assert sel.sum()==4
 for col in ['p','p_signo','p_wil']:a.loc[sel,'holm4_'+col]=holm(a.loc[sel,col])
 for nm,t in [('placas',a),('local',b),('normas',c)]:
  t['q']=bh(t.p.fillna(1));save(t,'glu_'+nm)
 print(report(a[sel],'serie senal n positivos cambio cambio_li cambio_ls p p_signo holm4_p holm4_p_signo',6))
def clinics():
 v=accessions()
 base0=['Neuro','Astro','Oligo','Micro','Vaso','Pre']
 for k in base0:
  assert not set(v.reindex(REFS[k]).dropna())&{'GRIN1','HOMER1','SHANK2'}
 rows=[];cov=[]
 for k in ALL_H:
  d,c,z,t,f=prim(k)
  y=mat(z)
  sr=getgenes(k)[1]
  for g in PANEL:
   cov.append(dict(area=k,gen=g,n=len(y),presente=g in z,ac=' '.join(sr.index[sr==g])))
  for how in ['local','cel_sin','celula','sinapsis','amplio','amplia_cs','mediana_global','externo','externo_pre','relacion']:
   if how not in c:continue
   pri=how=='cel_sin' and k in ['BA37','SMTG']
   a=fac(d,y,c[how],lot=k not in UW,perm=pri)
   rows.extend(dict(area=k,modelo=how,variable='libre',**rr) for rr in a)
  print('tejido',k,len(d),len(rows),flush=True)
 for num in [3,5]:
  d,z=syn_data(num)
  y=mat(z)
  d=d.assign(pre=y.presin,post=y.posresto)
  for group in ['alta','baja','total','int']:
   cond=d.alta.eq(1) if group=='alta' else d.alta.eq(0) if group=='baja' else d.alta.notna()
   v0=d.loc[cond]
   adj0=['libre','alta'] if group=='int' else ['alta'] if group=='total' else []
   adj=['edad','mujer','educ','pmi','lesion']
   for how,cf0 in [('basico',adj),('pre',adj+['pre']),('mas',adj+['pre','post']),('lesiones',adj+['lewy','tdp','macro','micro'])]:
    for k in (['int'] if group=='int' else ['libre','cog']):
     pri=group=='alta' and num==3 and how=='basico' and k=='libre'
     a=fac(v0,y,adj0+cf0,tar=k,perm=pri)
     rows.extend(dict(area='P2_'+str(num)+'_'+group,modelo=how,variable=k,**rr) for rr in a)
 r=pd.DataFrame(rows)
 sel=((r.area.isin(['BA37','SMTG'])&r.modelo.eq('cel_sin'))|(r.area.eq('P2_3_alta')&r.modelo.eq('basico')))&r.senal.isin(PRIMARY)&r.variable.eq('libre')
 assert sel.sum()==6 and r.loc[sel,'p_perm'].notna().all()
 for c in ['p','p_perm','p_rango']:r.loc[sel,'holm6_'+c]=holm(r.loc[sel,c])
 r['q']=bh(r.p.fillna(1));save(r,'glu_clinica');save(cov,'glu_enlace')
 print(report(r[sel],'area senal n cambio cambio_li cambio_ls p p_perm holm6_p',5))
if __name__=='__main__':locations();clinics()
