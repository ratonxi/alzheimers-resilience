from glun_tejido import *
from noct_panel import NAMES,makepanel,check_formula,FOCUS,adjust,GLUT,DIRE
from base import holm,bh
from functools import lru_cache
import glun_tejido as glu0
from gvd_cognicion import mapped
RENAMES={'CCRN4L':'NOCT','C5orf33':'NADK2','C5ORF33':'NADK2','HSD17B8':'HSD17B8'}
REDOX=DIRE+['NADK','NADK2','NOCT_MACROD1','NOCT_mito','MACROD1_mito','GCLC','GCLM','GSS','GSR','SLC25A39','sintesis','NOCT_NADK2','SLC25A39_AFG3L2']
def assays(z,mt,area,cols,desc):
 z=z.rename(columns={i:j for i,j in RENAMES.items() if i in z and j not in z})
 y,v=makepanel(z,mt)
 assert y.columns.is_unique
 y=y.loc[:,y.std()>1.e-10]
 assert np.isfinite(y.values).all()
 cols.extend(dict(senal=k,area=area,presente=k in y,n=len(y),genes=z.shape[1]) for k in sorted(set(NAMES+REDOX)))
 desc.extend(dict(area=area,**r) for r in v)
 return y
def fit(d,y,ad,lot=True,tar='libre',perm=False):
 u=glu0.fac(d,y,ad,lot=lot,tar=tar)
 if not u:return []
 r=pd.DataFrame(u)
 check_formula(r)
 if perm:
  v,W,fr=cleanfit(d,ad,key=tar,lot=lot)
  for t in u:
   k=t['senal']
   if k in GLUT+DIRE+['NOCT_MACROD1','NOCT_mito','MACROD1_mito']:
    t.update(permute(y.loc[v.index,k].to_numpy(float),v[tar].to_numpy(float),W,v.groupby('lote').indices if lot else None,61220,19999))
 return u
def other():
 mt=set(path_mito().index);rows=[];cover=[];desc=[];j0=[]
 for year in [2026,2025,2022]:
  d,x,y=read_case(year)
  z=pd.concat([x,y],ignore_index=True)
  s=assays(z,mt,'ITG_'+str(year),cover,desc)
  p=s.iloc[:len(x)].set_axis(x.index);q=s.iloc[len(x):].set_axis(y.index)
  u=p-q.loc[p.index];v=d.loc[p.index]
  for grp in ['todos']+sorted(set(v.dx)):
   w=u if grp=='todos' else u.loc[v.dx.eq(grp)]
   for k in w:
    a=w[k].to_numpy()
    if np.max(abs(a))<=1.e-10:continue
    rows.append(dict(serie=year,grupo=grp,senal=k,**tp(a),mediana=np.median(a),p_wil=stats.wilcoxon(a).pvalue))
  tasks=[]
  if year==2026:tasks=[('MCI','AD','media'),('MCI','AD','diferencia'),('MCI','AD','placa'),('MCI','AD','vecina'),('Control','AD','vecina'),('Control','MCI','vecina')]
  if year==2025:tasks=[('Control',g,'vecina') for g in ['LOAD','EOAD','DS']]
  for f,z0,material in tasks:
   j=d[d.dx.isin([f,z0])].copy()
   j['libre']=j.dx.eq(f).astype(float)
   m={'placa':p,'diferencia':u,'media':(p+q.loc[p.index])/2,'vecina':q}[material]
   controls={'sin':[]}
   if year==2026:controls.update(basico=CORE0,tau=CORE0+['braak'],lesiones=CORE0+['braak','cerad','educ','lewy','tdp','arteriolas','macro','micro'])
   for how,c in controls.items():
    j0.extend(dict(serie=year,contraste=f+'_'+z0,material=material,modelo=how,**rr) for rr in fit(j,m,c,False))
  print('espacial',year,len(u),flush=True)
 for name,tab0 in [('placa',rows),('placa_dx',j0)]:
  g=pd.DataFrame(tab0);g['q']=bh(g.p.fillna(1));save(g,'noct_'+name)
 save(cover,'noct_local_cobre');save(desc,'noct_local_modulos')

def tissue():
 cov=[];desc=[];rows=[];control=[]
 for k in ALL_H:
  d,c,z,t,f=prim(k)
  y=assays(z,f['MC'],k,cov,desc)
  if 'NOCT' in y and 'Q9UK39' in t:
   assert np.allclose(y.NOCT,t['Q9UK39'])
  for g in REDOX:
   if g in y:control.append(dict(area=k,senal=g,abundancia=y[g].mean(),sd=y[g].std()))
  for how in ['local','cel_sin','celula','sinapsis','amplio','amplia_cs','con_post','mediana_global','externo','externo_pre','relacion']:
   if how not in c:continue
   pri=how=='cel_sin' and k in ['BA37','SMTG','BA6','banner','rosmap']
   a=fit(d,y,c[how],lot=k not in UW,perm=pri)
   rows.extend(dict(area=k,modelo=how,variable='libre',**rr) for rr in a)
  if 'reloj_incompleto' in y or 'reloj' in y:
   r='reloj' if 'reloj' in y else 'reloj_incompleto'
   dm=d.assign(ref_reloj=y[r])
   a=fit(dm,y.drop(columns=r),c['cel_sin']+['ref_reloj'],lot=k not in UW)
   rows.extend(dict(area=k,modelo='reloj',variable='libre',**rr) for rr in a)
  print(k,len(d),len(rows),flush=True)
 for num in [3,5]:
  d,z=syn_data(num)
  y=assays(z,set(path_mito().index),'P2_'+str(num),cov,desc)
  d=d.assign(pre1=z[[k for k in ['SYN1','SYN2','SYP','SNAP25','STXBP1','SYT1'] if k in z]].mean(axis=1),
     post1=z[[k for k in ['DLG4','SYNGAP1','CAMK2A','GRIA1','GRIA2','GRIN1','HOMER1'] if k in z]].mean(axis=1))
  for group in ['alta','baja','total','int']:
   cond=d.alta.eq(1) if group=='alta' else d.alta.eq(0) if group=='baja' else d.alta.notna()
   v0=d.loc[cond]
   adj0=['libre','alta'] if group=='int' else ['alta'] if group=='total' else []
   adj=['edad','mujer','educ','pmi','lesion']
   for how,cf0 in [('basico',adj),('pre',adj+['pre1']),('mas',adj+['pre1','post1']),('lesiones',adj+['lewy','tdp','macro','micro'])]:
    for k in (['int'] if group=='int' else ['libre','cog']):
     pri=group=='alta' and num==3 and how=='basico' and k=='libre'
     a=fit(v0,y.drop(columns=['pre','post'],errors='ignore') if how in ['pre','mas'] else y,adj0+cf0,tar=k,perm=pri)
     rows.extend(dict(area='P2_'+str(num)+'_'+group,modelo=how,variable=k,**rr) for rr in a)
  print('P2',num,len(rows),flush=True)
 r=pd.DataFrame(rows)
 sel=((r.area.isin(['BA37','SMTG'])&r.modelo.eq('cel_sin'))|(r.area.eq('P2_3_alta')&r.modelo.eq('basico')))&r.variable.eq('libre')
 for panel,genes,n in [('GSH',GLUT,9),('NOCT',['NOCT_mito','MACROD1_mito'],6)]:
  w=sel&r.senal.isin(genes)
  if w.any():
   adjust(r,w,panel,n)
   print(report(r[w],'area modelo senal n cambio cambio_li cambio_ls p p_perm '+panel+'_p',5))
 r['q']=bh(r.p.fillna(1))
 save(r,'noct_clinica');save(cov,'noct_cobertura');save(desc,'noct_modulos');save(control,'noct_disp')

def partialn():
 rows=[]
 for k in ALL_H:
  d,c,z,t,f=prim(k)
  if t.Q9UK39.count()<16 or 'NOCT' in z:continue
  if t.Q9UK39.std()<1.e-10:continue
  sel=t.index[t.Q9UK39.notna()]
  d=d.loc[sel].copy()
  z=z.loc[sel].assign(NOCT=t.loc[sel,'Q9UK39'])
  a,_=makepanel(z,f['MC'])
  y=a[[j for j in a.columns if j.startswith('NOCT') or j in ['mito','MACROD1','NADK2','sintesis','GSS','GSR','GCLC','GCLM','lipoyl','mtFAS','NADPH_mt','defensa_mt']]]
  for how in ['local','cel_sin','celula','sinapsis','amplio','amplia_cs','con_post','mediana_global','externo','externo_pre','relacion']:
   if how not in c:continue
   p=fit(d,y,c[how],lot=k not in UW,perm=how=='cel_sin')
   rows.extend(dict(area=k,modelo=how,variable='libre',**rr) for rr in p)
 if rows:save(rows,'noct_parcial')
def gwas():
 d=pd.read_parquet(C/'larga_intervalos.parquet')
 d['nuevo']=d.gen.replace(RENAMES)
 keep=d[d.nuevo.isin(NAMES)].copy()
 save(keep,'noct_trayectoria')
 g=[]
 for case in ['COGRES','COGRES_NC','GLOBALRES','GLOBALRES_NC']:
  f=tab(case,D.parent/'neuronas17'/'genetica')
  f['nuevo']=f.gen.replace(RENAMES)
  v=f[f.nuevo.isin(NAMES)].copy()
  g.append(v.assign(rasgo=case))
 save(pd.concat(g,ignore_index=True),'noct_genetica')
if __name__=='__main__':
 gwas()
 tissue()
 partialn()
 other()
