from r6_nppc_lee import *
from r6_nppc_sea_lee import get2,USES,V3,HT,MULTI,grouped,join0,massfit,ANAT,BASE_SEA,clin,STEMS
from r6_dentro import fit
T0=['NPPC','NPPC_VGF']
PRI='NPPC EXTL2 ZZZ3 SENP5 UNC5C CRHR2 ENSG00000274253.6 VGF SCG2 SCG3 SST GAD1 GAD2 PVALB SLC32A1 LHX6 NRN1 NPTXR NPTX2'.split()
AUX='NPPA NPPB NPR1 NPR2 NPR3 FURIN CORIN MME PRKG1 PRKG2 PDE2A PDE5A PDE9A KCNIP1 GABRG1 COL15A1 CLMN MEPE RELN LAMP5 TAC1 TAC3 ERBB4 PDE4B PDE4D SV2A CHGA CHGB CPE PCSK1 PCSK2'.split()
PANEL=PRI+AUX
def derive(x):
 x=x.copy()
 for g in ['VGF','SCG2','PVALB','GAD1','GAD2','LHX6','CHGA','NPTXR','SST','NRN1','EXTL2']:
  if g in x:x['NPPC_'+g]=x.NPPC-x[g]
 if 'VGF' in x and 'SCG2' in x:x['VGF_SCG2']=x.VGF-x.SCG2
 return x
def geo4():
 rows=[];obs=[]
 for n in SERIES[1:]:
  t=link(n);u=pd.read_parquet(feat(n))
  assert np.array_equal(u.n,t.n) and np.array_equal(u.SST,t.SST)
  t=t.join(u.drop(columns=t.columns.intersection(u.columns)))
  for name,typ in [('Pvalb',1),('Sst',0),('L23-IT',9),('Vip',2),('Lamp5',3),('L4-IT',10)]:
   for mode in ['principal','segura','1500','SFG','simple','calidad','uno','diez','c20']:
    z=t[t.qc & t.cl.eq(typ)]
    if n=='GSE147528':z=z[z.region.eq('SFG' if mode=='SFG' else 'EC')]
    if mode=='segura':z=z[z.sel]
    if mode=='1500':z=z[z.n.between(1500,15000)]
    m={'diez':10,'c20':20}.get(mode,5);z=z[z.groupby('i',observed=True).dx.transform('size')>=m]
    if not len(z):continue
    g=z.groupby('i',observed=True)
    y=g.agg(nuc=('n','size'),x=('dx','first'),lib=('n','sum'),dep=('n','median'),g=('g','median'),mt=('mt','median'))
    r=g[PANEL].sum(min_count=1).dropna(axis=1)
    if 'NPPC' not in r:continue
    c=1 if mode=='uno' else .5
    log=derive(np.log2((r+c).div(y.lib+1,axis=0)*1.e6))
    if mode=='principal':
     for g1 in r:
      obs.append(dict(serie=n,clase=name,medida=g1,n=len(r),nuc=len(z),mediana=r[g1].median(),lecturas=r[g1].sum(),detectan=int((r[g1]>0).sum()),n_pos=int((z[g1]>0).sum())))
    cc=['dep','mt','g'] if mode=='calidad' else [] if mode=='simple' else ['dep']
    rows.extend(fit(y.join(log),cc,list(log),n,mode,name,'estadio'))
    if mode=='principal':
     for layer,extra in [('frecuencia',z[PANEL].gt(0)),('log1p',np.log1p(z[PANEL].div(z.n,axis=0)*1.e4))]:
      e=extra.groupby(z.i,observed=True).mean().dropna(axis=1)
      rows.extend(fit(y.join(e),cc,list(e),n,layer,name,'estadio'))
  print(n,len(rows),flush=True)
 a=pd.DataFrame(rows);save(a,'r6_np_geo');save(obs,'r6_np_cobertura')
 result=[]
 for cl,j in a.groupby('clase'):
  b=combine(j);result.append(b.assign(clase=cl))
 r=pd.concat(result,ignore_index=True);r['q']=r.groupby(['clase','modelo']).p.transform(bh)
 save(r,'r6_np_geo_meta')
 ref=tab('r6_i_geo')
 other=ref[(ref.clase=='P_completa')&(ref.medida=='VGF')&(ref.modelo=='principal')&~ref.serie.eq(A46)].sort_values('serie')
 chk=a[(a.clase=='Pvalb')&a.modelo.eq('principal')&a.medida.eq('VGF')].sort_values('serie')
 assert np.allclose(other.r,chk.r) and np.allclose(other.p,chk.p)
 print(report(a.query("clase=='Pvalb' and medida in ['NPPC','NPPC_VGF','VGF','EXTL2'] and modelo=='principal'"),'serie medida n r p cambio',5))
 print(report(r.query("clase=='Pvalb' and medida in ['NPPC','NPPC_VGF','VGF','EXTL2'] and modelo=='principal'"),'medida k n r_neg z p q p_peor',6),flush=True)
 return r
def cubes(cl):
 v,m=get2(cl)
 z={};gn=sorted(set(m)&set(PANEL))
 for a,t,q,u in grouped(v,m):
  s=v[(v['Brain Region']==a)&v.method.eq(t)&~v.experiment_component_failed]
  tt=m.loc[s.index,gn];raw=u[gn]
  total=s.suma_X.groupby(s.Supertype).sum()
  rate=tt.groupby(s.Supertype).sum().div(total,axis=0)
  denom=s.suma_X.groupby([s.id,s.Supertype]).sum().unstack(fill_value=0).loc[q.index]
  ex=denom@rate
  assert np.allclose(ex.sum(axis=1),denom@rate.sum(axis=1)) and np.allclose(denom.sum(axis=1),q.suma_X)
  h=derive(np.log2((raw+.5)/(ex+.5)))
  y=derive(np.log2(raw+.5).sub(np.log2(q.suma_X/1.e6),axis=0))
  q['tau_r']=q.AT8/np.log(2)-np.log2(100.)
  q['am_r']=q.placas/np.log(2)-np.log2(100.)
  z[a,t]=(q,y,h,raw)
 return z
def sea(cl):
 z=cubes(cl);rows=[];des=[]
 def go(x,w,a,t,sc):
  d=join0(x.join(w))
  pair='prof2' in d
  deps=['prof','prof2'] if pair else ['prof']
  cc=['edad','mujer']+deps
  tasks=[('braak','principal',cc),('braak','sin',[]),('braak','calidad',cc+['rinlocal','balance','ln']),('braak','placas',cc+['cerad']),
         ('tau_r','local',cc),('tau_r','patologia',cc+['am_r','braak']),('memoria','resonancia',ANAT),
         ('memoria','minima',BASE_SEA),('memoria','anatomia_y_prof',ANAT+deps)]
  if cl not in ['Pvalb','Sst','L23-IT']:tasks=[i for i in tasks if i[1] in ['principal','local','resonancia']]
  for var,label,ctrl in tasks:
   m=d[d.con_mri] if var=='memoria' else d
   ctrl=[g for g in ctrl if m[g].std()>1.e-10]
   r=massfit(m,list(w),var,ctrl,invert=var!='memoria')
   if not len(r):continue
   r=r.rename(columns={'senal':'medida'}).assign(clase=cl,serie=a,tecnica=t,escala=sc,modelo=label,variable=var)
   if var!='memoria':r['cambio']=100*np.expm1(np.log(2)*r.b.clip(-100,100))
   rows.append(r)
 for (a,t),(q,y,h,r) in z.items():
  for g in r:des.append(dict(clase=cl,region=a,tecnica=t,gen=g,n=len(r),mediana=r[g].median(),nuc=q.n.sum(),lecturas=r[g].sum(),detectan=int((r[g]>0).sum())))
  go(q,y,a,t,'directa')
  if cl in ['Pvalb','Sst','L23-IT']:go(q,h,a,t,'subtipo')
 for a,b,t in [('MTG','DFC',V3),('ITG','STG',HT),('MTG','DFC',MULTI)]:
  if (a,t) not in z or (b,t) not in z:continue
  p,y,h,_=z[a,t];q,v,w,_=z[b,t]
  ii=p.index.intersection(q.index)
  d=(p.loc[ii]+q.loc[ii])/2
  d['prof']=p.loc[ii,'prof'];d['prof2']=q.loc[ii,'prof']
  for s,r,ch in [(y,v,'directa'),(h,w,'subtipo')]:
   go(d,(s.loc[ii]+r.loc[ii])/2,a+'+'+b,t,ch)
   if cl=='Pvalb':go(d,s.loc[ii]-r.loc[ii],a+'-'+b,t,ch)
 return rows,des
def go_sea():
 rows=[];obs=[]
 for cl in ['Pvalb','Sst','L23-IT']+[i for i in STEMS if i not in ['Pvalb','Sst','L23-IT']]:
  u,v=sea(cl);rows+=u;obs+=v
  print(cl,len(rows),len(obs),flush=True)
 a=pd.concat(rows,ignore_index=True)
 a['q']=a.groupby(['serie','tecnica','clase','escala','modelo']).p.transform(bh)
 save(a,'r6_np_sea');save(obs,'r6_np_sea_cobertura')
 return a
def compare():
 r=tab('r6_np_geo_meta');a=tab('r6_np_sea')
 u=r[(r.clase=='Pvalb')&r.modelo.eq('principal')&r.medida.isin(T0)].copy()
 assert u.k.eq(4).all() and len(u)==2
 v=a[(a.clase=='Pvalb')&(a.serie=='MTG+DFC')&a.tecnica.eq(V3)&a.escala.eq('directa')&a.modelo.eq('principal')&a.medida.isin(T0)].copy()
 assert len(v)==2
 c=pd.concat([u[['medida','p','n','z','p_peor']].assign(serie='GEO4'),v[['medida','p','n','r','b','li','ls','p_rangos','cambio','omite_min','omite_max']].assign(serie='SEA')],ignore_index=True)
 c['holm4']=holm(c.p);save(c,'r6_np_resultado')
 print(report(c,n=6))
if __name__=='__main__':
 for k in sys.argv[1:] or ['geo','sea','cmp']:
  {'geo':geo4,'sea':go_sea,'cmp':compare}[k]()
