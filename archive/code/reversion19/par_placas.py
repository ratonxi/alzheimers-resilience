from nptxr_datos import inputs,eo25,eo22,CORE,common as recorded
from pep_resultado import *
import nptxr_datos as plaque
def namemap(z,ann):
 select=ann[ann.gen.isin(set(wanted().values())|{'NRN1','VGF','SCG2','GRM3','PSAP','CTSD','GFAP','LAMP1','PLD3','MAPT','APP','GRIA2','NPTX2','SYP'})].copy()
 union=select.gen
 select['label']=union.where(~union.duplicated(keep=False),union+'_'+select.uniprot)
 assert select.label.is_unique
 q=z[select.index].copy().set_axis(select.label,axis=1)
 for a,b in INTEREST:
  c,d=wanted()[a],wanted()[b]
  if c in q and d in q:q[c+'/'+d]=q[c]-q[d]
 return q,select
SEL0=['TRAPPC3','PAFAH1B3','TRAPPC3/PAFAH1B3']
CORE0=['edad','mujer','lpmi','map','placas']
@lru_cache(None)
def tables(year):
 if year==2026:
  raw,a,b,ann,_=inputs()
  d,qa,qb,_=recorded();assert raw.dx.eq(d.dx).all()
  assert np.allclose(qb.VGF,b[ann.index[ann.gen.eq('VGF')][0]],equal_nan=True)
 else:
  lab,a,b,ann,_=(eo25 if year==2025 else eo22)()
  d=pd.DataFrame({'dx':lab,'alta':lab!='Control','dem':(lab!='Control').astype(float)})
  qa,qb=plaque.copies(a,b,ann)
 x,n=namemap(a,ann);y,n2=namemap(b,ann)
 for z,old in [(x,qa),(y,qb)]:
  if 'MAPT_P10636' in z:z['MAPT']=z['MAPT_P10636']
  for s in ['PRE','neuronal','calidad','mediana','liberacion','mielina','Oli','matriz','flip','traza','neurofil','directo','VES','POST']:
   if s in old:z[s]=old[s]
  for k in ['PRE','VGF','neuronal','PAFAH1B2','PAFAH1B1','PLD3','SCG2','flip']:
   if k not in z:continue
   for g in ['TRAPPC3','PAFAH1B3']:
    z[g+'/'+k]=z[g]-z[k]
 assert x.index.equals(y.index) and (y.columns==x.columns).all()
 return d,x,y,n
def pa_test(a,b):
 z=(a-b).dropna()
 if len(z)<4 or z.std(ddof=1)<1.e-9:return {}
 n=len(z);se=z.sem();mn=z.mean()
 p=2*stats.t.sf(abs(mn)/se,n-1)
 try:pr=stats.wilcoxon(z).pvalue
 except ValueError:pr=None
 rad=stats.t.ppf(.975,n-1)*se
 meas=dict(n=n,b=mn,se=se,li=mn-rad,ls=mn+rad,p=p,p_rangos=pr,media_placa=a.loc[z.index].mean(),media_vecina=b.loc[z.index].mean(),superior=z.gt(0.).sum())
 return meas|scale(meas,np.log(2))
def diag(d,x,k,adj):
 t=d.join(x.rename('señal')).dropna(subset=['señal',k]+adj)
 if len(t)<len(adj)+10 or t[k].nunique()!=2 or t[k].value_counts().min()<3:return None
 if adj and (t[adj].nunique()<2).any():return None
 w=matrix(t,[k]+adj)
 if np.linalg.matrix_rank(w)!=w.shape[1] or np.sum(w*np.linalg.pinv(w).T,1).max()>.995:return None
 ft=regress(t,k,'señal',adj)
 t2=t.rank();t2[k]=t[k]
 try:r2=regress(t2,k,'señal',adj)
 except AssertionError:r2={'r':np.nan,'p':np.nan}
 return ft|scale(ft,np.log(2))|dict(n1=int(t[k].sum()),r_rangos=r2['r'],p_rangos=r2['p'])
def run():
 paired=[];between=[];checks=[];cov=[];bound=[];rel=[]
 for year in [2026,2025,2022]:
  d,x,y,m=tables(year);h=d.alta
  cov.append(m[['gen','uniprot','label']].assign(serie=year,n_placas=x[h].count().reindex(m.label).to_numpy(),n_vecinas=y.count().reindex(m.label).to_numpy()))
  coords=[('placa',x),('vecina',y),('enriquecimiento',x-y)]
  for dx in ['todas']+d.loc[h,'dx'].drop_duplicates().tolist():
   ok=h if dx=='todas' else d.dx.eq(dx)
   for k in x:
    t=pa_test(x.loc[ok,k],y.loc[ok,k])
    if t:paired.append(dict(serie=year,grupo=dx,senal=k,**t))
  if year==2022:continue
  if year==2025:gd=[('LOAD_control',d.dx.isin(['LOAD','Control'])),('todas_control',pd.Series(True,index=d.index))]
  else:gd=[('AD_MCI',h),('AD_control',d.dx.ne('MCI')),('MCI_control',d.dx.ne('AD'))]
  for group,ok in gd:
   k0='mci' if group=='MCI_control' else 'dem'
   for site,q in coords:
    if group!='AD_MCI' and site!='vecina':continue
    specs=[('sin',[])]
    if year==2026:specs+=[('comun',CORE0 if group=='AD_MCI' else CORE0[:-1])]
    if group=='AD_MCI':
     specs+=[('vasos',CORE0+['lewy','tdp','arteriolas','macro','micro','caa']),('carga',CORE0+['braak','cerad']),
      ('expresion',CORE0+['mediana','calidad']),('sinapsis',CORE0+['PRE']),('VGF',CORE0+['PRE','VGF','SCG2']),
      ('APP',CORE0+['APP','MAPT']),('neuronal',CORE0+['neuronal','GFAP'])]
    for model,adj in specs:
     if not set(adj)<=set(d)|set(q):continue
     desc=d.join(q[[k for k in adj if k not in d]])
     which=q.columns if model in ['sin','comun'] else SEL0
     for g in which:
      if g in adj:continue
      fit=diag(desc.loc[ok],q.loc[ok,g],k0,adj)
      if fit is not None:between.append(dict(serie=year,contraste=group,tejido=site,modelo=model,senal=g,**fit))
    if group=='AD_MCI':
     for g in SEL0:
      for r in ['PRE','VGF','SCG2','neuronal','MAPT','APP','PLD3','GFAP','mielina','calidad','mediana','flip','PAFAH1B1','PAFAH1B2']:
       if r not in q:continue
       w=d[ok].join(q[[g,r]])
       if len(w.dropna(subset=[g,r]+CORE0+['dem']))<30:continue
       fit=regress(w,r,g,CORE0+['dem'])
       rel.append(dict(tejido=site,senal=g,apoyo=r,**fit))
   for g in SEL0+['VGF','VGF/SCG2','DBT/PAFAH1B3']:
    if g not in x:continue
    z=pd.DataFrame({'a':x[g],'b':y[g]})
    if group=='AD_MCI':z=z.loc[h].dropna()
    else:z=z[ok].copy();z.loc[~d.alta,'a']=z.loc[~d.alta,'b'];z=z.dropna()
    pos=z.index[d.loc[z.index,k0].eq(1)];neg=z.index[d.loc[z.index,k0].eq(0)]
    lo=z.loc[pos].min(axis=1).mean()-z.loc[neg].max(axis=1).mean()
    hi=z.loc[pos].max(axis=1).mean()-z.loc[neg].min(axis=1).mean()
    bound.append(dict(serie=year,contraste=group,senal=g,n1=len(pos),n0=len(neg),minimo=100*np.expm1(lo*np.log(2)),maximo=100*np.expm1(hi*np.log(2))))
 po=pd.DataFrame(paired);h=pd.DataFrame(between)
 for v in [po,h]:v['q_global']=bh(v.p)
 z=h[(h.contraste=='AD_MCI')&(h.modelo=='comun')&h.senal.isin(SEL0)].copy()
 assert len(z)==9
 z['holm']=holm(z.p)
 save(z,'pp_primario');save(po,'pp_recorte');save(h,'pp_diag');save(pd.concat(cov,ignore_index=True),'pp_panel');save(rel,'pp_apoyo');save(bound,'pp_limites')
 print(report(z,'senal tejido n cambio cambio_li cambio_ls r p holm p_rangos',4))
 print(report(po[po.senal.isin(SEL0)&po.grupo.eq('todas')],'serie senal n cambio cambio_li cambio_ls superior p q_global',4))
 print(report(pd.DataFrame(bound).query("contraste in ['AD_MCI','LOAD_control']"),None,3))
if __name__=='__main__':run()
