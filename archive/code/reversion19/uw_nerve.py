from uw_proteoma import *
from functools import lru_cache
MAPP={
 'LVFFAEDVGSNK':'APP17','HDSGYEVHHQK':'APP6','IGSLDNITHVPGGGNK':'TauSeg','IGSLDNITHVPGGGNKK':'TauExt',
 'LGDSMANYPQGLDDK':'N1a','LGDSMANYPQGLDDKTNIK':'N1b','TVCTYWEDFHSCTVTALTDCQEGAK':'N2','GFSDCLLK':'N3'}
REFS={'PRE':USYN,'VES':['SYPH','VAMP2','SV2A','SNP25'],'POST':['DLG4','DLG2','HOME1','DLGP1'],'AMPA':['GRIA1','GRIA2','GRIA3'],
      'CONTACT':['NRX1A','NLGN1','NRX2A'],'NPTX':['NPTX1','NPTX2','NPTXR'],'TIS':['NCAM1','SYPH','SV2A','DLG4']}
def pep(reg):
 p=C/('uw_'+REGIONS[reg]+'-pepGrp.batchadj.csv')
 assert digest(p)==p.with_name(p.name+'.origen.tsv').read_text(encoding='UTF8').splitlines()[1].split('\t')[2]
 a=pd.read_csv(p,index_col=0)
 tbl=book()[list(REGIONS).index(reg)]
 m=pd.DataFrame(tbl[1:],columns=tbl[0])
 ids=m['Sample Label']
 idx=[]
 for v in a.index:
  key=re.sub(r'\[.+?\]','',v.split(' @ ')[0])
  if key not in MAPP:continue
  name=MAPP[key]
  assert v.endswith('|'+('NRN1' if name[0]=='N' else 'TAU' if name.startswith('Tau') else 'A4'))
  idx.append((v,name))
 assert len(set(q for _,q in idx))==len(idx)
 b=a.loc[[i for i,_ in idx],ids].T
 b.columns=[t for _,t in idx];b=b.reset_index(drop=True).replace(0,np.nan)
 b['ABm']=b[['APP17','APP6']].mean(axis=1,skipna=False)
 b['TauM']=b[['TauSeg','TauExt']].mean(axis=1,skipna=False)
 b['N1']=b[['N1a','N1b']].mean(axis=1,skipna=False)
 b['Corte']=b['N1a']-b['N1b']
 b['NR_mean']=b[[k for k in ['N1','N2','N3'] if k in b]].mean(axis=1,skipna=False)
 if 'N2' in b:b['N12']=b['N1']-b['N2']
 return b
@lru_cache(maxsize=4)
def merged(reg):
 d,x,w=single(reg)
 f=d.join(pep(reg))
 f['NRN1']=x.NRN1
 f['TAU']=x.TAU
 for code,ks in REFS.items():
  if not set(ks).issubset(x):continue
  f[code]=x[ks].mean(axis=1,skipna=False)
 f['REFER']=f.PRE
 f['REL']=f.NRN1-f.PRE
 return f,x,w
def allmodels(v):
 d=v[v.alta]
 a=['edad','mujer'];c=['APP17','TauSeg']
 for code,adj in [('crudo',[]),('base',a),('patologia',a+['bcat','cerad']),('AB',a+['APP17']),('tau',a+['TauSeg']),('peptidos',c),
  ('local',a+c),('media',a+['ABm','TauM']),('local_origen',a+c+['cohorte']),('local_Braak',a+c+['bcat']),
  ('mixto',a+c+['bcat','cerad']),('mixto_origen',a+c+['bcat','cerad','cohorte'])]:
  yield code,d,adj
 b3=d[d.bcat.eq(3)]
 for code,f in [('B3',b3),('ACT',d[d.cohorte.eq(1)]),('B3_ACT',b3[b3.cohorte.eq(1)])]:
  yield code,f,[]
  yield code+'_local',f,c
def effect(d,y,adj,var='rad'):
 u=d[[var,y]+adj].dropna()
 if min(u[var].value_counts())<2 or u[var].nunique()!=2 or len(u)<=len(adj)+5:return None
 try:r=regress(u,var,y,adj)
 except AssertionError:return None
 return dict(**r,n1=int(u[var].sum()),n0=int(len(u)-u[var].sum()),**scale(r,np.log(2)))
def review():
 rows=[];co=[];raw=[];ax=[];tau=[];mult=[]
 for reg in REGIONS:
  d,x,w=merged(reg)
  u=d[d.alta].copy()
  for key in ['N1a','N1b','N1','N2','N3','NR_mean','N12','Corte','NRN1','TauSeg','TauExt','APP17','APP6','PRE']:
   if key not in u:continue
   v=u.dropna(subset=[key])
   co.append(dict(region=reg,estimador=key,n=len(v),faltan=len(u)-len(v),r_NR=v.NRN1.corr(v[key]),r_ref=v.PRE.corr(v[key]),
    sd=v[key].std(),r_Tau=v.TAU.corr(v[key]),r_TauSeg=v.TauSeg.corr(v[key]),r_Abeta=v.APP17.corr(v[key])))
   for code,data,adj in allmodels(d):
    if (key!='NRN1' and code not in ['crudo','local','B3']) or key in adj:continue
    for how in (['tejido','resta','ajusta'] if key in ['N1a','N1b','N1','N2','N3','NR_mean','NRN1'] else ['tejido']):
     s=data.assign(resp=data[key]-(data.PRE if how=='resta' else 0))
     r=effect(s,'resp',adj+(['PRE'] if how=='ajusta' else []))
     if r is not None:rows.append(dict(region=reg,estimador=key,modelo=code,modo=how,**r))
  for code,data,adj in allmodels(d):
   if code not in ['crudo','local','mixto']:continue
   for ref in list(REFS)+list(dict.fromkeys(k for r in REFS.values() for k in r)):
    if ref not in x and ref not in d:continue
    a=d[ref] if ref in d else x[ref]
    p=data.assign(otra=a,ratio=data.NRN1-a)
    for how in ['resta','ajusta']:
     r=effect(p,'NRN1' if how=='ajusta' else 'ratio',adj+(['otra'] if how=='ajusta' else []))
     if r is not None:ax.append(dict(region=reg,referencia=ref,tipo='grupo' if ref in REFS else 'una',modelo=code,modo=how,**r))
  for group,v in [('ADD',u[u.grupo.eq('ADD')]),('RAD',u[u.grupo.eq('RAD')]),('alta',u)]:
   for q in ['TauSeg','TauExt','TAU','APP17']:
    for y in ['NRN1','REL','PRE']:
     for label,adj in [('directo',[]),('base',['edad','mujer']),('ajuste',['PRE'])]:
      if y!='NRN1' and label=='ajuste':continue
      t=v[[q,y]+adj].dropna()
      try:r=regress(t,q,y,adj)
      except AssertionError:continue
      tau.append(dict(region=reg,grupo=group,marcador=q,indicador=y,modelo=label,rho_sin=stats.spearmanr(t[q],t[y]).statistic,**r))
  for code,f,adj in allmodels(d):
   v=f.dropna(subset=adj+['PRE'])
   if not adj or len(v)<=len(adj)+4:continue
   T=matrix(v,adj);a=v.rad.to_numpy()
   vv=np.linalg.norm(a-T@np.linalg.pinv(T)@a)**2
   mult.append(dict(region=reg,modelo=code,n=len(a),info=vv,fraccion=vv/(a.var()*len(a)),cond=np.linalg.cond(matrix(v,adj+['rad']))))
 a,b,c,e,g=map(pd.DataFrame,[rows,co,ax,tau,mult])
 for z,df in [('peptidos',a),('cobertura',b),('denominadores',c),('relacion',e),('info',g)]:save(df,'uw_nr_'+z)
 print(report(a.query("modo=='resta' and (estimador=='NRN1' and modelo in ['crudo','local','mixto','B3_ACT','ACT_local'] or estimador in ['N1','N2','N3'] and modelo=='crudo')"),'region estimador modelo n1 n0 cambio cambio_li cambio_ls r p',3))
 print(report(e.query("grupo=='ADD' and marcador=='TauSeg' and indicador=='NRN1' and modelo!='base'"),'region indicador modelo n r rho_sin p',3))
 print(report(c[c.tipo.eq('grupo')&c.modo.eq('resta')&c.modelo.eq('crudo')].pivot(index='referencia',columns='region',values='cambio').reset_index(),None,1))
if __name__=='__main__':review()
