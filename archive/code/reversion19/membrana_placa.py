from elm_mapas import *
from otra_placa import eo22
from python_calamine import CalamineWorkbook as CW
MSRC='https://sites.broadinstitute.org/files/mitocarta/files/documents/human.mitocarta3.0.xls'
@lru_cache(None)
def mito():
 v=CW.from_path(str(public('human.mitocarta3.0.xls',MSRC,wait=90))).get_sheet_by_index(1).to_python()
 u=pd.DataFrame(v[1:],columns=v[0]).set_index('Symbol')
 assert u.index.is_unique and len(u)==1136
 return u
@lru_cache(None)
def annot():
 z=location().copy()
 m=mito();k=m['MitoCarta3.0_SubMitoLocalization']
 z['mc']=z.index.isin(k.index)
 for a in ['MIM','Matrix','MOM','IMS','unknown','Membrane']:z['mc'+a]=z.index.isin(k.index[k==a])
 z['mcMIMtm']=z.mcMIM&z.tm
 z['mcMIMno']=z.mcMIM&~z.tm
 z['mcMatno']=z.mcMatrix&~z.tm
 z['mcMit']=z.mc&z.mit
 z['ciMIM']=z.mcMIM&z.trans_interna
 z['ciMat']=z.mcMatrix&z.mat
 z['mcTM']=z.mc&z.tm
 z['mcNoTM']=z.mc&~z.tm
 z['mcNotMito_TM']=~z.mc&~z.mit&z.tm
 z['mcNotMito_sol']=~z.mc&~z.mit&~z.tm
 for k in ['er','golgi','lyso','endo','syn_plus','ves','pm','nuc','cyt','proj','glyco','rib_cit','slc','4glia','neuronal']:
  for j,q in [('tm',z.tm),('sol',~z.tm)]:z['otra_'+k+'_'+j]=q&z[k]&~z.mc&~z.mit
 u=m['MitoCarta3.0_MitoPathways'].reindex(z.index)
 for n,s in [('OXPHOS','OXPHOS'),('C1','Complex I subunits'),('MitoRib','Mitochondrial ribosome'),('TCA','TCA cycle')]:
  z['path_'+n]=u.str.contains(s,case=False,na=False,regex=False)
 return z
COMPS={'mc':('mcMIM','mcMatrix'),'mc_tm':('mcMIMtm','mcMatno'),'mc_per':('mcMIMno','mcMatno'),'mc_ext':('mcMOM','mcMatrix'),'mc_int_ext':('mcMIM','mcMOM'),'mc_ont':('mcMit','mcNotMito_sol'),'mc_topo':('mcTM','mcNoTM'),'mc_coincide':('ciMIM','ciMat'),'mc_otro':('mcNotMito_TM','mcNotMito_sol')}
for k in ['er','golgi','lyso','endo','syn_plus','ves','pm','nuc','cyt','proj','glyco','rib_cit','slc','4glia','neuronal']:
 COMPS['ctrl_'+k]=('otra_'+k+'_tm','otra_'+k+'_sol')
def mcscores(x):
 p=annot().reindex(x.columns).dropna(subset=['mit'])
 cols={k:list(p.index[p[k].eq(True)]) for k in sorted(set(k for l in COMPS.values() for k in l))}
 r={};cv={}
 for nm,(j,h) in COMPS.items():
  g=cols[j];v=cols[h]
  if min(len(g),len(v))<5:continue
  assert not set(g)&set(v)
  r[nm]=x[g].mean(axis=1)-x[v].mean(axis=1)
  cv[nm]=dict(numerador=len(g),denominador=len(v))
 for k in ['mc_tm','mc_coincide','mc_topo']:
  if k not in r or 'mc_otro' not in r:continue
  r[k+'_corr']=r[k]-r['mc_otro']
  cv[k+'_corr']={**cv[k],**{'fondo_'+nm:v for nm,v in cv['mc_otro'].items()}}
 return pd.DataFrame(r,index=x.index),cv
def mt_scores(z,med=False):
 r,cv=membranes(z,med);q,n=mcscores(z);cv.update(n)
 return pd.concat([r,q],axis=1),cv
@lru_cache(None)
def mdata(yr):
 if yr==2026:
  raw,a,b,c,h=inputs()
  d,qa,qb,_=recorded();assert raw.dx.equals(d.dx)
 else:
  lab,a,b,c,h=(eo25 if yr==2025 else eo22)()
  d=pd.DataFrame({'dx':lab},index=a.index);d['alta']=d.dx.ne('Control')
 assert a.index.equals(b.index) and a.index.equals(d.index) and c.index.equals(a.columns) and a.columns.equals(b.columns)
 j=c.gen.notna()&~c.gen.duplicated(keep=False)&c.gen.ne('')
 p=c[j].set_index('gen')
 return d,a.loc[:,j].set_axis(p.index,axis=1),b.loc[:,j].set_axis(p.index,axis=1),p
GROUPS={2026:['AMBOS','MCI','AD'],2025:['LOAD','EOAD','DS'],2022:['EOAD','DS','AMBOS']}
def sub(yr,name,mat='propios'):
 d,a,b,c=mdata(yr)
 ix=d.index[d.alta if name=='AMBOS' else d.dx.eq(name)]
 assert len(ix)>0
 x=a.loc[ix];y=b.loc[ix]
 ok=(x.notna()&y.notna()).all()
 if mat=='original':
  w,v,z=mapset(yr)
  assert len(v.columns.difference(x.columns[ok]))==0
  ok=x.columns.isin(v.columns)
 elif mat=='todos':
  ok=x.columns.isin(allgenes())
 elif mat=='ab':
  ok=x.columns.isin(shared())
 elif mat=='partial':ok=(x.notna()&y.notna()).any()
 else:assert mat=='propios'
 return x.loc[:,ok],y.loc[:,ok]
@lru_cache(None)
def shared():
 return mapset(2025)[1].columns.intersection(mapset(2026)[1].columns)
@lru_cache(None)
def allgenes():
 j=shared()
 for yr,names in GROUPS.items():
  for name in names:
   j=j.intersection(sub(yr,name)[0].columns)
 return j
def cover(year,group,kind):
 x,y=sub(year,group,kind)
 if kind!='partial':
  if kind=='original':
   a,b=x,y
   v,n=mt_scores(pd.concat([a,b],ignore_index=True),True)
   z=v.iloc[:len(a)].set_axis(a.index)-v.iloc[len(a):].set_axis(a.index)
  else:z,n=mt_scores(x-y)
  inf={k:n[k]|dict(min_genes=len(x.columns),max_genes=len(x.columns)) for k in n}
  return z,inf
 z=[];cv=[]
 for j in x.index:
  v=(x.loc[[j]]-y.loc[[j]]).dropna(axis=1)
  a,b=mt_scores(v)
  z.append(a);cv.append(pd.DataFrame(b).T.assign(gen=v.shape[1]))
 data=pd.concat(z,axis=0).dropna(axis=1);meta=pd.concat(cv)
 mn=meta.groupby(level=0).min();mx=meta.groupby(level=0).max()
 return data,{k:dict(numerador=mn.at[k,'numerador'],denominador=mn.at[k,'denominador'],num_max=mx.at[k,'numerador'],den_max=mx.at[k,'denominador'],min_genes=mn.at[k,'gen'],max_genes=mx.at[k,'gen']) for k in data}
def run():
 rows=[]
 print('Compartidas',len(shared()),len(allgenes()),flush=True)
 for year,groups in GROUPS.items():
  for name in groups:
   for kind in (['original','ab'] if year!=2022 and name not in ['DS','EOAD'] else [])+['propios','todos','partial']:
    x,cv=cover(year,name,kind)
    for k in x:
     t=exact_change(x[k])
     rows.append(dict(serie=year,grupo=name,cobertura=kind,senal=k,**t,**cv[k]))
  print(year,flush=True)
 a=pd.DataFrame(rows)
 sel=((a.serie.eq(2025)&a.grupo.isin(['DS','EOAD']))|(a.serie.eq(2022)&a.grupo.eq('AMBOS')))&a.cobertura.eq('propios')&a.senal.isin(['dint','tmem'])
 n=sel.sum();assert n<=6
 a.loc[sel,'holm6']=holm(list(a.loc[sel,'p'])+[1.]*(6-n))[:n]
 a['q']=bh(a.p)
 save(a,'mem_placa')
 k=a[a.cobertura.eq('propios')&a.senal.isin(['dint','tmem','mc','mc_tm_corr'])]
 print(report(k,'serie grupo senal n numerador denominador positivos porc p holm6 q',5))
 assert np.allclose(tab('elm_mapas').query('serie==2026 & comparacion=="intra" & senal=="tmem"').b.iloc[0],a.query('serie==2026 & grupo=="AMBOS" & cobertura=="original" & senal=="tmem"').b.iloc[0])
 return a
if __name__=='__main__':run()
