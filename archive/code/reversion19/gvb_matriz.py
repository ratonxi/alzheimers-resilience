from gvb_respuesta import *
from gvb_fuente import tabla,get
from ovillos_anatomia import mapper0,MOUSE,single
from functools import lru_cache
MATRIX=C/'gvb_061887.parquet'
Q=['PG.MaxLFQ','PG.Normalised','PG.Quantity']
KEY=['Run','Protein.Group','Genes']
@lru_cache(None)
def meta():
 get('061887',r'samples.xlsx$|sdrf.tsv$')
 w=CW.from_path(str(F/'PXD061887_samples.xlsx')).get_sheet_by_index(0).to_python()
 t=pd.DataFrame(w[1:],columns=w[0])
 assert t.exclude.eq(False).all() and len(t)==42
 t['Run']=t.sample_id.str.removesuffix('.d')
 s=read(F/'PXD061887_PXD061887_community_annotated.sdrf.tsv')
 s.index=s['assay name'].str.removesuffix('.d')
 assert s.index.is_unique and set(s.index)==set(t.Run)
 m=t.shortname.str.extract(r'^(.+?)(\d+)_week(\d+)_(\d+)ng_')
 assert m[0].map({'ctrl':'c','tau':'t','tau-gfp':'g'}).eq(t.group).all()
 t['rep']=m[1].astype(int)
 t['sdrf']=t.Run.map(s['characteristics[biological replicate]']).astype(int)
 assert t['rep'].eq(t.sdrf).all() and t.batch.eq(m[2].astype(int)).all()
 assert not t.duplicated(['batch','rep','group']).any() and t.groupby(['rep','batch']).size().eq(3).all()
 assert t.Run.str.lower().str.endswith(tuple(t.shortname.to_list())).all()
 return t.set_index('Run').sort_values(['rep','batch','group'])
def loadlong():
 m=meta()
 if MATRIX.exists():return pd.read_parquet(MATRIX)
 p=tabla()
 n=0;frags=[];used=0;bad=0;skip=0
 cols=KEY+Q+['Q.Value','PG.Q.Value','Global.Q.Value','Global.PG.Q.Value','Proteotypic']
 for d in pd.read_csv(p,sep='\t',usecols=cols,chunksize=120000,dtype={'Genes':'str'}):
  assert d.Run.isin(m.index).all()
  n+=len(d)
  keep=(d['Q.Value']<=.01)&(d['PG.Q.Value']<=.01)
  y=d[keep];used+=len(y)
  grp=y.groupby(KEY,dropna=False)
  un=grp[Q].nunique(dropna=False)
  assert un.max().max()<=1,un.max().to_list()
  a=grp[Q].first()
  a['pep']=grp.size()
  a['global']=grp['Global.Q.Value'].min()
  a['global_pg']=grp['Global.PG.Q.Value'].max()
  a['especificos']=grp.Proteotypic.sum()
  frags.append(a.reset_index())
  if len(frags)%6==0:print(n,used,flush=True)
 a=pd.concat(frags,ignore_index=True)
 g=a.groupby(KEY,dropna=False)
 assert g[Q].nunique(dropna=False).max().max()<=1
 v=g[Q].first()
 v['pep']=g.pep.sum()
 v['especificos']=g.especificos.sum()
 v['global']=g['global'].min();v['global_pg']=g.global_pg.max()
 v=v.reset_index()
 assert set(v.Run)==set(m.index)
 v['gen']=v.Genes.map(single).str.upper().map(mapper0(MOUSE))
 assert not v.duplicated(KEY).any()
 w=v.groupby(['Protein.Group'])['Genes'].nunique(dropna=False)
 split=v.groupby(['Run','Protein.Group']).size()
 save([dict(filas=n,validas=used,grupos=len(w),multigen=(w>1).sum(),divididas=(split>1).sum(),unidades=len(v),traducidas=v.gen.notna().sum(),genes=v.gen.nunique(),ensayos=v.Run.nunique(),huella=digest(p))],'gvb_lectura')
 print(len(v),v.gen.nunique(),flush=True)
 v.to_parquet(MATRIX,index=False)
 return v
def scoped(method=Q[0],strict=False):
 m=meta();v=loadlong()
 v=v[v.gen.notna()&v[method].gt(0)].copy()
 if strict:
  v=v[(v['global']<=.01)&(v.global_pg<=.01)&(v.especificos>0)]
 v['intensidad']=np.log2(v[method])
 a=v.pivot_table(index='Run',columns='gen',values='intensidad',aggfunc='median').reindex(m.index)
 assert a.index.equals(m.index)
 a.index=pd.MultiIndex.from_frame(m[['rep','batch','group']].astype({'batch':int}))
 return a
def supp():
 u=gvb(3).get_sheet_by_index(0).to_python()
 s=pd.DataFrame(u[1:],columns=u[0])
 t=s.iloc[:,[6,7,8,9,10,11,12,13,14]].apply(pd.to_numeric,errors='coerce')
 t.columns=['deqms','msempire','msqrob','pdeqms','pmsempire','pmsqrob','qdeqms','qmsempire','qmsqrob']
 t['gen']=s.gene_symbols_or_id.map(single).str.upper().map(mapper0(MOUSE))
 z=t.groupby('gen').median()
 return z
def parity():
 z=supp();out=[]
 for method in Q:
  r=scoped(method)
  for cond in ['t','g']:
   pos=r.xs(cond,level='group');base=r.xs('c',level='group')
   for allvals in [True,False]:
    dif=pos-base
    n=dif.count()
    y=dif.mean().where(n>=(14 if allvals else 6))
    for k in ['deqms','msempire','msqrob']:
     s=pd.concat([y.rename('tau'),z[k]],axis=1).dropna()
     h=s[(s.tau!=0)&(s[k]!=0)]
     out.append(dict(metodo=method,grupo=cond,completa=allvals,tabla=k,genes=len(s),rho=s.tau.corr(s[k],method='spearman'),r=s.tau.corr(s[k]),igual=(h.tau*h[k]>0).mean(),mapt_t=y.get('MAPT'),mapt_publicado=z[k].get('MAPT')))
 save(out,'gvb_orientacion')
 return pd.DataFrame(out)
if __name__=='__main__':
 t=meta();v=loadlong();print(len(t),t.groupby('rep').size().values,flush=True)
 p=parity();print(p[(p.completa)&(p.tabla=='msqrob')].round(4).to_string(index=False))
