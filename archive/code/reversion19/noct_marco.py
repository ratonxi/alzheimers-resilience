from noct_tejido import *
import json,itertools
N='NOCT';M='MACROD1';NM='NOCT_MACROD1'
SETS=['P2','banner','rosmap','BA37','BA6','BA37-BA6']
P2_C=['alta','edad','mujer','educ','pmi','lesion']
BG='fmit'
LOCALCACHE=C/'noct_comun'
def setup(k):
 if k=='P2':
  d,z=syn_data(3);z=z.copy()
  options={'principal':P2_C}
  p=set(path_mito().index)&set(z)
  y='cog'
  for i,name in [('NOCT','Q9UK39'),('MACROD1','Q9BQ69')]:
   a=synfile(3);codes=syn_design()[0]
   ss=a.UniprotAccession.str.split('-').str[0].eq(name)
   print(i,'S3',ss.sum(),a.loc[ss,'UniprotAccession'].to_list(),flush=True)
   if ss.sum()==1:assert np.allclose(z[i].values,np.log2(a.loc[ss,codes].to_numpy(float).ravel()))
 else:
  d,c,z,t,f=prim(k);p=f['MC']
  if N not in z:z=z.assign(NOCT=t['Q9UK39'])
  assert np.allclose(z.NOCT,t.Q9UK39,equal_nan=True)
  d=d.loc[z[N].notna()].copy();z=z.loc[d.index].copy()
  options={'principal':c['cel_sin'],'local':c['local']}
  y='libre'
 d=d.copy()
 ref=sorted((p&set(z))-set(NAMES))
 assert len(ref)>100 and N not in ref and M not in ref
 d[BG]=z[ref].mean(axis=1)
 d[N]=z[N];d[M]=z[M]
 d[NM]=z[N]-z[M]
 d['aN']=z[N]-d[BG];d['aM']=z[M]-d[BG]
 d['average']=(d[N]+d[M])/2-d[BG]
 assert np.allclose(d[NM],d.aN-d.aM)
 old=tab('noct_clinica' if k in ['P2','banner'] else 'noct_parcial')
 row=old.loc[old.area.eq(k if k!='P2' else 'P2_3_total')&old.senal.eq(NM)&old.variable.eq('libre')&old.modelo.eq('basico' if k=='P2' else 'cel_sin')].iloc[0]
 u,W,fr=cleanfit(d,options['principal'],key='libre',lot=True)
 q=run_matrix(u[[NM]].values,u.libre.values,W)
 assert np.isclose(q.iloc[0].b,row.b) and np.isclose(q.iloc[0].p,row.p)
 f=a_refs()
 markers={}
 for name in ['Neuro','Astro','Micro','Oligo','Vaso','Pre','Post','Mito']:
  genes=[a for a in f[name] if a in z and a not in [N,M]]
  if len(genes)>=2:
   g='ref_'+name;d[g]=z[genes].mean(axis=1);markers[g]=genes
 A,B=chosen(z)
 d['resp']=z[A].mean(axis=1)-z[B].mean(axis=1)
 for prot in ['NRN1','VGF','NPTX2','DBT','GRHPR','NDUFS8','SCG2','BDH1','FASN','BCKDHB','MRPL47','PAFAH1B3','CPT2','BCAT2','SYP','SNAP25','PVALB','GFAP','LAP3','SEMA7A']:
  if prot in z:d['prop_'+prot]=z[prot]
 if all('prop_'+s in d for s in ['NDUFS8','GRHPR']):d['CI']=d.prop_NDUFS8-d.prop_GRHPR
 if all('prop_'+s in d for s in ['VGF','SCG2']):d['granin']=d.prop_VGF-d.prop_SCG2
 if all('prop_'+s in d for s in ['DBT','PAFAH1B3']):d['bca']=d.prop_DBT-d.prop_PAFAH1B3
 ctrl=sorted(set(z)-set(path_mito().index)-set(NAMES))
 d['escala']=z[ctrl].std(axis=1);d['intercepto']=z[ctrl].mean(axis=1)
 d['mediana']=z[ctrl].median(axis=1);d['iqr']=z[ctrl].quantile(.75,axis=1)-z[ctrl].quantile(.25,axis=1)
 all0=sorted(set(path_mito().index)&set(z))
 assert {N,M}<=set(all0) and z.columns.is_unique
 if k=='P2':
  d['slot']=d.canal
 cols=list(dict.fromkeys(sum(list(options.values()),[])+[a for a in ['lote',y,'slot','canal','libre','dx','lewy','tdp','macro','micro','mmse','cog','lncal','int','alta','braak','APOE4','pmi','edad','educ','mujer'] if a in d]+
   [N,M,NM,BG,'aN','aM','average','resp','intercepto','escala','mediana','iqr']+[a for a in d if a.startswith(('ref_','prop_')) or a in ['CI','granin','bca']]))
 out=LOCALCACHE/k;out.mkdir(parents=True,exist_ok=True)
 d[cols].reset_index(drop=True).to_parquet(out/'cov.parquet',index=False)
 z.reset_index(drop=True).to_parquet(out/'log2.parquet',index=False)
 info=dict(opciones=options,y=y,mt=all0,ref=ref,pre=markers,resp=A,V=B)
 (out/'diseno.json').write_text(json.dumps(info,ensure_ascii=False),encoding='utf8')
 print(k,len(z),len(all0),len(ref),list(markers),flush=True)
 return dict(serie=k,n=len(z),total=z.shape[1],mito=len(all0),ref=len(ref),otra=len(ctrl),I_IV=len(A),V=len(B),**{h:len(v) for h,v in markers.items()})
@lru_cache(None)
def a_refs():
 return {k:[a for a in accessions().reindex(v).dropna()] for k,v in REFS.items()}
@lru_cache(None)
def data(k):
 f=LOCALCACHE/k
 d=pd.read_parquet(f/'cov.parquet');z=pd.read_parquet(f/'log2.parquet')
 info=json.loads((f/'diseno.json').read_text(encoding='utf8'))
 assert np.allclose(z[N]-z[M],d[NM]) and np.allclose(z[info['ref']].mean(axis=1),d[BG])
 return d,z,info
if __name__=='__main__':save([setup(k) for k in SETS],'noct_tablas')
