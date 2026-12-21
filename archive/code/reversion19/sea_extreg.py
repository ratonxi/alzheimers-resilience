from sea_matriz import *
FOCI=[('Vip','ITG','ATP8A1',-1),('Pvalb','ITG','MYH10',-1),('Sst','ITG','SARM1',1),('L23-IT','MTG','PLCL2/UBA1',-1)]
SKIP=set(' '.join(t[2].replace('/',' ') for t in FOCI).split())
REGION0={'MTG':'DFC','ITG':'STG'}
QS={'exon':'Reads_mapped_confidently_to_exonic_regions','intron':'Reads_mapped_confidently_to_intronic_regions',
 'inter':'Reads_mapped_confidently_to_intergenic_regions','anti':'Reads_mapped_antisense_to_gene','gex_cel':'Fraction_of_transcriptomic_reads_in_cells',
 'gene_cnt':'Median_genes_per_cell','umi_cnt':'Median_UMI_counts_per_cell','gex_read':'Mean_raw_reads_per_cell','q30':'Q30_bases_in_read_2','genome':'Reads_mapped_confidently_to_genome'}
STEMS=['Vip','Pvalb','Sst','L23-IT']+[k for k in CLASSES if k not in ['Vip','Pvalb','Sst','L23-IT']]
def cache_e(stem,t):
 return C/f'SEAX_{stem}_{t}.parquet'
def prepare(stem):
 v,m=ext(stem)
 assert v.index.equals(m.index)
 with h5py.File(SEA/'pseudobulk'/(stem+'.h5ad')) as f:
  for key,col in QS.items():v[key]=pd.to_numeric(pd.Series(readcol(f['obs'],'GEX_'+col)),errors='coerce')
 zqs=[];zms=[]
 for i,(reg,met) in enumerate(USES):
  good=(v['Brain Region']==reg)&(v.method==met)&~v.experiment_component_failed
  s=v.loc[good].copy()
  q=s.groupby('id')[['n','suma_X']].sum()
  q=q[q.n.ge(50)]
  q['prof']=np.log(q.suma_X/q.n)
  q['ln']=np.log(q.n)
  h=list(QS)+['RIN']
  num=s[h].mul(s.n,axis=0).groupby(s.id).sum()
  den=s[h].notna().mul(s.n,axis=0).groupby(s.id).sum()
  ws=num/den
  q=q.join(ws.rename(columns={'RIN':'rinlocal'}))
  q['balance']=np.log(q.intron/q.exon)
  q['region']=reg;q['tecnica']=met
  for tag in ['AT8','NeuN','placas','nAT8']:q[tag]=clin()[tag+'_'+reg] if tag+'_'+reg in clin() else np.nan
  zqs.append(q.reset_index())
  zms.append(m.loc[good].groupby(s.id).sum().reindex(q.index).reset_index(drop=True))
 tq=pd.concat(zqs,ignore_index=True);tm=pd.concat(zms,ignore_index=True)
 assert not tq.duplicated(['id','region','tecnica']).any()
 assert len(tq)==len(tm) and (tm.sum(axis=1)<=tq.suma_X).all()
 tq.to_parquet(cache_e(stem,'q'),index=False)
 tm.to_parquet(cache_e(stem,'m'),index=False)
 return dict(clase=stem,n=len(tq),personas=tq.id.nunique(),genes=tm.shape[1],calidad_completa=tq[list(QS)].notna().all(axis=1).sum())
@lru_cache(maxsize=3)
def cached_e(stem):
 q,m=[pd.read_parquet(cache_e(stem,k)) for k in ['q','m']]
 assert len(q)==len(m)
 return q,m
def row_e(stem,reg,tech=None):
 te=tech or NREG[reg]
 q,m=cached_e(stem)
 use=(q.region==reg)&(q.tecnica==te)
 qs=q.loc[use].set_index('id').drop(columns=['region','tecnica'])
 t=m.loc[use].copy().set_axis(qs.index,axis=0)
 return join0(qs),t
def reload():
 rs=[]
 for stem in STEMS:
  rs.append(prepare(stem))
  print(rs[-1],flush=True)
 save(rs,'sea_qc_cobertura')
if __name__=='__main__':reload()
