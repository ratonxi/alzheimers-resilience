from par_validar import *
from python_calamine import CalamineWorkbook
def covers():
 candidates=set(titles().values())|set(TARGETS)|{'SEPTIN5','SEPT5','STX1A','APP','PLD3','ATG9A','MAPT','TMEM30A','ATP8A1','BCKDHB','BCKDHA','DLD','BCKDK','PPM1K','PDHA1','PDHB','PDHX','DLAT','DLST','GCSH','PDP1','PDP2','PDK1','PDK2','PDK3','PDK4','NPTX2','SYN1','SYN2','STXBP1','SYT1','NMNAT2','NAMPT','SARM1','WWC1','ADAMTS2','KIAA1045','PHF24','GAP43','C1QA','GRIA1','GRIA2','GRIA3','GRIA4','NRN1','VGF','HMGN2'}
 return candidates
def published():
 f=F/'NIHMS1932299-supplement-2.xlsx'
 assert digest(f)==(F/(f.name+'.origen.tsv')).read_text(encoding='UTF8').splitlines()[1].split('\t')[2]
 m=CalamineWorkbook.from_path(str(f)).get_sheet_by_index(10).to_python()
 assert 'Table S10' in m[0][0]
 t=pd.DataFrame(m[5:])
 assert len(t)==7814 and t[1].is_unique
 prot=t[1].str.split('|',regex=False).str[0]
 rows=[];qc=[]
 for j in range(len(m[3])):
  if not m[3][j]:continue
  name=str(m[3][j]).strip('†')
  assert m[4][j:j+3]==['bicor','pvalue','numObs']
  keys={key:pd.to_numeric(t[j+q],errors='coerce') for q,key in enumerate(['r','p','n'])}
  d=pd.DataFrame(dict(proteina=t[1],gen=prot,modulo=t[2],rasgo=name,**keys)).dropna(subset=['r','p','n'])
  d=d[d.n>2].copy()
  assert d.r.abs().le(1).all() and d.p.between(0,1).all()
  z=abs(d.r)*np.sqrt((d.n-2)/np.maximum(1.-d.r**2,1.e-16))
  ctrl=2*stats.t.sf(z,d.n-2)
  qc.append(dict(rasgo=name,n=len(d),mediana_n=d.n.median(),maxerror=abs(ctrl-d.p).max(),coincide=(abs(ctrl-d.p)<1e-5).sum()))
  d['m']=len(d)
  d['q']=bh(d.p)
  d['pos']=stats.rankdata(-d.r,method='min');d['neg']=stats.rankdata(d.r,method='min');d['dos']=stats.rankdata(d.p,method='min')
  rows.append(d)
 g=pd.concat(rows,ignore_index=True)
 g.to_parquet(C/'cognicion_larga.parquet',index=False)
 save(qc,'larga_audit')
 save(g[g.gen.isin(covers())|g.dos.le(10)],'larga_tabla')
 return g
def ensamble(g):
 q=g[g.rasgo.eq('cogng_random_slope')].copy()
 m=tab('trayectoria_externa',A/'res')
 assert len(m)==5504 and set(m.ajuste)=={'basico','lesiones'}
 out=[];counts=[]
 for a,e in m.groupby('ajuste'):
  d=q.merge(e.drop(columns='gen'),on='proteina',how='inner',validate='one_to_one')
  for tag,n in [('r','r'),('Banner','beta_Banner'),('BLSA','beta_BLSA')]:
   p=d.p if tag=='r' else d['p_'+tag]
   d['colapos_'+tag]=np.where(d[n]>0,p/2,1-p/2)
  pk=d[['colapos_r','colapos_Banner','colapos_BLSA']].values
  # The direction is selected after observing all three effects. Use a two-sided conjunction for directional consistency.
  pr=np.minimum(pk.max(1),(1.-pk).max(1))
  both=(np.sign(d.r)==np.sign(d.beta_Banner))&(np.sign(d.r)==np.sign(d.beta_BLSA))
  d['coinciden']=both
  d['conj']=np.where(both,np.maximum.reduce([d.p,d.p_Banner,d.p_BLSA]),1.)
  d['q_conj']=bh(d.conj)
  d['orden']=stats.rankdata(d.conj,method='min')
  d['universo']=len(d)
  d['min_sig']=np.minimum(1.,np.maximum.reduce([d.p,d.p_Banner,d.p_BLSA]))
  counts.append(dict(ajuste=a,m=len(d),concordantes=both.sum(),p05=(d.conj<.05).sum(),q05=(d.q_conj<.05).sum(),min_q=d.q_conj.min(),
    rho_banner=stats.spearmanr(d.r,d.beta_Banner/d.se_Banner).statistic,rho_blsa=stats.spearmanr(d.r,d.beta_BLSA/d.se_BLSA).statistic))
  out.append(d)
 z=pd.concat(out,ignore_index=True)
 z.to_parquet(C/'larga_externa.parquet',index=False)
 save(z[z.gen.isin(covers())|z.orden.le(20)],'larga_externa');save(counts,'larga_recuento')
 return z
def main():
 g=published();z=ensamble(g)
 f=['VGF','SCG2','NRN1','NPTXR','PAFAH1B3','PAFAH1B2','TRAPPC3','TMEM30A','ATP8A1','DBT','BCKDHB','PDHA1','ATAD1','TXNRD1','PLCL2','UBA1','RPS6KA2']
 print(report(g[g.gen.isin(f)&g.rasgo.eq('cogng_random_slope')].sort_values('dos'),'proteina modulo n r pos neg dos q',5))
 print(report(tab('larga_recuento'),None,5))
 print(report(z[z.ajuste.eq('lesiones')&(z.gen.isin(f)|z.orden.le(7))].sort_values('orden'),'proteina orden r p_Banner p_BLSA beta_meta q_pub_meta conj q_conj',5))
if __name__=='__main__':main()
