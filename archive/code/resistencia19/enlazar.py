from estadistica import *
from programas import *
from externa import ref,mit
def match(name):
 if name.startswith('Inh VIP'):return 'Vip'
 if name.startswith('Inh PVALB') or ' PVALB ' in name and 'Chandelier' not in name:return 'Pvalb'
 if ' SST ' in name:return 'Sst'
 if ' LAMP5 ' in name:return 'Lamp5'
 if name.startswith('Exc L2-3'):return 'L2/3 IT'
 if name.startswith('Exc L4-5'):return 'L4 IT'
 if name.startswith('Exc L6 THEMIS'):return 'L6 IT'
 if name.startswith('Exc L5-6 RORB'):return 'L5 IT'
 if name=='Ast':return 'Astrocyte'
 if name=='Mic':return 'Immune'
def chicago():
 p=read(R/'chicago_fuentes.tsv')
 rows=[];dup=0
 for row in p[p.ruta.str.contains('cognition_gpath_corrected/')].itertuples():
  path=B/row.ruta;assert hashlib.sha256(path.read_bytes()).hexdigest()==row.sha256==row.hash
  x=pd.read_csv(path)
  assert x.cluster_id.nunique()==1
  typ=match(x.cluster_id.iloc[0]);assert typ is not None,x.cluster_id.iloc[0]
  assert x.coef.nunique()==1 and x.coef.iloc[0]=='cogng_random_slope'
  x=x[['cluster_id','gene','logFC','p_val','p_adj.glb']].copy()
  x['tipo']=typ
  dup+=int(x.gene.duplicated(keep=False).sum());x=x[~x.gene.duplicated(keep=False)]
  rows.append(x)
 ch=pd.concat(rows).rename(columns={'gene':'gen','p_adj.glb':'q_publicada'}).dropna()
 ch['pos']=ch.logFC>0;ch['pdir']=np.where(ch.pos,ch.p_val/2,1-ch.p_val/2)
 ch.to_parquet(DATA/'todos_chicago.parquet',index=False)
 print('Chicago',len(ch),ch.cluster_id.nunique(),ch.gen.nunique(),'duplicados excluidos',dup)
 cc=ch.groupby(['tipo','gen']).agg(ch_n=('cluster_id','size'),ch_pos=('pos','sum'),ch_med=('logFC','median'),ch_min_p=('p_val','min'),ch_min_q=('q_publicada','min'),ch_mejor=('pdir','min')).reset_index()
 cc['ch_p_positivo']=np.minimum(1,cc.ch_mejor*cc.ch_n);cc=cc.drop(columns='ch_mejor')
 return cc
def linkall():
 ch=chicago()
 z=pd.read_parquet(DATA/'barrido.parquet')
 assert not z.duplicated(['tipo','ensembl']).any()
 gen=read(I/'genes.tsv');ok=gen[~gen.simbolo.duplicated(keep=False)]
 print('Símbolos ambiguos',len(gen)-len(ok),'cubiertos',len(z),z.ensembl.nunique(),z.tipo.nunique())
 gg=read(ref/'genetica'/'COGRES.tsv')
 a=gg[['ENSG','n_variantes','p_min','p_bonf_gen','p_bonf_genoma']].rename(columns={'ENSG':'ensembl','p_min':'gwas_min'})
 prt=read(ref/'chicago/proteinas.tsv')
 b=prt[['gen','d6','p6','q6','d37','p37','q37','n_BA']];assert b.gen.is_unique and a.ensembl.is_unique
 q=ok.merge(b,how='left',left_on='simbolo',right_on='gen').drop(columns=['gen','simbolo','columna_0']).rename(columns={'Ensembl':'ensembl'})
 z=z.merge(a,how='left',on='ensembl').merge(q,how='left',on='ensembl')
 h=ch.merge(ok[['simbolo','Ensembl']],left_on='gen',right_on='simbolo').rename(columns={'Ensembl':'ensembl'}).drop(columns=['gen','simbolo'])
 z=z.merge(h,how='left',on=['tipo','ensembl'],validate='one_to_one')
 z['p_tres']=np.maximum(z.p,z.ch_p_positivo)
 z['q_tres']=bh(z.p_tres)
 z.to_parquet(DATA/'barrido_unido.parquet',index=False)
 print('Chicago enlazado',z.ch_n.notna().sum(),'p_tres',z.p_tres.min(),'q_tres',z.q_tres.min())
 print('mismos signos',((z.r1>0)&(z.r2>0)&(z.ch_med>0)).sum())
 save(z.nsmallest(200,'p_tres'),'barrido_tres')
 gene=z.drop_duplicates('ensembl')
 ss=[]
 for title,test in [('barrido',z.p.notna()),('ARN_Chicago',z.ch_n.notna()),('BA6',z.d6.notna()),('BA37',z.d37.notna()),('BA6_o_BA37',z.d6.notna()|z.d37.notna()),('variantes',z.p_bonf_gen.notna()),('cuatro',z.ch_n.notna()&(z.d6.notna()|z.d37.notna())&z.p_bonf_gen.notna())]:
  x=z[test];ss.append([title,len(x),x.ensembl.nunique(),x.tipo.nunique()])
 s=pd.DataFrame(ss,columns=['fuente','filas','genes','tipos']);save(s,'barrido_cobertura');print(s.to_string(index=False))
 print(z.nsmallest(5,'p_tres')[['tipo','gen','r1','r2','ch_med','p_tres','q_tres']].round(5).to_string(index=False))
if __name__=='__main__':linkall()
