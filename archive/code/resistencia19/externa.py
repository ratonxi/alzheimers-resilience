from estadistica import *
from programas import *
from collections import defaultdict
ref=D.parent/'neuronas17'
mit=B/'mit'
def extract():
 funcs=['gpath','nft','tangles','plaq_n']
 gene_set=set('GRIA1 GRIA2 GRIA3 GRIA4 ADARB1 ADAR ADARB2 SST SSTR1 SSTR2 SSTR3 SSTR4 SSTR5 VIP PVALB NPY LHX6 GAD1 GAD2 SLC32A1 RBFOX1 KIF26B MEF2C RELN OXTR ALG1 LINC02444 NAMPT NMNAT2 SARM1 WWC1 NRN1 SLC25A27 MRPS15 IRGQ'.split())|set(' '.join(PANEL.values()).split())
 gene_set.update(read(R/'barrido_top.tsv').gen.dropna().tolist())
 for m in ['GRIA1','GRIA2','SST','PVALB','VIP']:assert m in gene_set
 rows=[];sources=[]
 for label in funcs:
  for path in (mit/'multi'/('cognition_'+label+'_corrected')/'cogng_random_slope').glob('*.csv'):
   cl=path.name.split('_cogng_random_slope')[0];cls=None
   if 'VIP' in cl:cls='Vip'
   elif 'PVALB' in cl and 'Chandelier' not in cl:cls='Pvalb'
   elif 'SST' in cl:cls='Sst'
   elif 'LAMP5' in cl:cls='Lamp5'
   elif 'Exc L2-3' in cl:cls='L2/3 IT'
   elif 'Exc L4-5' in cl:cls='L4 IT'
   elif 'Exc L6 THEMIS' in cl:cls='L6 IT'
   elif 'Exc L5-6 RORB' in cl:cls='L5 IT'
   elif cl=='Ast':cls='Astrocyte'
   elif cl=='Mic':cls='Immune'
   if cls is None:continue
   d=pd.read_csv(path);d=d[d.gene.isin(gene_set)].copy()
   d['region']='multirregion';d['ajuste']=label;d['tipo']=cls
   sources.append([str(path.relative_to(B)).replace(os.sep,'/'),hashlib.sha256(path.read_bytes()).hexdigest()])
   rows.append(d[['ajuste','tipo','cluster_id','gene','logFC','logCPM','p_val','p_adj.loc','p_adj.glb']])
 z=pd.concat(rows).rename(columns={'gene':'gen','p_adj.loc':'q_local','p_adj.glb':'q_publicada'})
 save(z,'chicago_ARN')
 t=pd.DataFrame(sources,columns=['ruta','sha256']);old=pd.read_csv(mit/'origen.tsv',sep='\t',header=None,names=['ruta','bytes','hash','url'])
 check=t.merge(old,on='ruta',how='left')
 print('fuentes',len(t),check.url.notna().sum(),(check.sha256==check.hash).sum())
 save(check,'chicago_fuentes')
 focus=z[(z.tipo=='Vip')&z.gen.isin(['GRIA1','GRIA2','OXTR'])]
 print(focus[focus.ajuste=='gpath'][['gen','cluster_id','logFC','p_val','q_publicada']].round(4).to_string(index=False))
 z0=z[z.ajuste=='gpath']
 zz=z0.groupby(['tipo','gen']).agg(subclases=('cluster_id','nunique'),mediana=('logFC','median'),positivas=('logFC',lambda s:(s>0).sum()),p_min=('p_val','min'),q_min=('q_publicada','min')).reset_index()
 save(zz,'chicago_resumen')
 prot=read(ref/'chicago/proteinas.tsv')
 prot=prot[prot.gen.isin(gene_set)]
 save(prot,'chicago_proteinas')
 dup=read(ref/'chicago/entradas_multiples.tsv');save(dup[dup.gen.isin(gene_set)],'chicago_duplicadas')
 q=[]
 for k in ['COGRES','COGRES_NC','GLOBALRES','GLOBALRES_NC']:
  g=read(ref/'genetica'/(k+'.tsv'))
  g=g[g.gen.isin(gene_set)].copy();g['rasgo']=k;q.append(g)
 a=pd.concat(q);save(a,'genetica')
 print(a[a.gen.isin(['GRIA1','GRIA2'])&(a.rasgo=='COGRES')][['gen','n_variantes','p_min','p_bonf_gen','p_bonf_genoma']].to_string(index=False))
 src=read(R/'barrido_top.tsv')
 src=src.merge(zz,on=['gen','tipo'],how='left')
 src=src.merge(prot[['gen','d6','d37','p6','p37','q6','q37','n_BA']],on='gen',how='left')
 src=src.merge(a[a.rasgo=='COGRES'][['ENSG','p_bonf_gen','p_bonf_genoma']],left_on='ensembl',right_on='ENSG',how='left')
 save(src,'externa_top')
if __name__=='__main__':extract()
