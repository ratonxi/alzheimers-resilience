from hurst_recuperar import path_mito,complexes,ROMA
from base import *
from pares_arn import checked
import gzip,io
GEO={'GSE12685_series_matrix.txt.gz':'b64616dc287f0896a69b0bd1a7a26ae0156b56fc72a78eab144fe603d2b67d3e','GPL96.annot.gz':'88e0b22362bac779eb220b3b185c80faa6510a92b9358eaad159a561ab4351c4'}
def gpl():
 with gzip.open(checked(F,'GPL96.annot.gz',GEO),'rt',encoding='utf8',errors='replace') as f:
  text=''.join(s for s in f if not s.startswith(('#','!','^')))
 return pd.read_csv(io.StringIO(text),sep='\t',dtype=str,usecols=['ID','Gene symbol','Gene ID'],quoting=3).fillna('')
def map0():
 mt=path_mito()
 common=tab('cv_pesos').query("variante=='nueva' and cobertura=='comun' and area=='BA37' and grupo!='IF'").set_index('gen').grupo
 assert len(common)==63 and common.index.is_unique
 v=mt[['HumanGeneID','UniProt','EnsemblGeneID_mapping_version_20200130']].rename(columns={'HumanGeneID':'entrez','EnsemblGeneID_mapping_version_20200130':'ens'})
 v.entrez=v.entrez.map(lambda x:str(int(x)) if re.fullmatch(r'[0-9]+(?:\.0+)?',str(x)) else str(x))
 v['panel']=common
 v['complejo']=pd.Series({p:k for k,y in complexes().items() for p in y})
 save(v.rename_axis('gen').reset_index(),'arn_mito')
 assert v.entrez.is_unique
 hs=pd.read_csv(C/'hgnc_complete_set_2023-07-01.txt',sep='\t',dtype=str,usecols=['status','symbol','prev_symbol','entrez_id','ensembl_gene_id']).fillna('')
 hs=hs.loc[hs.status.eq('Approved')]
 hs=hs.loc[hs.entrez_id.ne('')&~hs.entrez_id.duplicated(keep=False)].set_index('entrez_id')
 hs['gen']=v.rename_axis('gen').reset_index().set_index('entrez').gen
 hs['gen']=hs.gen.fillna(hs.symbol)
 g=gpl();assert g.ID.is_unique and len(g)==22283
 g.columns=['sonda','simbolo_GPL','entrez']
 assert g.entrez.str.contains('/').any()
 g['entra']=g.entrez.str.fullmatch('[0-9]+')&g.simbolo_GPL.str.fullmatch('[A-Za-z0-9._-]+')
 g['gen']=g.entrez.map(hs.gen).where(g.entra)
 g['ens']=g.entrez.map(hs.ensembl_gene_id).where(g.entra)
 g['entra']=g.gen.notna()
 assert g[g.entra].groupby('gen').entrez.nunique().max()==1
 g['historico']=g.entra&(g.gen!=g.simbolo_GPL)
 save(g,'arn_sondas')
 print(len(g),g.entra.sum(),g.gen.nunique(),g.historico.sum(),len(set(g.gen)&set(common.index)),set(common.index)-set(g.gen))
 print('s1',g.gen.isin(['VGF','NRN1','EEF1A2','ATP8A1','NDUFS8','DBT','PAFAH1B3']).sum())
if __name__=='__main__':map0()
