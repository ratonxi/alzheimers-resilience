from comun import *
import pyarrow as pa,pyarrow.csv as pc,pyarrow.parquet as pq,pyarrow.compute as cp
def meta(code):
 k=code+'_csv';dest=DATA/(k+'.parquet')
 if not dest.exists():
  fs=['exp_component_name','Donor ID','method','library_prep','Number of UMIs','Genes detected','Doublet score','Fraction mitochondrial UMIs','Severely Affected Donor','Class','Subclass','Supertype']
  if k=='atac_csv':fs+=['Number of detected peaks','Number of fragments','Nucleosome ratio','Used in ATAC analysis']
  else:fs+=['Used in analysis']
  tmp=pc.read_csv(DATA/files[k],read_options=pc.ReadOptions(block_size=8*2**20),convert_options=pc.ConvertOptions(include_columns=fs,strings_can_be_null=True,column_types={col:pa.string() for col in fs}))
  pq.write_table(tmp,dest,compression='zstd')
 q=pd.read_parquet(dest)
 q=q.rename(columns={'exp_component_name':'key','Number of UMIs':'n','Genes detected':'g','Doublet score':'db','Fraction mitochondrial UMIs':'mito','Number of detected peaks':'peaks','Number of fragments':'frag','Nucleosome ratio':'nuc','Used in ATAC analysis':'use','Used in analysis':'use','Severely Affected Donor':'severe','Class':'cls','Subclass':'sub','Supertype':'sup','library_prep':'lib'})
 for c in set(q.columns)&{'n','g','db','mito','peaks','frag','nuc'}:q[c]=pd.to_numeric(q[c],errors='coerce')
 q['id']=q['Donor ID'].map(P.reset_index().set_index('Donor ID').id)
 q=q.drop(columns='Donor ID')
 print(code,q.shape,q.key.duplicated().sum(),q.id.isna().sum(),q.id.nunique(),q.lib.nunique(),q['sub'].unique())
 print(q.groupby(['method','use'],dropna=False).agg(n=('id','size'),m=('sub','count'),g=('g','median'),nD=('id','nunique')))
 print(q.groupby('method').key.first())
 return q
if __name__=='__main__':
 a=meta('atac');r=meta('rna')
 assert a.key.is_unique and r.key.is_unique
 print('match',a.key.isin(r.key).sum())
 print('libmatch',a.lib.isin(r.lib).sum())
 a.to_parquet(DATA/'atac.parquet')
 r.to_parquet(DATA/'rna.parquet')
 u=a.join(r.set_index('key')[['method','use','id','sub','n']],on='key',rsuffix='r')
 print(u.groupby(['method','use','methodr','user'],dropna=False).agg(n=('key','size'),a=('sub','count'),r=('subr','count'),p=('peaks','median'),u=('nr','median')))
 print('identidades mal', (u.idr.notna()&(u.id!=u.idr)).sum())
