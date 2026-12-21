from vgf_fuente import *
from pathlib import Path
import pyarrow as pa,pyarrow.parquet as pq
def hurst_path():return C/'peptidos_hurst_norm.parquet'
KEYS=['Confidence','Sequence','Annotated Sequence','Modifications','Qvality q-value','# Protein Groups','# Proteins','# PSMs','Master Protein Accessions','Positions in Master Proteins','Protein Accessions','Sequence Length','# Missed Cleavages']
def verify():
 v=vscan()
 w=pd.read_parquet(hurst_path(),filters=[('Master Protein Accessions','in',list(VGFMAP.values()))])
 u=v[v['Master Protein Accessions'].isin(list(VGFMAP.values()))]
 assert len(w)==len(u)
 assert np.array_equal(u.Sequence,w.Sequence)
 a=qq(u);b=qq(w)
 assert np.allclose(a,b,equal_nan=True,rtol=1.e-11)
 print('control VGF',len(w),a.notna().sum().sum(),flush=True)
def go():
 fn=next(C.glob('pride_040*PeptideGroups.txt'))
 cache=hurst_path()
 if not cache.exists():
  assert digest(fn)==fn.with_name(fn.name+'.miembro.tsv').read_text(encoding='UTF8').splitlines()[1].split('\t')[2]
  print('fuente verificada',flush=True)
  header=list(pd.read_csv(fn,sep='\t',nrows=0))
  ab=[j for j in header if j.startswith('Abundances (Normalized): F')]
  assert len(ab)==286
  typ={k:'float64' for k in ab+KEYS if k in ab or k.startswith('#') or k in ['Qvality q-value','Sequence Length']}
  typ.update({k:'str' for k in KEYS if k not in typ})
  temp=cache.with_suffix('.partial.parquet')
  writer=None
  counts=0;good=0;nq=0
  with pd.read_csv(fn,sep='\t',chunksize=2500,usecols=KEYS+ab,dtype=typ,na_values=['n/a','N/A'],low_memory=False) as reader:
   try:
    for s,blk in enumerate(reader):
     x=blk[KEYS+ab]
     assert x[ab].min().min()>=0 and x.Sequence.notna().all()
     counts+=len(x);good+=x.Confidence.eq('High').sum();nq+=x[ab].count().sum()
     z=pa.Table.from_pandas(x,preserve_index=False)
     if writer is None:writer=pq.ParquetWriter(temp,z.schema,compression='snappy')
     writer.write_table(z)
     if s%10==0:print(s,counts,good,nq,flush=True)
   finally:
    if writer:writer.close()
  assert pq.ParquetFile(temp).metadata.num_rows==counts
  temp.replace(cache)
  print('terminado',counts,good,nq,digest(cache),flush=True)
 verify()
if __name__=='__main__':go()
