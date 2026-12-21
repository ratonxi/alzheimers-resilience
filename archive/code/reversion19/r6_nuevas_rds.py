from r6_nuevas_fuentes import *
import rdata, pandas as pd, numpy as np
from scipy import sparse
import warnings
def epi():
 file=P/'GSE297004_metadata_all_neurons.rds'
 t=rdata.read_rds(file)
 print(type(t),t.shape,flush=True)
 if isinstance(t,pd.DataFrame):
  print(list(zip(t.columns,t.nunique()))[:60],flush=True)
  t.to_parquet(P/'297004_meta.parquet')
def unpack_rds(path):
 # XDR de R, matriz dispersa en S4. Únicamente se extraen los slots numéricos y sus nombres.
 import mmap
 with path.open('rb') as f:
  head=f.read(4)
  if head.startswith(b'X\n'):
   mm=mmap.mmap(f.fileno(),0,access=mmap.ACCESS_READ)
   z=rdata.parser.parse_data(mm,extension='.rds')
  else:
   z=rdata.parser.parse_file(path,extension='.rds')
 return z
def slots(x):
 r=x.attributes
 while r is not None and r.info.type.name not in ['NILVALUE','NIL']:
  key=r.tag
  while key.info.type.name=='REF':key=key.referenced_object
  assert key.info.type.name=='SYM'
  name=rdata.conversion.convert(key)
  yield str(name), r.value[0]
  r=r.value[1]
def conv(obj):
 with warnings.catch_warnings():
  warnings.simplefilter('ignore');return rdata.conversion.convert(obj)
def matrix(obj):
 keys=dict(slots(obj));print('estructura dispersa',list(keys),flush=True)
 assert {'p','i','x','Dim','Dimnames'}<=set(keys)
 shape=tuple(conv(keys['Dim']));print('dim',shape,flush=True)
 names=conv(keys['Dimnames'])
 idx=np.asarray(keys['i'].value,dtype=np.int32);ptr=np.asarray(keys['p'].value,dtype=np.int32)
 assert ptr[-1]==len(idx)==len(keys['x'].value) and len(ptr)==shape[1]+1
 genes,cols=[pd.Index(np.asarray(t).astype(str))for t in names]
 print('nombres',len(genes),len(cols),genes.nunique(),cols.nunique(),flush=True)
 assert genes.is_unique and cols.is_unique and len(genes)==shape[0] and len(cols)==shape[1]
 raw=keys['x'].value
 assert raw.ndim==1
 data=np.empty(len(raw),np.int32)
 for first in range(0,len(data),5_000_000):
  e=slice(first,first+5_000_000);x=np.asarray(raw[e])
  assert np.min(x)>=0 and np.array_equal(x,x.astype(np.int32))
  data[e]=x
 XX=sparse.csr_matrix((data,idx,ptr),shape=shape[::-1])
 assert XX.has_canonical_format
 XX.eliminate_zeros()
 return XX,genes,cols
def writefast(key,x,g):
 for name,v in [('n',x.data),('ii',x.indices),('pp',x.indptr),('genes',np.asarray(g).astype(str))]:
  p=P/f'{key}_{name}.npy';q=p.with_suffix('.partial')
  with q.open('wb')as f:np.save(f,v)
  q.replace(p)
def make297():
 fname=P/'GSE297004_counts_all_neurons.rds'
 t=pd.read_parquet(P/'297004_meta.parquet')
 print('leyendo estructura',flush=True)
 z=unpack_rds(fname)
 print(z.object.info.type.name,flush=True)
 x,g,b=matrix(z.object)
 if b.equals(t.index):print('mismo índice')
 elif set(b)==set(t.index):t=t.loc[b]
 elif set(b)==set(t.barcode):t=t.set_index('barcode',drop=False).loc[b]
 else:raise ValueError((len(t.index.intersection(b)),len(b.intersection(t.barcode))))
 u=x.sum(axis=1).A1;w=np.diff(x.indptr)
 for col,v in [('nCount_RNA',u),('nFeature_RNA',w),('total_counts',u),('total_features_by_counts',w)]:
  print(col,int((v==t[col]).sum()),np.corrcoef(v,t[col].to_numpy(float))[0,1],flush=True)
 assert np.array_equal(u,t.nCount_RNA) and np.array_equal(w,t.nFeature_RNA)
 writefast('297004',x,g)
 t.reset_index(drop=True).to_parquet(P/'297004_orden.parquet')
 print('procesado',flush=True)
def peek287():
 z=unpack_rds(P/'GSE287652_Inh_neu.rds')
 h=dict(slots(z.object));print('S4',list(h),flush=True)
 print('capas',h['assays'].info.type.name,len(h['assays'].value),flush=True)
 m=conv(h['meta.data']);print('columnas',m.shape,list(m)[:33],flush=True)
 l=conv(h['assays'].attributes)
 print('lista de capas',list(l['names']),flush=True)
 a=h['assays'].value[list(l['names']).index('RNA')]
 tab=dict(slots(a));print('slots',list(tab),flush=True)
 x,g,b=matrix(tab['counts'])
 print('coinciden',b.equals(m.index),np.array_equal(x.sum(axis=1).A1,m.nCount_RNA),flush=True)
 assert b.equals(m.index) and np.array_equal(x.sum(axis=1).A1,m.nCount_RNA)
 writefast('287652',x,g)
 m.reset_index(drop=True).to_parquet(P/'287652_orden.parquet')

if __name__=='__main__':
 epi();make297();peek287()
