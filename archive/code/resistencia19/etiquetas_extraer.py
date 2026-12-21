from extraer_geo import *
from multi_extraer import source as regional
from extra_l4 import dst as f46,root as r46
import gc
def verify():
 for j in range(7):
  k=np.load(DATA/f'modelo_rna_{j}.npz')['sel']
  assert not PANELG.iloc[k].simbolo.isin(['SST','VGF']).any()
target='SST VGF GAD1 GAD2 CHGA CHGB SCG2 SCG3 FGF1 CORT NPY VIP PVALB SYP SNAP25 RPLP0 TTR NRN1 NPTX2 SST-AS1 SLC17A7 PCSK1'.split()
def indexer(names):
 lk=pd.Series(np.arange(len(names)),index=names)
 lut=lk[~lk.index.duplicated(keep=False)].reindex(target)
 assert not lut.loc[['VGF','SST']].isna().any()
 return lut
def h5(h,kind,ann):
 x=h[kind]; ip=x['indptr'][:];nr=len(ip)-1
 lut=indexer(ann)
 order=np.full(len(ann),-1,dtype='int16');order[lut.dropna().to_numpy(int)]=np.flatnonzero(lut.notna())
 out=np.zeros((nr,len(target)),np.int32)
 tot=np.zeros(nr,np.int64)
 for start in range(0,nr,4096):
  end=min(nr,start+4096);s=slice(ip[start],ip[end])
  g=order[x['indices'].astype('int32')[s]];v=x['data'].astype('int32')[s]
  k=np.flatnonzero(g>=0)
  rr=np.searchsorted(ip[start:end+1]-ip[start],k,side='right')-1
  np.add.at(out,(rr+start,g[k]),v[k])
  if np.all(np.diff(ip[start:end+1])>0):tot[start:end]=np.add.reduceat(v,ip[start:end]-ip[start],dtype='int64')
  else:tot[start:end]=np.diff(np.r_[0,np.cumsum(v,dtype='int64')][ip[start:end+1]-ip[start]])
  if start%81920==0:print(kind,start,nr,flush=True)
 f=pd.DataFrame(out,columns=target)
 for col in lut.index[lut.isna()]:f[col]=np.nan
 f['n']=tot
 return f
def seattle(code):
 dst=DATA/f'par_{code}.parquet'
 if dst.exists():return
 print(code,regional(code),flush=True)
 with h5py.File(regional(code),'r') as h:
  ann=h['var/index'].asstr()[:]
  d=h5(h,'layers/UMIs',ann)
  d['lib']=readcol(h['obs'],'sample_name').astype(str)
  assert d.lib.ne('').all()
  if code=='MTG':
   from multi_extraer import mtg
   z=mtg()
  else:z=pd.read_parquet(DATA/f'multi_{code}.parquet')
  for col in ['n','SST','VIP','PVALB','GAD1','GAD2']:
   assert np.array_equal(d[col],z[col]),(col,len(d))
  print('comprobado',code,len(d),d.VGF.sum(),flush=True)
  d.to_parquet(dst,index=False)
def extra():
 z=pd.read_parquet(r46/'pred46.parquet')
 with h5py.File(f46,'r') as h:
  ann=readcol(h['var'],'genes')
  for k in ['counts','spliced','unspliced']:
   dst=DATA/f'par_46_{k}.parquet'
   if dst.exists():continue
   d=h5(h,'layers/'+k,ann)
   for col in ['n','SST','VIP','PVALB','GAD1','GAD2']:
    assert np.array_equal(d[col],z[k+'_'+col])
   print('comprobado',k,len(d),d.VGF.sum(),flush=True)
   d.to_parquet(dst,index=False)
def geo(num):
 dst=DATA/('par_'+num+'.parquet')
 if dst.exists():return
 root=DIR/('GSE'+num)
 z=pd.read_parquet(root/'predicciones.parquet');zz=[]
 with tarfile.open(root/('GSE'+num+'_RAW.tar'),'r:') as t:
  for key,sample in z.groupby('codigo',sort=False):
   members=[m for m in t if key in m.name and m.isfile()]
   def get(pattern):
    sel=[m for m in members if re.search(pattern,m.name,re.I)]
    assert len(sel)==1
    b=t.extractfile(sel[0]).read()
    return gzip.decompress(b) if b[:2]==b'\x1f\x8b' else b
   if any(re.search(r'\.h5(\.gz)?$',m.name) for m in members):
    ann,x=readh(get(r'\.h5(\.gz)?$'))
   else:
    ann=pd.read_csv(io.BytesIO(get(r'(?:features|genes).*\.tsv')),sep='\t',header=None,keep_default_na=False)
    x=mm(get(r'\.mtx'))
   cols=indexer(ann[1].astype(str).to_numpy()).dropna()
   y=x[sample.celdas.to_numpy()]
   d=pd.DataFrame(y[:,cols.to_numpy(int)].toarray(),columns=cols.index,index=sample.index)
   d['n']=np.asarray(y.sum(axis=1)).ravel()
   for col in ['n','SST','VIP','PVALB','GAD1','GAD2']:
    assert np.array_equal(d[col],sample[col]),(key,col)
   zz.append(d);del x,y;gc.collect()
 d=pd.concat(zz).sort_index();assert d.index.equals(z.index)
 print('comprobado',num,len(d),d.VGF.sum(),flush=True)
 d.to_parquet(dst,index=False)
if __name__=='__main__':
 verify()
 for s in sys.argv[1:]:
  if s=='46':extra()
  elif s.isdigit():geo(s)
  else:seattle(s)
  gc.collect()
