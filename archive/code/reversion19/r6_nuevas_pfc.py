from r6_nuevas_rds import *
import h5py
def geo272():
 out=[]
 for f in sorted(P.glob('GSE272082-*series_matrix.txt.gz')):
  rows=[r for r in csv.reader(gzip.open(f,'rt',encoding='utf8'),delimiter='\t')if r]
  c=[r for r in rows if 'characteristics' in r[0]]
  urls=next(r for r in rows if 'supplementary_file_1'in r[0])
  for a,b,v in zip(c[0][1:],c[1][1:],urls[1:]):
   if v.endswith('filtered_feature_bc_matrix.h5') and a=='tissue: Prefrontal cortex':
    assert v.startswith('ftp://ftp.ncbi.nlm.nih.gov/geo/samples/') and b in ['disease state: Control','disease state: sEOAD']
    out.append((v.replace('ftp://','https://'),int('Control'not in b),int('24676'in f.name)))
 assert len(out)==9 and len(set(out))==9 and sum(z[1] for z in out)==4
 return out
def one272(trio):
 i,(url,d,l)=trio
 p='272082_PFC_'+str(i)+'.h5'
 try:
  f=public(p,url,limit=800*2**20,root=P,wait=120)
  with h5py.File(f) as h:
   assert 'matrix'in h
   print(i,f.stat().st_size,h['matrix/shape'][:],np.unique(h['matrix/features/feature_type'].asstr()[:],return_counts=True),flush=True)
 except requests.RequestException as e:print(type(e),i,flush=True)
def get272():
 with ThreadPoolExecutor(max_workers=2)as pool:
  list(pool.map(one272,enumerate(geo272())))
def make222():
 p=P/'GSE222494_BrainFRONTAL_metadata.csv.gz'
 d=pd.read_csv(p,index_col=0,low_memory=False)
 path=P/'GSE222494_BrainFRONTAL_counts.csv.gz'
 ys=[];vv=[];cols=[];ii=[0]
 with gzip.open(path,'rb')as a:
  codes=next(csv.reader([a.readline().decode('utf-8')]))[1:]
  assert pd.Index(codes).equals(d.index)
  for j,line in enumerate(a):
   gene,q=line.split(b',',1);cols.append(gene.decode().strip('"'))
   data=np.fromstring(q,sep=',',dtype=np.int32)
   assert len(data)==len(codes) and data.min()>=0 and b'.'not in q
   y=np.flatnonzero(data);ys.append(y.astype(np.int32));vv.append(data[y]);ii.append(ii[-1]+len(y))
   if j%5000==0:print(j,ii[-1],flush=True)
 print('genes',len(cols),len(set(cols)))
 m=sparse.csc_matrix((np.concatenate(vv),np.concatenate(ys),np.asarray(ii)),shape=(len(d),len(cols))).tocsr()
 print('coincidencias',np.mean(m.sum(axis=1).A1==d.nCount_RNA),np.mean(np.diff(m.indptr)==d.nFeature_RNA),flush=True)
 assert len(cols)==len(set(cols)) and np.array_equal(m.sum(axis=1).A1,d.nCount_RNA) and np.array_equal(np.diff(m.indptr),d.nFeature_RNA)
 writefast('222494',m,cols)
 d.reset_index(drop=True).to_parquet(P/'222494_orden.parquet')
if __name__=='__main__':
 get272();make222()
