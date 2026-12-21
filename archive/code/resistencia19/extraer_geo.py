from comun import *
from cohortes_abiertas import DIR
from programas import *
import tarfile,io,gzip,re
from scipy.io import mmread
from threadpoolctl import threadpool_limits
PANELG=read(R/'panel.tsv');NMARK=len(PANELG)
def meta(num):
 rows=list(csv.reader((DIR/('GSE'+num)/'meta.txt').read_text(encoding='utf8').splitlines(),delimiter='\t'))
 def info(x):return next(r[1:] for r in rows if r[0]==x)
 ids=info('!Sample_geo_accession')
 tb=pd.DataFrame({'gsm':ids,'nombre':info('!Sample_title')})
 for row in rows:
  if row[0]=='!Sample_characteristics_ch1' and len(row)>1:
   col=row[1].split(':')[0];tb[col]=[v.split(': ',1)[-1] for v in row[1:]]
 return tb
def matrix(gens,filetype,xx):
 names=gens[0].astype(str).str.split('.').str[0]
 syms=gens[1].astype(str)
 assert len(names)==xx.shape[1],(len(names),xx.shape)
 def mp(values,reference):
  lut=pd.Series(np.arange(len(reference)),index=reference)
  return values.map(lut[~lut.index.duplicated(keep=False)]).fillna(-1).to_numpy(int)
 pos=mp(names,PANELG.Ensembl)
 alt=mp(syms,PANELG.simbolo)
 alt[(syms.duplicated(keep=False))|np.isin(alt,pos)]=-1
 pos[(pos<0)&(alt>=0)]=alt[(pos<0)&(alt>=0)]
 valid=np.flatnonzero(pos>=0)
 assert len(np.unique(pos[valid]))<=len(valid)
 size=xx.sum(axis=1).A1
 det=np.diff(xx.indptr)
 mt=syms.str.startswith('MT-').to_numpy()
 counts=np.asarray(xx[:,mt].sum(1)).ravel()
 mask=(size>=350)&(det>=200) if filetype!='spot' else np.ones(len(size),bool)
 a=xx[mask]
 # Es posible que una misma referencia tenga varias versiones del mismo gen. Se suman solo las versiones de Ensembl observadas.
 mapper=sparse.csr_matrix((np.ones(len(valid),np.int32),(valid,pos[valid])),shape=(len(pos),NMARK))
 sub=(a@mapper).toarray()
 assert np.all(sub>=0) and sub.max()<65535
 return sub.astype('uint16'),size[mask],det[mask],counts[mask],np.unique(pos[valid]),np.flatnonzero(mask),int(mt.sum())
def mm(bytes0):
 b=gzip.decompress(bytes0) if bytes0[:2]==b'\x1f\x8b' else bytes0
 with threadpool_limits(limits=5):
  x=sparse.csr_matrix(mmread(io.BytesIO(b)).T)
 x.eliminate_zeros()
 assert np.min(x.data)>=0 and np.array_equal(x.data,x.data.astype('int32'))
 return x.astype('int32')
def readh(f):
 with h5py.File(io.BytesIO(f),'r') as h:
  g=h[list(h.keys())[0]]
  if 'genes' in g:ann=pd.DataFrame({0:g['genes'].asstr()[:],1:g['gene_names'].asstr()[:]})
  else:ann=pd.DataFrame({0:g['features/id'].asstr()[:],1:g['features/name'].asstr()[:]})
  mat=sparse.csr_matrix((g['data'][:].astype('int32'),g['indices'][:],g['indptr'][:]),shape=tuple(g['shape'][:][::-1]))
  return ann,mat
def prepare(num):
 root=DIR/('GSE'+num);out=root/'panel';out.mkdir(exist_ok=True)
 tab=meta(num);tab.to_csv(root/'muestras.tsv',sep='\t',index=False)
 rows=[]
 def one(key,ann,mat,bc=None):
  pth=out/(key+'.npz')
  filetype='spot' if num=='220442' else 'nucleo'
  sub,n,g,mt,cols,ii,nmt=matrix(ann,filetype,mat)
  np.savez(pth,X=sub,n=n,g=g,mt=mt,coverage=cols,ii=ii,bc=bc if bc is not None else np.empty(0))
  rows.append([key,len(ann),mat.shape[0],mat.nnz,len(cols),len(ii),np.median(n),nmt,PANELG[PANELG.simbolo.isin(['SST','GAD1','VIP','PVALB'])].orden.isin(cols).sum()])
  print(num,*rows[-1])
 if num=='220442':
  src=root/'GSE220442_counts_and_images.tar.gz'
  with tarfile.open(src,'r|gz') as t:
   files={}
   for m in t:
    if m.isfile() and 'filtered_feature_bc_matrix/' in m.name:
     key=m.name.split('/')[1];f=files.setdefault(key,{})
     f[m.name.split('/')[-1]]=t.extractfile(m).read()
     if len(f)==3:
      ann=pd.read_csv(io.BytesIO(gzip.decompress(f['features.tsv.gz'])),sep='\t',header=None)
      bc=np.array(gzip.decompress(f['barcodes.tsv.gz']).decode().splitlines())
      one(key,ann,mm(f['matrix.mtx.gz']),bc)
      files.pop(key)
 else:
  with tarfile.open(root/('GSE'+num+'_RAW.tar'),'r:') as t:
   for row in tab.itertuples():
    key=row.gsm;members=[m for m in t if key in m.name and m.isfile()]
    if num=='129308' and (not row.nombre.endswith('-MAP2') or row.nombre.startswith('6b-')):continue
    def get(s):
     sub=[m for m in members if re.search(s,m.name,flags=re.I)]
     assert len(sub)==1,(key,s,[m.name for m in members])
     b=t.extractfile(sub[0]).read()
     if b[:2]==b'\x1f\x8b':b=gzip.decompress(b)
     return b
    if any(re.search(r'\.h5(\.gz)?$',m.name) for m in members):
     ann,x=readh(get(r'\.h5(\.gz)?$'));one(key,ann,x);del x
    elif any('.mtx' in m.name for m in members):
     ann=pd.read_csv(io.BytesIO(get(r'(?:features|genes).*\.tsv')),sep='\t',header=None,keep_default_na=False)
     one(key,ann,mm(get(r'\.mtx')))
    else:raise NotImplementedError([m.name for m in members])
 save(pd.DataFrame(rows,columns=['codigo','genes','n_entrada','valores','panel','n_minimo','med_UMI','genes_mito','cuatro']),'geo'+num+'_esquema')
if __name__=='__main__':
 for num in sys.argv[1:]:prepare(num)
