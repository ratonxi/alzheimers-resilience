from r6_base import *
from scipy.io import mmread
from threadpoolctl import threadpool_limits
import io,gzip,re,tarfile,sys
A46='GSE263468'
SERIES=[A46,'GSE147528','GSE129308','GSE157827','GSE188545']
GENES='''SST VGF GAD1 GAD2 SLC32A1 NTRK2 GRIA4 SLC17A7 LHX6 PVALB VIP GRIA1 GRIA2 NPY RBFOX3
 FOS JUN EGR1 ARC NPAS4 NPTX2 NRN1 SCG2 SCG3 FGF1 INSYN2B CHGA CHGB PCSK1 PCSK2 CPE
 NTRK1 BDNF ERBB4 PDE4B PDE4D SV2A SV2B HCRTR1 HCRTR2 LATS1 LATS2 WWC1
 NMNAT2 NMNAT1 NAMPT SARM1 NOCT CCRN4L MACROD1 SLC25A39 GSR GCLM GCLC GSS NDUFS8 GRHPR
 SLC6A1 SLC12A5 SOX6 CORT SYT1 SYP SNAP25 SYN1 SYN2 DLG4 HOMER1 CAMK2A SSTR1 SSTR2
 RBFOX1 KIF26B MEF2C MAP2 NPTX1 NPTXR NRG1 GPHN SLC25A27 MT-CO1 HSPB1 HSPA1A HIF1A
 DLAT DBT BCKDHB FASN MRPL47 NDUFS1 GABRA1 GABRB2 GABRG2 DNM1 KCNH7 CCK TAC1 THY1'''.split()
assert len(set(GENES))==len(GENES)
def old(n):
 return pd.read_parquet(OLD/'cohortes'/n/('pred46.parquet' if n==A46 else 'predicciones.parquet')).reset_index(drop=True)
def coverage():
 p=tab('panel',A/'res')
 assert np.array_equal(p.orden,np.arange(len(p)))
 s=np.zeros(len(p),int)
 for f in range(7):
  ix=np.load(OLD/f'modelo_rna_{f}.npz')['sel']
  assert ix.dtype.kind in 'ui' and len(ix)==len(np.unique(ix))
  s[ix]+=1
 used=pd.Series(s,index=p.simbolo).reindex(GENES).fillna(0).astype(int).rename('pliegues')
 save(used.reset_index().rename(columns={'simbolo':'gen'}),'r6_clasificador')
 assert not used['SST VGF SLC32A1 NTRK2 GAD1 GAD2'.split()].any()
def loc(genes):
 pos=pd.Series(np.arange(len(genes)),index=genes)
 assert not any(pd.Index(genes)[pd.Index(genes).duplicated()].isin(GENES))
 return pos[~pos.index.duplicated(keep=False)].reindex(GENES,fill_value=-1).to_numpy()
def check(t,q,pre):
 for g in ['n','SST','GAD1','GAD2','LHX6','NTRK2','SLC32A1','GRIA1','GRIA2','RBFOX3','NPY']:
  assert np.array_equal(t[pre+g].to_numpy(float),q[g].to_numpy(float),equal_nan=True), (pre,g,'discordante')
def file(n,layer='counts'):return K/(n+'_'+layer+'.parquet')
def matrix46(layers=('counts','spliced','unspliced')):
 t=old(A46)
 with h5py.File(OLD/'cohortes'/A46/'GSE263468_processed_data.h5ad','r',rdcc_nbytes=32*1024**2) as h:
  genes=h['var/genes'].asstr()[:]
  ix=loc(genes);hit=ix>=0
  assert hit[:10].all()
  for pre in layers:
   if file(A46,pre).exists():continue
   g=h['layers'][pre];ip=g['indptr'][:];shape=g.attrs['shape']
   assert g.attrs['encoding-type']=='csr_matrix' and len(ip)==len(t)+1
   cn=np.full((len(t),len(GENES)),-1,dtype=np.int32);nn=np.zeros(len(t),np.int64)
   for i in range(0,len(t),4096):
    j=min(i+4096,len(t));sl=slice(ip[i],ip[j])
    v=g['data'][sl];assert np.array_equal(v,v.astype(np.int32)) and v.min()>=0
    x=sparse.csr_matrix((v.astype('int32'),g['indices'][sl],(ip[i:j+1]-ip[i]).astype('int32')),shape=(j-i,len(genes)))
    cn[i:j,hit]=x[:,ix[hit]].toarray()
    nn[i:j]=x.sum(axis=1).A1
    if i%102400==0:print(pre,j,flush=True)
   q=pd.DataFrame(cn,columns=GENES);q=q.mask(q<0);q['n']=nn
   check(t,q,pre+'_');q.to_parquet(file(A46,pre),index=False)
   print(A46,pre,len(q),int(hit.sum()),flush=True)
def raw_other(n):
 if file(n).exists(): return
 base=OLD/'cohortes'/n;t=old(n)
 q=pd.DataFrame(np.full((len(t),len(GENES)+1),np.nan,dtype=float),columns=GENES+['n'])
 with tarfile.open(base/(n+'_RAW.tar'),'r:')as tar:
  for ic,(g,x) in enumerate(t.groupby('codigo',observed=True,sort=False)):
   members=[m for m in tar if g in m.name and m.isfile()]
   def get(pat):
    a=[m for m in members if re.search(pat,m.name,flags=re.I)]
    assert len(a)==1
    v=tar.extractfile(a[0]).read()
    return gzip.decompress(v) if v[:2]==b'\x1f\x8b' else v
   if any(re.search(r'\.h5(\.gz)?$',m.name)for m in members):
    with h5py.File(io.BytesIO(get(r'\.h5(\.gz)?$')),'r')as h:
     a=h[list(h.keys())[0]]
     genes=a['gene_names' if 'genes' in a else 'features/name'].asstr()[:]
     X=sparse.csr_matrix((a['data'][:].astype('int32'),a['indices'][:],a['indptr'][:]),shape=tuple(a['shape'][:][::-1]))
   else:
    genes=pd.read_csv(io.BytesIO(get(r'(?:features|genes).*\.tsv')),sep='\t',header=None,keep_default_na=False)[1]
    with threadpool_limits(limits=3):
     X=sparse.csr_matrix(mmread(io.BytesIO(get(r'\.mtx')),spmatrix=True).T)
     assert np.array_equal(X.data,X.data.astype('int32'))
   ix=loc(genes);use=ix>=0
   assert use[:6].all() and len(genes)==X.shape[1]
   m=X[x.celdas.to_numpy(int)]
   q.loc[x.index,np.array(GENES)[use]]=m[:,ix[use]].toarray().astype(float)
   q.loc[x.index,'n']=m.sum(axis=1).A1.astype(float)
   del m,X
   if ic%5==0:print(n,ic,int(use.sum()),flush=True)
 check(t,q,'')
 q.to_parquet(file(n),index=False)
 print(n,len(q),flush=True)
if __name__=='__main__':
 coverage()
 if len(sys.argv)>1 and sys.argv[1]=='46':matrix46()
 else:
  for s in SERIES[1:]:raw_other(s)
