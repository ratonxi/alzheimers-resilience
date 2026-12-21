from r6_maduro_lee import *
from r6_geo_in import loc,check
import tarfile,io,gzip,re
from scipy.io import mmread
from threadpoolctl import threadpool_limits
import r6_geo_in as geo
PVSEL='VGF SCG2 LGALS1 ADAMTS1 CRHBP FN1 CORT A2M LGI2 KDR FAM150B FOSB FOS DUSP1 FOSL2 GPNMB TH LCN2 ATF3 NR4A1 KLHL40 WIF1 TUBA1C SLC32A1 MYBPC1 HMGA1-PS7 MUSTN1 DNMT3L SPRY4 LYRM7 CENPA CTLA2A SP9 PCDH20 VPS13B RMST CDK15 PAK1IP1 CH25H PFSMC3IP ZCCHC7 GPR171 CACTIN LRP1B KDM5D CSMD1 PHF21B IRF2 RBM45 MRVI1 EML2'.split()
ADDED='NPPC NPPA NPPB NPR1 NPR2 NPR3 FURIN CORIN MME PRKG1 PRKG2 PDE2A PDE5A PDE9A ZZZ3 SENP5 UNC5C CRHR2 EXTL2 ENSG00000274253.6 KCNIP1 GABRG1 COL15A1 CLMN MEPE ADARB2 SCG5 PCSK1N PDYN GAL CRH PENK TAC3 TAC1 RELN LAMP5'.split()
NPGEN=list(dict.fromkeys(GENES+ADDED+PVSEL))
NP=CUBE/'NP';NP.mkdir(exist_ok=True)
def feat(name):return NP/(name+'_genes.parquet')
def readcodes(n):
 t=old(n)
 q=pd.DataFrame(np.full((len(t),len(NPGEN)+1),np.nan,dtype=float),columns=NPGEN+['n'])
 agg=[];blocks=[];acc=[]
 f=NP/(n+'_masas.parquet')
 if f.exists() and feat(n).exists():return
 with tarfile.open(OLD/'cohortes'/n/(n+'_RAW.tar'),'r:')as tar:
  for ic,(g,x) in enumerate(t.groupby('codigo',observed=True,sort=False)):
   members=[m for m in tar if g in m.name and m.isfile()]
   def get(pat):
    a=[m for m in members if re.search(pat,m.name,flags=re.I)]
    assert len(a)==1
    v=tar.extractfile(a[0]).read()
    return gzip.decompress(v) if a[0].name.endswith('.gz') else v
   if any(re.search(r'\.h5(\.gz)?$',m.name)for m in members):
    with h5py.File(io.BytesIO(get(r'\.h5(\.gz)?$')),'r')as h:
     a=h[list(h.keys())[0]]
     genes=a['gene_names' if 'genes' in a else 'features/name'].asstr()[:]
     X=csr_matrix((a['data'][:].astype('int32'),a['indices'][:],a['indptr'][:]),shape=tuple(a['shape'][:][::-1]))
   else:
    genes=pd.read_csv(io.BytesIO(get(r'(?:features|genes).*\.tsv')),sep='\t',header=None)[1].astype(str)
    with threadpool_limits(limits=3):
     X=csr_matrix(mmread(io.BytesIO(get(r'\.mtx')),spmatrix=True).T)
     assert np.array_equal(X.data,X.data.astype('int32'))
   genes=pd.Index(genes)
   valid=~genes.duplicated(keep=False)
   ix=pd.Series(np.arange(len(genes))[valid],index=genes[valid]).reindex(NPGEN,fill_value=-1).to_numpy();use=ix>=0
   assert use[:6].all() and len(genes)==X.shape[1]
   m=X[x.celdas.to_numpy(int)]
   q.loc[x.index,np.array(NPGEN)[use]]=m[:,ix[use]].toarray().astype(float)
   q.loc[x.index,'n']=m.sum(axis=1).A1.astype(float)
   keep=x.qc & x.pred.isin([0,1,2,3,9,10])
   ids=pd.DataFrame(dict(persona=x.persona,region=x.region,grupo=x.dx,cl=x.pred))
   for name,mask in [('principal',keep),('segura',keep&x.acepta),('mil',keep&x.n.between(1500,15000))]:
    if not mask.sum():continue
    for tup,part in ids[mask].groupby(['persona','region','grupo','cl'],observed=True,sort=False):
     a=m[x.index.get_indexer(part.index)]
     obs=a.sum(axis=0).A1
     rec=dict(zip(['persona','region','grupo','cl'],tup))|dict(modelo=name,n=len(part),sum_n=obs.sum(),mediana=x.loc[part.index,'n'].median(),ndup=obs[~valid].sum())
     if acc:assert acc[0].equals(genes[valid])
     else:acc.append(genes[valid])
     agg.append(rec);blocks.append(obs[valid])
   del m,X
   if ic%5==0:print(n,ic,int(use.sum()),len(agg),flush=True)
 check(t,q,'')
 z=pd.read_parquet(file(n));assert np.allclose(z.to_numpy(float),q[z.columns].to_numpy(float),equal_nan=True)
 q.to_parquet(feat(n),index=False)
 pd.DataFrame(agg).to_parquet(f,index=False)
 np.savez_compressed(NP/(n+'_sumas.npz'),genes=acc[0].to_numpy(str),cnt=np.vstack(blocks).astype('int32'))
 print(n,len(q),len(agg),len(acc[0]),flush=True)
def validate():
 p=tab('panel',A/'res');c=[]
 for j in range(7):
  sel=np.load(OLD/f'modelo_rna_{j}.npz')['sel']
  c.append(p.simbolo.iloc[sel].to_list())
 out=pd.DataFrame([dict(gen=s,clasificadores=sum(s in v for v in c)) for s in NPGEN]);save(out,'r6_i_clasificador')
 if __name__=='__main__':print(out[out.gen.isin(ADDED)].query("clasificadores>0").to_string(index=False),flush=True)
if __name__=='__main__':
 validate()
 for n in SERIES[1:]:readcodes(n)
