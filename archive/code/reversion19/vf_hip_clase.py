from vf_hip_lector import *
from scipy import stats
from sklearn.decomposition import PCA
from sklearn.cluster import KMeans
from threadpoolctl import threadpool_limits
from functools import lru_cache
import sys
VFG='VGF SCG2 SCG3 CHGB CHGA CPE PCSK1 PCSK2 PCSK1N SCG5 BDNF NPTX1 NPTX2 NPTXR NTRK2 NTRK1 NRN1 CRHBP'.split()
INH='GAD1 GAD2 SLC32A1 GAT1 SLC6A1 ERBB4 KIT PVALB VIP LAMP5 CORT RELN NXPH1 LHX6 SLC17A7 CAMK2A CALB1 CALB2'.split()
OTHER='SST CCK CRH TAC1 PENK NPY PDYN ADCYAP1 NPY2R TAC2 NTS FOXP2 PAM HCRTR1 NPY1R OPRM1 DUSP6 TMEM97'.split()
PRE='SYP SYN1 SYT1 SNAP25 STXBP1 RPH3A FOS EGR1 FOSB ARC NPAS4 JUN JUNB SGK1 HOMER1 DDIT3 RSRP1 LONP1 NRXN3 NRXN2 NRXN1 CAP2 FBXW7 ATP6V1D ATP6V1A'.split()
SIMPLE=VFG+INH+OTHER+PRE
def smith(f,tag):
 return pd.read_csv(f/('PMC6881117__elife-47889-supp'+str(tag)+'.csv'),skiprows={3:3,5:4}[tag]).dropna(subset=['Gene']).assign(sym=lambda x:x.Gene.str.upper()).set_index('sym')
def outgenes(f):
 return set(SIMPLE)|set(smith(f,3).index)|set(smith(f,5).index)
def log_counts(t,g,x,exclude):
 allow=~g.isin(exclude)&~g.duplicated(keep=False)&~g.str.match('^(RP[SL][0-9]|MT-|HBA-|HBB-|MALAT1|GM[0-9])')
 ok=(x.getnnz(axis=1)>=70)&allow
 b=x[ok].astype(np.float32)
 b.data*=np.asarray(1.e4/t.total.to_numpy(),dtype=np.float32)[b.indices]
 np.log1p(b.data,out=b.data)
 m=b.mean(axis=1,dtype=float).A1
 var=b.power(2).mean(axis=1,dtype=float).A1-m*m
 sc=np.log((var+1.e-6)/(m+1.e-6))
 for ix in np.array_split(np.argsort(m),32):sc[ix]=(sc[ix]-np.median(sc[ix]))/max(.01,stats.median_abs_deviation(sc[ix]))
 h=np.argsort(-sc)[:2200]
 assert not set(g[ok][h])&set(exclude)
 q=b[h].tocsr()
 weights=1./np.sqrt(.015+var[h])
 q.data*=np.repeat(weights.astype('f'),np.diff(q.indptr))
 np.clip(q.data,0.,10.,out=q.data)
 return q.T.tocsr(),g[ok][h]
def axes(t,g,x,src,cache):
 # El cache se identifica por las entradas y el código, la segunda pasada reutiliza exactamente las mismas coordenadas.
 exc=outgenes(src)
 h=hashlib.sha256(('|'.join(sorted(exc))+sha(src/MATRIX)+sha(Path(__file__))).encode()).hexdigest()[:20]
 f=cache/'habib_vf'/('ctr_'+h+'.npz')
 if f.exists():
  d=np.load(f);return d['X'],d['genes']
 q,gg=log_counts(t,g,x,exc)
 print('matriz para tipos',q.shape,q.nnz,flush=True)
 with threadpool_limits(limits=2):
  model=PCA(n_components=38,svd_solver='arpack',tol=.00001,random_state=91208)
  r=model.fit_transform(q)
 print('varianza',model.explained_variance_ratio_.sum(),r.shape,flush=True)
 np.savez(f,X=r,genes=np.array(gg,dtype=str))
 return r,np.array(gg)
def labels(t,r,tag):
 z=r.astype(float)
 if tag in ['lote','abundante']:
  m=z.mean(axis=0)
  for ii in t.groupby('muestra').indices.values():
   z[ii]-=z[ii].mean(axis=0)-m
 n={'principal':36,'abundante':54,'menos':22,'lote':36}[tag]
 with threadpool_limits(limits=2):
  return KMeans(n_clusters=n,n_init=5,random_state=4102+n,max_iter=180,tol=.0002).fit_predict(z[:,:32])
def combine(x,ids):
 lab=pd.Index(np.unique(ids))
 W=sparse.csr_matrix((np.ones(len(ids),np.int32),(np.arange(len(ids)),lab.get_indexer(ids))),shape=(len(ids),len(lab)))
 y=(x.astype(np.int32)@W).toarray()
 assert np.all(y.sum(1)==x.sum(1).A1)
 return y,lab
def preview(t,g,x,ids,src):
 ok=~g.duplicated(keep=False);y,c=combine(x,ids)
 den=y.sum(axis=0)
 assert den.min()>0
 z=np.log2(1.+1.e6*y/den)
 ref=np.log2(1.+1.e6*y.sum(axis=1)/y.sum())
 score=z-ref[:,None]
 reg=ok&~g.isin(outgenes(src))&(y.sum(axis=1)>240)&~g.str.startswith(('GM','MT-'))
 s=pd.DataFrame(y[ok]/den*1.e6,index=g[ok],columns=c)
 rows=[]
 for j,k in enumerate(c):
  lab=g[reg][np.argsort(-score[reg,j])[:8]]
  row={'clase':k,'n':sum(ids==k),'principal':' '.join(lab)}
  for v in ['SST','GAD1','GAD2','PVALB','SLC17A7','ERBB4','PROX1','GFAP','CX3CR1','MOG','PDGFRA']:
   if v in s.index:row[v]=round(s.loc[v,k])
  rows.append(row)
 return pd.DataFrame(rows)
if __name__=='__main__':
 from origenes import C,F
 t,g,x=raw(F,C)
 r,genes=axes(t,g,x,F,C)
 tab=[]
 for tag in ['principal','menos','lote','abundante']:
  ix=labels(t,r,tag)
  d=preview(t,g,x,ix,F)
  print(tag,len(d),flush=True)
  d.to_csv(C/'habib_vf'/('vista_'+tag+'.tsv'),sep='\t',index=False)
  np.save(C/'habib_vf'/('grupo_'+tag+'.npy'),ix)
