from estadistica import *
from modelo_rna import normx,encode,apply
from programas import *
from regiones import source
from identidad import rare
gene=read(I/'genes.tsv');panel=read(R/'panel.tsv')
targets=['SST','PVALB','VIP','LHX6','GAD1','GAD2','TRHDE','THSD7B','SLC17A7','SLC32A1','NPY','CUX2','RORB']
folds=read(R/'particiones.tsv').set_index('id').fold
def extract(code):
 dst=DATA/f'multi_{code}.parquet'
 if dst.exists():print(code,'en cache');return
 with h5py.File(source(code),'r') as h:
  ids0=readcol(h['obs'],'Donor ID').astype(str)
  q=pd.DataFrame({'id':pd.Series(ids0).map(pd.Series(P.index,index=P['Donor ID']))})
  assert q.id.notna().all()
  for a,b in [('n','Number of UMIs'),('g','Genes detected'),('sub','Subclass'),('med','method'),('doub','Doublet score'),('mt','Fraction mitochondrial UMIs'),('sup','Supertype'),('cla','Class')]:
   col=readcol(h['obs'],b)
   q[a]=col if a in ['sub','med','sup','cla'] else pd.to_numeric(col)
  q['truth']=encode(q['sub']);q['known_neuron']=q.cla.astype(str).str.startswith('Neuronal')
  q['fold']=q.id.map(folds).astype(int);m=len(q)
  q['reg']=code
  print(code,m,q.id.nunique(),q.med.value_counts().to_dict(),q.cla.value_counts().to_dict(),flush=True)
  gg=h['var/index'].asstr()[:];assert np.array_equal(gg,gene.simbolo)
  model=[dict(np.load(DATA/f'modelo_rna_{i}.npz')) for i in range(7)]
  xx=h['layers/UMIs'];ip=xx['indptr'][:];assert len(ip)==m+1
  assert np.array_equal(np.diff(ip),q.g)
  lookup=np.full(len(gene),-1,dtype=np.int32);lookup[panel.columna_0]=np.arange(len(panel))
  cols=np.array([panel.index[panel.simbolo==gg][0] for gg in targets])
  direct=np.zeros((m,len(cols)),np.int32)
  ans=np.zeros((m,4));t0=time.time();ff=q.fold.to_numpy()
  for j in range(0,m,4096):
   k=min(m,j+4096);sl=slice(ip[j],ip[k]);bind=ip[j:k]-ip[j]
   col=lookup[xx['indices'].astype('int32')[sl]];values=xx['data'].astype('int32')[sl]
   assert np.array_equal(np.add.reduceat(values,bind,dtype=np.int64),q.n.to_numpy()[j:k])
   mask=col>=0
   ptr=np.r_[0,np.cumsum(np.add.reduceat(mask,bind,dtype=np.int32),dtype=np.int32)]
   X=sparse.csr_matrix((values[mask],col[mask],ptr),shape=(k-j,len(panel))).toarray()
   direct[j:k]=X[:,cols]
   for f in np.unique(ff[j:k]):
    idx=np.flatnonzero(ff[j:k]==f)
    nn=model[f]
    xp=X[idx][:,nn['sel']]
    z=(normx(xp)-nn['mean'])/nn['sd']
    pro=apply(np.maximum(z@nn['W']+nn['b'],0)@nn['U']+nn['d'],nn['cal'])
    pred=pro.argmax(axis=1)
    accept=(pro.max(axis=1)>=nn['th'][pred])&((xp>0).sum(axis=1)>=10)
    ans[j+idx]=np.c_[pred,accept,pro.max(axis=1),pro[:,0]]
   if j%102400==0:print(code,k,round(time.time()-t0,2),flush=True)
  q['pred']=ans[:,0].astype(int);q['accepted']=ans[:,1].astype(bool)
  q['conf']=ans[:,2];q['scoreS']=ans[:,3]
  for i,key in enumerate(targets):q[key]=direct[:,i]
  print(code,'acuerdo',np.mean(q.pred[q.accepted]==q.truth[q.accepted]),'compartidas',np.mean(q.truth>=0))
  assert len(q)==L.loc[L['Brain Region']==code,'n'].sum()
  q.to_parquet(dst,index=False)
def mtg():
 from identidad import build,raw
 a=build();d=raw()
 a['med']=a.method;a['reg']='MTG';a['accepted']=a.accept
 a['known_neuron']=a.truth<18
 for k in ['SST','PVALB','VIP','GAD1','GAD2','LHX6','SLC32A1','RORB','CUX2']:a[k]=d[k].to_numpy().astype(int)
 a['mt']=a.mito;a['doub']=a.db
 return a
if __name__=='__main__':
 for code in sys.argv[1:]:extract(code)
