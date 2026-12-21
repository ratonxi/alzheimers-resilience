"""Suma exacta por donante, región y clase. Requiere boston_tablas.calibration()."""
from boston_tablas import *
from scipy import sparse
import os,time
GROUP=['DonorID','Region','celltype']
def genenames(f):
 v=f['var']
 key=v.attrs['_index']
 g=pd.Index(hcol(v,key)).astype('str')
 assert g.is_unique and not g.hasnans
 return g
def build(groups=GROUP,tag='',only=None,batch=2048):
 start=time.monotonic()
 with h5py.File(H,'r') as f:
  t=obs(f); genes=genenames(f)
  check_meta(t)
  if only is not None:t=t[only(t)].copy()
  for k in groups:t[k]=t[k].astype('str')
  gid=t.groupby(groups,observed=True,sort=True)
  code=gid.ngroup()
  q=gid.agg(n=('total_counts','size'),totalmeta=('total_counts',lambda v:v.astype(float).sum()),ngenes=('n_genes_by_counts','mean'),
            mit=('pct_counts_mt','mean'),conf=('seattle_prediction.score.max','mean'),endo=('exonic_ratio','mean'),cont=('contamination','mean'),doble=('dbl.dens','mean'))
  if groups==GROUP and only is None:
   chk=pd.read_parquet(BOSTON/'n.parquet')
   assert (q.n.unstack(fill_value=0).reindex(index=chk.index,columns=chk.columns).to_numpy()==chk.to_numpy()).all() and chk.values.sum()==q.n.sum()
  assert (code.values==q.index.get_indexer(pd.MultiIndex.from_frame(t[groups]))).all()
  s=f['X'];enc=s.attrs['encoding-type'];nn,ng=tuple(s.attrs['shape']);nc=len(q)
  assert ng==len(genes)
  print('filas,genes,grupos,formato',nn,ng,nc,enc,flush=True)
  p=s['indptr'][:].astype('int64')
  assert enc in ['csr_matrix','csc_matrix'] and p[0]==0 and p[-1]==len(s['data'])
  labels=np.full(nn,-1,dtype='int32');labels[t.index]=code.to_numpy('int32')
  smeta=np.zeros(nn,'int64');smeta[t.index]=t.total_counts.to_numpy('int64')
  csum=np.zeros(nn,'int64');dets=np.zeros(nn,'int32')
  agg=np.zeros((nc,ng),dtype='int64')
  probes=['MPC1','MPC2','GAD1','GAD2','LAMP5','PDHA1','ATP8A1','MYH10','SARM1','NRN1','VGF','S100B','CBLN2','LINC00507','PVALB','VIP','SST']
  j=np.array([genes.get_loc(x) for x in probes if x in genes])
  sub=np.zeros((nn,len(j)),dtype='int32')
  if enc=='csc_matrix':
   batch=min(batch,80); idx=np.where(labels>=0)[0]; mb=sparse.csr_matrix((np.ones(len(idx),dtype='int64'),(labels[idx],idx)),shape=(nc,nn))
  csr=enc=='csr_matrix'
  for a in range(0,len(p)-1,batch):
   b=min(a+batch,len(p)-1)
   ix=s['indices'][p[a]:p[b]];raw=s['data'][p[a]:p[b]];cnt=raw.astype('int32')
   assert (cnt==raw).all() and cnt.min()>=0 and cnt.max()<1.e8
   ptr=p[a:b+1]-p[a]
   if csr:
    chunk=sparse.csr_matrix((cnt,ix,ptr),shape=(b-a,ng))
    csum[a:b]=np.asarray(chunk.sum(axis=1)).ravel()
    sub[a:b]=chunk[:,j].toarray()
    dets[a:b]=np.diff(ptr)
    lab=labels[a:b];iy=np.where(lab>=0)[0];gr,ind=np.unique(lab[iy],return_inverse=True)
    mul=sparse.csr_matrix((np.ones(len(iy),dtype='int64'),(ind,iy)),shape=(len(gr),b-a))
    prod=mul@chunk;prod.sum_duplicates();m=prod.tocoo()
    agg[gr[m.row],m.col]+=m.data
   else:
    chunk=sparse.csc_matrix((cnt,ix,ptr),shape=(nn,b-a))
    csum+=np.bincount(ix,cnt,minlength=nn).astype('int64')
    dets+=np.bincount(ix,minlength=nn).astype('int32')
    agg[:,a:b]=(mb@chunk).toarray()
    for col in np.flatnonzero((j>=a)&(j<b)):sub[:,col]=chunk[:,j[col]-a].toarray().ravel()
   if a%(batch*25)==0:print('progreso',a,len(p)-1,round(time.monotonic()-start,1),flush=True)
  use=labels>=0
  q['suma_X']=agg.sum(axis=1)
  t['suma_X']=csum[t.index]
  t['dets']=dets[t.index]
  for i,name in enumerate(genes[j]):t[name]=sub[t.index,i]
  assert np.array_equal(q.suma_X,np.bincount(labels[use],csum[use]))
  assert np.array_equal(t.groupby(groups,observed=True)[list(genes[j])].sum().values,agg[:,j])
  check=pd.DataFrame([dict(version=tag or 'principal',nucleos=use.sum(),clases=t.celltype.nunique(),grupos=nc,genes=ng,umi_X=csum[use].sum(),umi_meta=smeta[use].sum(),iguales=int((csum[use]==smeta[use]).sum()),mayor=int((csum[use]>smeta[use]).sum()),dif_max=int(np.abs(csum[use]-smeta[use]).max()),no_ceros=dets[use].sum(),igual_detectado=int((dets[t.index]==t.n_genes_by_counts).sum()),maximo=agg.max(),control=int(len(j)),ok_control=True)])
  print(report(check),flush=True)
  assert agg.max()<2**31
  np.save(BOSTON/('suma'+tag+'.npy'),agg.astype('int32'))
  q.to_parquet(BOSTON/('grupos'+tag+'.parquet'))
  pd.Series(genes).to_csv(BOSTON/('genes'+tag+'.txt'),index=False,header=False)
  t.to_parquet(BOSTON/('probes'+tag+'.parquet'))
  save(check,'boston_control_cuentas'+tag)
if __name__=='__main__':build()
