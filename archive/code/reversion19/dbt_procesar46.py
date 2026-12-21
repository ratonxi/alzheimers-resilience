"""Reagrega la matriz pública GSE263468 y comprueba la correspondencia fila a fila."""
from dbt_transferir import *
from boston_tablas import hcol
from scipy import sparse
from time import perf_counter
PT=OLD/'cohortes/GSE263468'
META46=C/'dbt_46meta.parquet'
KEYS46='id reg tech sort'.split()
SECS=['counts','spliced','unspliced']
def file46(key):return C/('dbt_46_'+key+'.npz')
def indicators(m):
 qual=m.qc;it=m.pred.isin(FOUR)
 flags={'IT':it&qual,'IT+':it&qual&m.ok,'E':m.major.eq('Excitatory')&qual,'I':m.major.eq('Inhibitory')&qual,'todos':qual,'crudo':m.counts_n.ge(0)}
 flags.update({CLASSES[j]:m.pred.eq(j)&qual for j in FOUR+[0,1,2,3,18,20]})
 return flags
def go46():
 t=perf_counter();f=h5py.File(PT/'GSE263468_processed_data.h5ad','r',rdcc_nbytes=32*1024**2)
 m=pd.read_parquet(PT/'pred46.parquet')
 for key,ref in [('id','Donor'),('tech','Assay'),('sort','SORT'),('sample','sample'),('major','Major_celltypes')]:
  assert np.array_equal(hcol(f['obs'],ref),m[key].values)
 m['key']=m.groupby(KEYS46,observed=True).ngroup()
 assert m.key.nunique()==181 and m.id.nunique()==46
 terms=KEYS46+['age','sex','class_dx','pmi','ab','braak','rin','dx']
 assert m.groupby('key')[terms].nunique().max().max()==1
 meta=m.groupby('key')[terms].first()
 meta['n_sample']=m.groupby('key')['sample'].nunique()
 assert meta.index.tolist()==list(range(len(meta)))
 meta.to_parquet(META46)
 names=pd.Index(hcol(f['var'],'genes'));ens=pd.Index(hcol(f['var'],'ENSEMBLE GENE'))
 flags=indicators(m);ng=len(flags);ns=len(meta)
 c=np.vstack(list(flags.values())).astype(bool)
 ix1,ix2=np.where(c)
 bins=ix1*ns+m.key.to_numpy()[ix2]
 n=np.bincount(bins,minlength=ng*ns).reshape(ng,ns)
 assert n[list(flags).index('crudo')].sum()==len(m)
 assert np.array_equal(n[0],n[6:10].sum(axis=0))
 Z=sparse.csc_matrix((np.ones(len(ix1),np.int32),(bins,ix2)),shape=(ns*ng,len(m)))
 keep=[s for s in G1 if (names==s).sum()==1]
 take=names.get_indexer_for(keep)
 ref='SST GAD1 GAD2 SLC17A7 PVALB VIP RBFOX3'.split()
 refidx=names.get_indexer_for(ref)
 complete=[]
 for key in SECS:
  g=f['layers'][key];ip=g['indptr'][:];shape=g.attrs['shape']
  assert g.attrs['encoding-type']=='csr_matrix' and len(ip)==len(m)+1 and shape[1]==len(names)
  a=np.zeros((ns*ng,shape[1]),np.int32)
  nn=m[key+'_n'].to_numpy();assert nn.max()<2**31
  assert max(Z.astype('int64')@nn)<2**31
  controls=m[[key+'_'+v for v in ref]].to_numpy()
  mask=np.zeros((len(m),len(take)),dtype='int32')
  for i in range(0,len(m),8192):
   j=min(i+8192,len(m));sl=slice(ip[i],ip[j])
   val=g['data'][sl];assert np.all(val>=0) and np.array_equal(val,val.astype('int32'))
   X=sparse.csr_matrix((val.astype('int32'),g['indices'][sl],(ip[i:j+1]-ip[i]).astype('int32')),shape=(j-i,len(names)))
   assert np.array_equal(X.sum(axis=1).A1,nn[i:j])
   assert np.array_equal(X[:,refidx].toarray(),controls[i:j])
   mask[i:j]=X[:,take].toarray()
   zz=Z[:,i:j].tocsr()
   ks=np.flatnonzero(np.diff(zz.indptr)>0)
   prod=(zz[ks]@X).tocoo()
   assert prod.has_canonical_format or np.unique(ks[prod.row]*np.int64(len(names))+prod.col).size==len(prod.data)
   a[ks[prod.row],prod.col]+=prod.data
   if i//8192%16==0:print(key,j,int(perf_counter()-t),flush=True)
  assert np.array_equal(a.sum(axis=1),Z.astype('int64')@nn)
  assert np.array_equal(a[:,take],Z@mask)
  assert np.array_equal(a[:,refidx],Z@controls)
  x=a.reshape(ng,ns,-1)
  assert np.array_equal(x[0],x[6:10].sum(axis=0))
  np.savez_compressed(file46(key),genes=names.to_numpy(dtype='str'),ids=ens.to_numpy(dtype='str'),x=x,n=n,keys=np.array(list(flags)))
  np.savez_compressed(C/('dbt_46peque_'+key+'.npz'),genes=np.array(keep),x=x[:,:,take],n=n,total=x.sum(axis=2),keys=np.array(list(flags)))
  for group,b in meta.groupby(['reg','tech','sort'],observed=True):
   idx=b.index
   for cg,tag in enumerate(flags):
    sub=x[cg,idx]
    complete.append(dict(region=group[0],tecnica=group[1],separacion=group[2],capa=key,celula=tag,muestras=len(idx),sujetos=b.id.nunique(),incluidos=np.sum(n[cg,idx]>=50),n=n[cg,idx].sum(),leidos=sub.sum(),genes=(sub.sum(axis=0)>0).sum()))
  del a,x,mask
  print(key,nn.sum(),int(perf_counter()-t),flush=True)
 save(complete,'dbt_procesado46')
if __name__=='__main__':go46()
