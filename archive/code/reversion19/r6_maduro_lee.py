"""Suma por clase y muestra en el archivo público. Los archivos por persona se conservan solo en la caché local."""
from r6_inhib_geo import *
from scipy.sparse import csr_matrix
import time,os
CUBE=K/'capas';CUBE.mkdir(exist_ok=True)
H5=OLD/'cohortes/GSE263468/GSE263468_processed_data.h5ad'
def baseframe():
 t=inputs(A46);u=old(A46)
 t['neu']=u['sort'].eq('NeuN').astype(int)
 t['major']=u.major.astype(str);t['muestra']=u['sample'].astype(str)
 t['unidad']=pd.factorize(t.i,sort=True)[0]
 assert t.unidad.min()>=0 and t.groupby('unidad').dx.nunique().max()==1
 return t
def blocks(t):
 ix=[];jx=[];rows=[]
 for label,idx in [('modelo',t.cl),('autor',t.ac),('firme',t.cl.where(t.sel,-1))]:
  use=t[t.qc & idx.isin([0,1,9])].copy()
  use['tipo']=idx.loc[use.index]
  keys=['tipo','unidad','region','tc','neu']
  g=use.groupby(keys,observed=True,sort=True)
  ci=g.ngroup().to_numpy(int)
  ix.append(use.index.to_numpy());jx.append(ci+sum(map(len,rows)))
  meta=g.agg(nuc=('n','size'),x=('dx','first'),lib=('n','sum'),s=('spliced_n','sum'),u=('unspliced_n','sum'),depth=('n','median'),g_med=('g','median'),age=('age','mean'),sex=('sex','first'),rin=('rin','mean'),pmi=('pmi','mean'),mt=('mt','median'),muestras=('muestra','nunique')).reset_index()
  assert np.array_equal(np.bincount(ci),meta.nuc) and np.array_equal(meta.s+meta.u,meta.lib)
  rows.append(meta.assign(clasif=label))
 ix=np.concatenate(ix);jx=np.concatenate(jx)
 meta=pd.concat(rows,ignore_index=True)
 assert sum(meta.nuc)==len(ix)
 return meta,csr_matrix((np.ones(len(ix),np.int32),(jx,ix)),shape=(len(meta),len(t)))
def go():
 t=baseframe();meta,B=blocks(t)
 print('filas',len(meta),'donantes',t.unidad.nunique(),'muestras',t.muestra.nunique(),flush=True)
 meta.to_parquet(CUBE/'agrupacion.parquet',index=False)
 with h5py.File(H5,'r',rdcc_nbytes=32*1024**2) as h:
  genes=h['var/genes'].asstr()[:];n,m=h['layers/spliced'].attrs['shape']
  assert len(genes)==len(set(genes))==m
  sym=pd.DataFrame({'gen':genes,'ens':h['var/ENSEMBLE GENE'].asstr()[:]})
  sym.to_parquet(CUBE/'genes.parquet',index=False)
  nz=np.zeros(m,np.int64)
  for tag,lab in [('spliced','s'),('unspliced','u')]:
   fn=CUBE/(tag+'.npz');x=h['layers/'+tag];ip=x['indptr'][:]
   if fn.exists():
    out=sparse.load_npz(fn)
   else:
    # La suma por clase se hace en enteros. Esta matriz solo vive en memoria temporalmente.
    out=np.zeros((len(meta),m),dtype=np.int32)
    tic=time.time()
    for i in range(0,n,4096):
     j=min(i+4096,n);sl=slice(ip[i],ip[j]);fill=B[:,i:j].tocsr()
     q=fill.nonzero()[0];which=np.unique(q)
     if not len(which):continue
     dat=x['data'][sl];assert np.array_equal(dat,dat.astype(np.int32)) and dat.min()>=0
     frag=csr_matrix((dat.astype(np.int32),x['indices'][sl],(ip[i:j+1]-ip[i]).astype(np.int32)),shape=(j-i,m))
     out[which]+=(fill[which]@frag).toarray()
     if i%102400==0:print(tag,i,'segundos',round(time.time()-tic,2),flush=True)
    out=csr_matrix(out);assert (out.data>=0).all()
    assert np.array_equal(out.sum(axis=1).A1,meta[lab])
    tmp=CUBE/(tag+'_pendiente.npz');sparse.save_npz(tmp,out);tmp.replace(fn)
   assert out.shape==(len(meta),m) and np.array_equal(out.sum(axis=1).A1,meta[lab])
   v=pd.read_parquet(file(A46,tag))[CG0]
   assert np.array_equal(out[:,pd.Index(genes).get_indexer(CG0)].toarray(),B@v.to_numpy())
   print(tag,out.nnz,fn.stat().st_size,flush=True)
   nz+=out.sum(axis=0).A1;del out
 print('genes detectados',int((nz>0).sum()),flush=True)
CG0='SST VGF SCG2 SCG3 GAD1 GAD2 SLC32A1 NPTXR NTRK2 GRIA1 GRIA2 RBFOX3'.split()
if __name__=='__main__':go()
