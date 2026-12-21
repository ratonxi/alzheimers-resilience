from reservas import *
def gen():
 pos=pd.read_parquet(DATA/'coords_reserva.parquet')
 ix=pos.indice.to_numpy()
 m=pd.read_parquet(DATA/'atac_deep.parquet')
 q=m[~m.multi]
 assert np.array_equal(q.index,np.arange(281382,len(m)))
 assert np.array_equal(np.load(DATA/'orden_ATAC.npy'),np.arange(len(m)))
 lut=np.full(NP,-1,np.int32);lut[ix]=np.arange(len(ix))
 st=time.time()
 with h5py.File(AT,'r',rdcc_nbytes=32*1024**2) as h,open(DATA/'simple.ind.tmp','wb') as fi:
  x=h['X'];ptr=x['indptr'][:];nb=np.diff(ptr);b=x['indices']
  assert (nb==m.leidos.to_numpy()).all()
  counts=np.empty(len(q),np.int32)
  for start in range(0,len(q),3072):
   j=min(len(q),start+3072);u0=start+281382;u1=j+281382
   u=lut[b[ptr[u0]:ptr[u1]]];good=u>=0
   cp=np.r_[0,np.cumsum(good,dtype='int32')]
   counts[start:j]=np.diff(cp[(ptr[u0:u1+1]-ptr[u0]).astype('int32')])
   u[good].astype('int16').tofile(fi)
   if start%92160==0:print(start,int(time.time()-st),flush=True)
 assert counts.sum()<=2**31-1 and counts.sum()*2==(DATA/'simple.ind.tmp').stat().st_size
 (DATA/'simple.ind.tmp').replace(DATA/'simple.ind')
 np.save(DATA/'simple.len.npy',counts)
 print('total',counts.sum(),time.time()-st)
def get_simple():
 pos=pd.read_parquet(DATA/'coords_reserva.parquet')
 counts=np.load(DATA/'simple.len.npy')
 indices=np.memmap(DATA/'simple.ind',mode='r',dtype='int16')
 xx=sparse.csr_matrix((np.ones(len(indices),np.uint8),indices.astype('int32'),np.r_[0,np.cumsum(counts,dtype='int32')]),shape=(len(counts),len(pos)))
 return xx,pos
if __name__=='__main__':gen()
