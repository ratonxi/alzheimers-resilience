from picos import *
def store():
 pos=pd.read_parquet(DATA/'lugares.parquet')
 ver=(~pos.val)&~pos.chrom.isin(['chrX','chrY','chrM'])&pos.pos.ge(0)
 hld=pos[ver].copy()
 hld['local']=np.arange(len(hld))
 hld.to_parquet(DATA/'coords_reserva.parquet',index=False)
 print('reservas',len(hld))
 assert len(hld)>100
 ix=hld.indice.to_numpy()
 for f in range(7):
  M=sparse.load_npz(DATA/f'banco_{f}.npz');assert M[ix].nnz==0
 m=pd.read_parquet(DATA/'atac_deep.parquet')
 q=m[m.multi]
 assert np.array_equal(q.index,np.arange(281382))
 lut=np.full(NP,-1,np.int32);lut[ix]=np.arange(len(ix))
 st=time.time()
 with h5py.File(AT,'r',rdcc_nbytes=32*1024**2) as h,open(DATA/'reserva.ind','wb') as fi:
  x=h['X'];ptr=x['indptr'][:];nb=np.diff(ptr);b=x['indices']
  counts=np.empty(len(q),np.int32)
  for start in range(0,len(q),3072):
   j=min(len(q),start+3072)
   u=lut[b[ptr[start]:ptr[j]]];good=u>=0
   cp=np.r_[0,np.cumsum(good,dtype='int32')]
   counts[start:j]=np.diff(cp[(ptr[start:j+1]-ptr[start]).astype('int32')])
   u[good].astype('int16').tofile(fi)
   if start%30720==0:print(start,int(time.time()-st))
 np.save(DATA/'reserva.len.npy',counts)
 assert counts.sum()<=2**31-1 and counts.sum()*2==(DATA/'reserva.ind').stat().st_size
 print('total',counts.sum(),time.time()-st)
def get():
 pos=pd.read_parquet(DATA/'coords_reserva.parquet')
 counts=np.load(DATA/'reserva.len.npy')
 indices=np.memmap(DATA/'reserva.ind',mode='r',dtype='int16')
 xx=sparse.csr_matrix((np.ones(len(indices),np.uint8),indices.astype('int32'),np.r_[0,np.cumsum(counts,dtype='int32')]),shape=(len(counts),len(pos)))
 return xx,pos
if __name__=='__main__':store()
