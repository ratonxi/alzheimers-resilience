from diez_extraer import *
def process():
 c=pd.read_parquet(DATA/'diez_sst.parquet')
 with h5py.File(path('RNA'),'r') as h:
  assert np.array_equal(c.key,h['obs'][h['obs'].attrs['_index']].asstr()[:])
  gg=h['var/index'].asstr()[:]
  g='SST VGF FGF1 INSYN2B NRN1 NPTX2 GRIA4 ADAMTS1 SCG2 SCG3 CHGA CHGB BDNF NTRK2 SNAP25 SYN1 SYP SYT1 STXBP1 SYN2 MAP2 NEFL CORT GAD1 RBFOX3 NPY FOS JUN EGR1 ARC NPAS4 HSPA1A HSPB1 HIF1A VEGFA SLC32A1 TAC1 PCSK1'.split()
  sel=[n for n in g if n in gg]
  print('omitidos',set(g)-set(sel))
  col=np.array([np.flatnonzero(gg==x)[0] for x in sel])
  u=h['layers/UMIs'];ptr=u['indptr'][:]
  lut=np.full(len(gg),-1,dtype='int16');lut[col]=np.arange(len(sel))
  mat=np.zeros((len(c),len(sel)),np.int32)
  st=time.time()
  for i in range(0,len(c),4096):
   j=min(len(c),i+4096)
   k=slice(ptr[i],ptr[j]);ix=lut[u['indices'].astype('int32')[k]]
   take=np.where(ix>=0)[0];row=np.searchsorted(ptr[i:j+1]-ptr[i],take,side='right')-1
   mat[i+row,ix[take]]=u['data'].astype('int32')[k][take]
   if i%40960==0:print(i,round(time.time()-st,1),flush=True)
  df=pd.DataFrame(mat,columns=sel)
  for key in set(c.columns)&set(g):assert np.array_equal(df[key],c[key])
  df.to_parquet(DATA/'vgf_rna.parquet',index=False)
 with h5py.File(path('ATAC'),'r') as h:
  d=pd.read_parquet(DATA/'diez_cromatina.parquet')
  assert np.array_equal(d.key,h['obs'][h['obs'].attrs['_index']].asstr()[:])
  gg=h['var/_index'].asstr()[:]
  a=pd.Series(gg).str.extract(r'^chr([0-9XYM]+):([0-9]+)-([0-9]+)$')
  pos=((pd.to_numeric(a[1])+pd.to_numeric(a[2]))*.5).fillna(-1).astype(int)
  genes=pd.read_parquet(DATA/'hg38.parquet').set_index('gen')
  indices={};coord=[]
  for key in sel:
   if key not in genes.index:continue
   ref=genes.loc[key]
   hit=(('chr'+a[0])==ref.chrom)&pos.between(ref.start-50000,ref.end+50000)
   cols=np.flatnonzero(hit)
   if len(cols):
    indices[key]=cols
    for ix in cols:coord.append([key,gg[ix],pos[ix]-ref.tss])
  save(pd.DataFrame(coord,columns=['gen','sitio','delta']),'vgf_picos')
  x=h['X'];ptr=x['indptr'][:];nb=np.diff(ptr);out=np.zeros((len(d),len(indices)))
  W=np.zeros((len(gg),len(indices)),np.float32)
  for j,cc in enumerate(indices.values()):W[cc,j]=1
  W=sparse.csr_matrix(W)
  for i in range(0,len(d),3072):
   j=min(len(d),i+3072)
   idx=x['indices'].astype('int32')[ptr[i]:ptr[j]]
   Z=sparse.csr_matrix((np.ones(len(idx),np.float32),idx,ptr[i:j+1]-ptr[i]),shape=(j-i,len(gg)))
   out[i:j]=(Z@W).toarray()
   if i%30720==0:print(i,round(time.time()-st,1),flush=True)
  v=pd.DataFrame(out*1e4/nb[:,None],columns=list(indices))
  assert np.allclose(v.SST,d.SST)
  v.to_parquet(DATA/'vgf_atac.parquet',index=False)
if __name__=='__main__':process()
