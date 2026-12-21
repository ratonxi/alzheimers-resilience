from diez import *
from programas import *
from scipy.special import gammaln
targets='SST GAD1 GAD2 SSTR1 SSTR2 MEF2C RBFOX1 KIF26B PVALB VIP LHX6 SOX6 RBFOX3 NPY CALB1 CALB2 NOS1 SST-AS1 SLC32A1 CORT RELN CHODL KCNH7 ATP8B1'.split()
def metadata(h):
 a={}
 obs=h['obs']
 for k,key in [('id0','Donor ID'),('region','Brain Region'),('subtipo','Supertype'),('clase','Subclass'),('method','method'),('g','Genes detected'),('n','Number of UMIs'),('mt','Fraction mitochondrial UMIs'),('picos','Number of peaks'),('frag','Number of fragments'),('db','Doublet score'),('lib','sample_name'),('rin','RIN')]:
  if key in obs:
   u=readcol(obs,key)
   a[k]=u.astype(str) if k in ['id0','region','subtipo','clase','method','lib'] else pd.to_numeric(u,errors='coerce')
 z=pd.DataFrame(a)
 z['id']=z.id0.map(pd.Series(P.index,index=P['Donor ID']))
 assert z.id.notna().all() and z.clase.eq('Sst').all()
 z['key']=obs[obs.attrs['_index']].asstr()[:]
 assert z.key.is_unique
 return z.drop(columns=['id0','clase'])
def extract():
 with h5py.File(path('RNA'),'r') as h:
  gd=read(I/'genes.tsv');gg=h['var/index'].asstr()[:]
  assert np.array_equal(gg,gd.simbolo)
  tgt=[x for x in targets if x in gg];print('targets',tgt,flush=True)
  c=metadata(h);c['grp']=c.groupby(['region','method','id'],sort=True).ngroup()
  q=c.groupby('grp').agg(id=('id','first'),region=('region','first'),method=('method','first'),nsst=('n','size')).reset_index()
  g=q.merge(countn(),on=['id','region','method'],how='outer',validate='one_to_one').fillna(0)
  assert (g.nsst_x==g.nsst_y).all()
  print(len(c),len(q),len(g),flush=True)
  u=h['layers/UMIs'];ptr=u['indptr'][:]
  assert np.array_equal(np.diff(ptr),c.g)
  targ=np.array([np.flatnonzero(gg==x)[0] for x in tgt])
  grp=c.grp.to_numpy()
  total=c.n.to_numpy()
  ref=np.empty((len(c),len(targ)),np.int32)
  umi=np.zeros((len(q),len(gg)),np.int64)
  exp=np.zeros_like(umi,dtype=float)
  n4=np.zeros(len(q),int)
  st=time.time()
  for i in range(0,len(c),3072):
   j=min(len(c),i+3072);idx=np.arange(i,j);p=ptr[i:j+1]-ptr[i]
   s=slice(ptr[i],ptr[j]);v=u['data'].astype('int32')[s];k=u['indices'].astype('int32')[s]
   assert np.array_equal(np.add.reduceat(v,p[:-1],dtype=np.int64),total[idx])
   x=sparse.csr_matrix((v,k,p),shape=(len(idx),len(gg)))
   ref[idx]=x[:,targ].toarray()
   g0=grp[idx];ix,inv=np.unique(g0,return_inverse=True)
   W=sparse.csr_matrix((np.ones(len(idx),int),(inv,np.arange(len(idx)))),shape=(len(ix),len(idx)))
   umi[ix]+=(W@x).toarray()
   # Probabilidades precalculadas para cada par distinto de profundidad y recuento en la célula.
   m=total[idx]>=4000
   if m.any():
    a=x[m];N=total[idx][m];n4+=np.bincount(g0[m],minlength=len(q))
    assert a.data.max()<2**16
    key=np.repeat(N.astype(np.int64)<<16,np.diff(a.indptr))+a.data
    unique,rt=np.unique(key,return_inverse=True)
    b=rare(unique>>16,unique%(2**16),4000)
    a.data=b[rt]
    exp[ix]+=(W[:,m]@a).toarray()
   if i%30720==0:print(i,round(time.time()-st,1),flush=True)
  assert np.array_equal(umi.sum(axis=1),c.groupby('grp').n.sum())
  c=pd.concat([c,pd.DataFrame(ref,columns=tgt)],axis=1)
  q['n4']=n4
  np.savez_compressed(DATA/'diez_medidas.npz',umi=umi,exp=exp)
  c.to_parquet(DATA/'diez_sst.parquet',index=False)
  q.to_parquet(DATA/'diez_grupos.parquet',index=False)
  print('fin',len(c),umi.sum(),n4.sum(),round(time.time()-st,1),flush=True)
if __name__=='__main__':extract()
