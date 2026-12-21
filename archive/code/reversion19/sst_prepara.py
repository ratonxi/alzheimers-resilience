from sea_datos import *
from scipy import sparse
from scipy.special import gammaln
markers='MYO5A MYH10 MYO5B MYH9 NADK2 LRP1 RELN GAD1 GAD2 PVALB SST SLC17A7 MBP PLP1 MAP2 GFAP SOX6 LHX6 GPHN GRIA1 GRIA2 DLG4 GAD1 CCK NPTX2 NRN1 VGF SYP SYN1 RBFOX3 NMNAT2 NPY CHODL TAC1 SYT2 CALB1 CALB2 SLC32A1 GRIK1 GABRA1 GABRA5 GABRB2 GABRG2 ADARB2 NXPH1 DLX1 PGC1A PPARGC1A GAD2 RNASEK NRGN RORB VIP SNCA TBR1 SLC1A2 SLC1A3 ITGAM AIF1 CX3CR1 APBB1IP'.split()
SAVE=C/'sst_sea.parquet'
def rare(total,k,m):
 total=np.asarray(total,float);k=np.asarray(k,float)
 ans=np.full(len(k),np.nan);sel=total>=m
 ans[sel]=1;ans[(k==0)&sel]=0
 g=sel&(k>0)&(total-k>=m)
 n=total[g];a=k[g]
 ans[g]=-np.expm1(gammaln(n-a+1)-gammaln(n-a-m+1)-gammaln(n+1)+gammaln(n-m+1))
 assert np.nanmin(ans)>-1.e-6 and np.nanmax(ans)<1+1.e-6
 return ans
def main():
 c=pd.read_parquet(OLD/'diez_sst.parquet')
 file=next(OLD.glob('SEAAD_Sst_*RNA*h5ad'))
 gd=genes()
 with h5py.File(file) as h:
  gg=h['var/index'].asstr()[:]
  assert np.array_equal(gg,gd.simbolo)
  obs=h['obs']
  assert np.array_equal(obs[obs.attrs['_index']].asstr()[:],c.key)
  for k,key in [('id0','Donor ID'),('region','Brain Region'),('subtipo','Supertype'),('method','method'),('g','Genes detected'),('n','Number of UMIs'),('lib','sample_name')]:
   v=np.array(readcol(obs,key))
   ref=c.id.map(P['Donor ID']) if k=='id0' else c[k]
   assert np.array_equal(v,ref),(k,key)
  c['fail']=np.asarray(readcol(obs,'experiment_component_failed'))
  targets=sorted(set(markers)&set(gg))
  ind=np.array([np.flatnonzero(gg==x).item() for x in targets])
  total=c.n.to_numpy()
  u=h['layers/UMIs'];ptr=u['indptr'][:]
  assert np.array_equal(np.diff(ptr),c.g)
  ref=np.empty((len(c),len(ind)),np.int32)
  for i in range(0,len(c),4096):
   j=min(len(c),i+4096);p=ptr[i:j+1]-ptr[i]
   s=slice(ptr[i],ptr[j]);v=u['data'].astype('int32')[s];k=u['indices'].astype('int32')[s]
   assert np.array_equal(np.add.reduceat(v,p[:-1],dtype=np.int64),total[i:j])
   m=sparse.csr_matrix((v,k,p),shape=(j-i,len(gg)))
   ref[i:j]=m[:,ind].toarray()
   if i%40960==0:print(i,len(c),flush=True)
 x=pd.DataFrame(ref,columns=targets)
 for k in set(c.columns)&set(x.columns):assert np.array_equal(c[k],x[k])
 v=pd.concat([c.drop(columns=list(set(c.columns)&set(x.columns))+['key']),x],axis=1)
 for m in [2000,4000,8000]:
  for name in ['MYO5B','MYO5A','PVALB','SST','SYT2']:
   v[name+'_'+str(m)]=rare(v.n,v[name],m)
 block,raw,labels=individual('Sst')
 index=['id','region','method','subtipo','lib','fail']
 z=block.rename(columns={'Brain Region':'region','Supertype':'subtipo','sample_name':'lib','experiment_component_failed':'fail'})
 labs1=[l for l in targets if l in labels]
 z=z[index+['n','suma_X']].copy()
 z[labs1]=raw[:,pd.Index(labels).get_indexer(labs1)]
 a=v.groupby(index,observed=True).agg(ncum=('n','sum'),n=('n','size'))
 r=z.groupby(index,observed=True)[['n','suma_X']].sum()
 r=r.loc[a.index]
 assert len(r)==len(a) and np.array_equal(r.n,a.n) and np.array_equal(r.suma_X,a.ncum)
 ar=v.groupby(index,observed=True)[labs1].sum()
 z=z.groupby(index,observed=True)[labs1].sum().loc[ar.index]
 assert np.array_equal(z.to_numpy(),ar.to_numpy())
 v.to_parquet(SAVE,index=False)
 save([dict(nucleos=len(v),fallo=v.fail.sum(),genes=len(labs1),filas=len(a),clases=v.subtipo.nunique(),archivo=file.name,sha256=digest(file))],'sst_control')
 print(len(v),v.subtipo.nunique(),len(labs1),len(a))
if __name__=='__main__':main()
