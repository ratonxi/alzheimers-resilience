"""Lectura propia de los originales de SEA-AD, Ronda 6. No se exportan identificadores."""
from base import *
import h5py
from scipy import sparse
from scipy.optimize import linear_sum_assignment
G=OLD.parent.parent;GR=G/'results';GS=G/'src'
K=C/'cotejo_r6';K.mkdir(exist_ok=True)
def srctab(m,n):
 p=GR/(m+'_r6')/('r6_'+n)
 return pd.read_csv(p) if p.suffix=='.csv' else pd.read_parquet(p)
def field(h,key):
 node=h['obs'][key]
 if isinstance(node,h5py.Group):
  j=node['codes'][:];assert min(j)>=0
  return node['categories'].asstr()[:][j]
 return node.asstr()[:] if node.dtype.kind in 'SO' else node[:]
AD={'Not AD':0,'Low':1,'Intermediate':2,'High':3}
def rna():
 d=pd.read_parquet(OLD/'diez_sst.parquet')
 v=pd.read_parquet(OLD/'vgf_rna.parquet')
 for c in set(d)&set(v):assert d[c].equals(v[c])
 d=pd.concat([d,v.drop(columns=d.columns.intersection(v.columns))],axis=1)
 with h5py.File(next(OLD.glob('SEAAD_Sst_*RNA*.h5ad')),'r') as h:
  assert np.array_equal(d.key,field(h,'sample_id')) and np.array_equal(d.n,field(h,'Number of UMIs'))
  d['ad']=pd.Series(field(h,'Overall AD neuropathological Change')).map(AD)
  d['age']=field(h,'Age at Death');d['sex']=(field(h,'Sex')=='Female').astype(int)
  d['br']=pd.Series(field(h,'Braak')).map({'Braak '+i:j for j,i in enumerate(['0','I','II','III','IV','V','VI'])})
  u=pd.DataFrame({'a':d.id,'b':field(h,'Donor ID')}).drop_duplicates()
  assert u.a.is_unique and u.b.is_unique and d.ad.notna().all()
 assert d.sex.nunique()==2 and d.key.is_unique and d.groupby('id').ad.nunique().max()==1
 d['est']=(d.SST.gt(0).astype(int)+d.VGF.gt(0).astype(int))
 return d
def extra():
 pdf=K/'picos_sst.parquet'
 if not pdf.exists():
  peaks=tab('vgf_picos',A/'res'); ann=pd.read_parquet(OLD/'hg38.parquet').set_index('gen')
  info=peaks.join(ann[['start','end','tss']],on='gen')
  info['dentro']=(info.tss+info.delta).between(info.start,info.end)
  info['prom']=info.delta.abs()<=2000
  info['zona']=True
  with h5py.File(next(OLD.glob('SEAAD_Sst_*ATAC*.h5ad')),'r') as h:
   gg=pd.Index(h['var/_index'].asstr()[:]); assert gg.is_unique
   pk=pd.Index(info.sitio.unique());j=gg.get_indexer(pk)
   assert min(j)>=0
   lut=np.full(len(gg),-1,dtype=np.int32);lut[j]=np.arange(len(j))
   x=h['X'];ptr=x['indptr'][:]; nr=len(ptr)-1
   out=np.zeros((nr,len(pk)),np.uint8)
   for i in range(0,nr,4096):
    k=min(nr,i+4096);ii=lut[x['indices'].astype('int32')[ptr[i]:ptr[k]]];u=np.flatnonzero(ii>=0)
    out[i+np.searchsorted(ptr[i:k+1]-ptr[i],u,side='right')-1,ii[u]]=1
   d=pd.read_parquet(OLD/'diez_cromatina.parquet')
   assert np.array_equal(field(h,h['obs'].attrs['_index']),d.key) and np.array_equal(d.n_leidos,np.diff(ptr))
  va=pd.read_parquet(OLD/'vgf_atac.parquet')
  cols={}; meta=[]
  for g,a in info.groupby('gen'):
   for name in ['prom','zona','dentro']:
    b=a[a[name]];meta.append([g,name,len(b)])
    if len(b):
     z=out[:,pk.get_indexer(b.sitio)].sum(axis=1)*1e4/d.n_leidos.to_numpy()
     cols[g+'_'+name]=z
     if name=='zona':assert np.allclose(z,va[g])
     if g=='SST' and name=='prom':assert np.allclose(z,d.SST_prom)
  save(pd.DataFrame(meta,columns=['gen','zona','picos']),'r6_picos')
  x=pd.DataFrame(cols); x['key']=d.key
  x.to_parquet(pdf,index=False)
 return pd.read_parquet(pdf)
def multi():
 d=rna();a=pd.read_parquet(OLD/'diez_cromatina.parquet')
 ps=extra()
 assert np.array_equal(ps.key,a.key)
 a=a[['id','region','subtipo','method','key','frag','n_leidos']]
 t=d.merge(a,on=['key','id','region','subtipo','method'],validate='1:1',sort=False)
 assert len(t)==len(set(d.key)&set(a.key))==45982 and t.method.eq('10xMulti').all()
 t=t.merge(ps,on='key',validate='1:1',sort=False)
 return t
if __name__=='__main__':
 t=multi()
 print(t.shape,t.ad.value_counts(),t.sex.value_counts(),t.age.describe(),t.groupby('region').size())
