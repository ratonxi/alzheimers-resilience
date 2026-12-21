from r6_pan_sea_lee import *
from sea_extrae import genes as panel0
from r6_pan import OUT
from scipy import sparse
import os,json
PACK=OUT/'full';PACK.mkdir(exist_ok=True)
def source_all(cl):
 nm=PACK/(cl+'.npz')
 if nm.exists():return
 v,m=get3(cl);b=[];meta=[];ref=[];off=0
 for a,tech,q,u in grouped(v,m[['SYTL2','SST','NRXN3','SHC3','VGF','RAB3A','NPPC','ADCY2']]):
  pick=v['Brain Region'].eq(a)&v.method.eq(tech)&~v.experiment_component_failed&v.id.isin(q.index)
  h=np.flatnonzero(pick)
  model=q.index.get_indexer(v.id.iloc[h]);assert min(model)>=0 and model.max()<len(q)
  b.append(np.c_[model+off,h]);off+=len(q)
  meta.append(q.assign(region=a,tecnica=tech).reset_index());ref.append(u.reset_index(drop=True))
 idx=np.vstack(b);d=pd.concat(meta,ignore_index=True);u=pd.concat(ref,ignore_index=True)
 assert not d.duplicated(['region','tecnica','id']).any() and len(set(idx[:,1]))==len(idx)
 H=sparse.csr_matrix((np.ones(len(idx),np.int64),(idx[:,0],idx[:,1])),shape=(len(d),len(v)))
 assert np.array_equal(H@v.suma_X.to_numpy(np.int64),d.suma_X)
 orig=panel0();good=~orig.simbolo.duplicated(keep=False)&orig.simbolo.notna()
 names=orig[good].simbolo.to_numpy(str)
 ref0='pseudobulk/'+cl+'.h5ad'
 path=sea_file(ref0)
 result=np.zeros((len(d),len(names)),np.int64)
 with h5py.File(path)as f:
  assert np.array_equal(f['var/index'].asstr()[:],orig.simbolo.to_numpy())
  assert np.array_equal(f['var/gene_ids'].asstr()[:],orig.Ensembl.to_numpy())
  assert np.array_equal(v.fila_0,np.arange(len(v)))and f['X'].shape[0]==len(v)
  step=f['X'].chunks[0];block=step*max(1,270//step)
  row_for=np.full(len(v),-1);row_for[idx[:,1]]=idx[:,0]
  for j in range(0,len(v),block):
   y=f['X'][j:j+block];a=y.astype(np.uint32)
   assert np.array_equal(y,a)and np.array_equal(a.sum(1),v.suma_X.iloc[j:j+block])
   i=row_for[j:j+block]
   for k in np.unique(i[i>=0]):
    row=a[i==k].sum(0,dtype=np.int64)
    result[k]+=row[good.to_numpy()]
 assert np.array_equal(result[:,pd.Index(names).get_indexer(u.columns)],u.values)
 assert np.all(result.sum(1)<=d.suma_X)and result.max()<2**31
 d.to_parquet(PACK/(cl+'.parquet'),index=False)
 tmp=nm.with_suffix('.partial.npz')
 np.savez_compressed(tmp,source=DESC.loc[ref0].sha256,labs=names,genes=orig[good].Ensembl.to_numpy(str),m=result.astype(np.int32),total=d.suma_X.to_numpy(float))
 tmp.replace(nm)
 print(cl,len(v),result.shape,flush=True)
def load_all(cl):
 d=pd.read_parquet(PACK/(cl+'.parquet'))
 with np.load(PACK/(cl+'.npz'),allow_pickle=False)as f:
  assert f['source'].item()==DESC.loc['pseudobulk/'+cl+'.h5ad'].sha256 and np.array_equal(d.suma_X,f['total'])
  m=pd.DataFrame(f['m'],columns=f['labs'])
 qs={}
 for (a,tech),z in d.groupby(['region','tecnica']):
  x=m.loc[z.index].copy()
  q=z.set_index('id').drop(columns=['region','tecnica'])
  x.index=q.index
  qs[a,tech]=q,x
 return qs
def main():
 rows=[]
 import sys
 for cl in sys.argv[1:] or ['Sst','Pvalb','L23-IT']:
  source_all(cl)
  z=load_all(cl)
  for (a,t),(q,m)in z.items():
   rows.append(dict(clase=cl,zona=a,tecnica=t,n=len(q),nuc=q.n.sum(),genes=len(m.columns),lecturas=q.suma_X.sum(),univocas=m.sum().sum()))
 save(rows,'r6_pan_completo')
if __name__=='__main__':main()
