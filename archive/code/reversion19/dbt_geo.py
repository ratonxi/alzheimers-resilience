from ovillos_clases import *
from extraer_geo import meta as study_meta,mm,readh
import json
DIR0=OLD/'cohortes'
SERIES=['157827','147528','188545']
# Cache individual rows locally. Only the aggregate coverage is saved under res.
def tables(k):
 base=DIR0/('GSE'+k)
 ann0=study_meta(k)
 pred=pd.read_parquet(base/'predicciones.parquet')
 assert pred.codigo.nunique()==len(ann0)
 maps=[]
 with tarfile.open(base/('GSE'+k+'_RAW.tar'),'r:') as t:
  for i,s in ann0.iterrows():
   key=s.gsm
   members=[m for m in t if key in m.name and m.isfile()]
   def get(pattern):
    mm0=[m for m in members if re.search(pattern,m.name,re.I)]
    assert len(mm0)==1
    b=t.extractfile(mm0[0]).read()
    return gzip.decompress(b) if b[:2]==b'\x1f\x8b' else b
   if any(re.search(r'\.h5(\.gz)?$',m.name) for m in members):
    ann,X=readh(get(r'\.h5(\.gz)?$'))
   else:
    ann=pd.read_csv(io.BytesIO(get(r'(?:features|genes).*\.tsv')),sep='\t',header=None,keep_default_na=False)
    X=mm(get(r'\.mtx'))
   gf=ann[1].astype('str')
   header=pd.Index(gf)
   u=pred.loc[pred.codigo.eq(key)].sort_values('celdas')
   assert u.region.nunique()==u.dx.nunique()==u.persona.nunique()==1
   X=X[u.celdas.to_numpy()]
   assert np.array_equal(u.n,X.sum(axis=1).A1)
   assert np.array_equal(u.g,np.diff(X.indptr))
   for g in ['SST','GAD1','GAD2','SLC17A7','PVALB','VIP']:
    if (header==g).sum()==1:assert np.array_equal(X[:,header==g].toarray().ravel(),u[g])
   indices=[]
   for flag,mask in [('calidad',u.qc),('estricto',u.qc&u.acepta),('todos',u.n.ge(1))]:
    take=mask.to_numpy()
    indices.append(calc(X[take],u.loc[mask,'pred'].values,NC))
   n=np.stack([np.bincount(u.loc[mask,'pred'].values,minlength=NC) for mask in [u.qc,u.qc&u.acepta,u.n.ge(1)]])
   M=np.stack(indices)
   assert np.array_equal(M[2].sum(axis=0),X.sum(axis=0).A1)
   base2=dict(serie=k,area=u.region.iloc[0],adx=int(u.dx.iloc[0]),orden=i,person=u.persona.iloc[0],n=take.sum())
   if k=='147528':base2.update(edad=float(s['age (years)']),lote=s['batch'])
   yield base2,M,n,header,pd.Index(ann[0].astype('str'))
def local_path(k):return C/('dbt_'+k+'.npz')
def meta_path(k):return C/('dbt_'+k+'_meta.parquet')
def run():
 rows=[]
 for k in SERIES:
  print('serie',k,flush=True)
  qty=[];cells=[];dx=[];ref=None
  for line,M,n,header,ids in tables(k):
   if ref is None:ref=(header,ids)
   assert header.equals(ref[0]) and ids.equals(ref[1])
   cells.append(n);qty.append(M);dx.append(line)
  names=ref[0];ens=ref[1]
  assert 'DBT' in names and 'PAFAH1B3' in names
  x=np.stack(qty);n=np.stack(cells)
  assert x.min()>=0 and x.shape[:3]==n.shape
  np.savez_compressed(local_path(k),genes=names.to_numpy(dtype='str'),ids=ens.to_numpy(dtype='str'),x=x,n=n)
  frame=pd.DataFrame(dx);frame.to_parquet(meta_path(k))
  print(k,len(names),len(dx),int(n[:,0].sum()),flush=True)
  for tag,sub in frame.groupby('area'):
   j=sub.index.to_numpy()
   rows.append(dict(serie=k,region=tag,personas=sub.person.nunique(),muestras=len(j),genes=len(names),simbolos=names.nunique(),n=int(n[j,2].sum()),qc=int(n[j,0].sum()),IT=int(n[j,0][:,FOUR].sum()),IT_estricto=int(n[j,1][:,FOUR].sum()),DBT=int((names=='DBT').sum()),PAFAH1B3=int((names=='PAFAH1B3').sum())))
 save(rows,'dbt_geo_control')
 print(report(pd.DataFrame(rows)))
if __name__=='__main__':run()
