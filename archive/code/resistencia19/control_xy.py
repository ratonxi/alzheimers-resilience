from comun import *
def main():
 t=pd.read_parquet(DATA/'merfish.parquet')
 key=['Section','x','y']
 dup=t.duplicated(key,keep=False)
 a=t.loc[dup].copy()
 assert not a.good.any()
 print('duplicadas',len(a),a.Section.nunique(),flush=True)
 with h5py.File(DATA/files['MER']) as f:
  x=f['X'];print(x.shape,x.chunks,x.dtype)
  obs=f['obs']
  print('consecutivas',[(len(q),q.max()-q.min()+1) for q in a.groupby('Section',observed=True).groups.values()])
  assert np.all(t['x'].to_numpy()==-f['obsm/X_spatial_raw'][:,1])
  for k in ['Cell ID','Specimen Barcode','Cell volume','Depth from pia','Number of spots','Genes detected']:
   a[k]=readcol(obs,k)[dup.to_numpy()]
  a['capa']=a.layer.isin(['L1','L2/3','L4','L5','L6'])
  a['falta']=a.layer.isna()
  ix=a.groupby(key,observed=True,sort=False).indices
  assert all(len(q)==2 for q in ix.values())
  m=np.fromiter((k for q in ix.values() for k in q),dtype=int).reshape(-1,2)
  print('cobertura',a.groupby(key,observed=True,sort=False).capa.sum().value_counts().to_dict(),flush=True)
  diag=[]
  for field in ['id','Cell ID','Specimen Barcode','Cell volume','Depth from pia','Number of spots','Genes detected','Subclass','Supertype','conf','layer','Merscope']:
   s=a[field].iloc[m[:,0]].reset_index(drop=True);v=a[field].iloc[m[:,1]].reset_index(drop=True)
   same=np.asarray(((s==v)|(s.isna()&v.isna())).fillna(False))
   diag.append([field,len(m),same.sum(),s.isna().sum(),v.isna().sum()])
  print('otros campos',diag,flush=True)
  pairs=a.index.to_numpy()[m]
  same=np.zeros(len(m),bool)
  # El H5AD usa bloques altos y pocas columnas contiguas. Hacemos una sola pasada por las 180.
  unique=np.sort(pairs.ravel())
  rows=np.searchsorted(unique,pairs)
  same[:]=True
  for i in range(0,x.shape[1],6):
   part=x[:,i:i+6][unique]
   same&=(part[rows[:,0]]==part[rows[:,1]]).all(axis=1)
  diag.append(['X_180',len(m),same.sum(),0,0])
  print('idénticas X',same.sum(),flush=True)
  save(pd.DataFrame(diag,columns='variable pares iguales vacios_a vacios_b'.split()),'xy_perfiles')
if __name__=='__main__':main()
