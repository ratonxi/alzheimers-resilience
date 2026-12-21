"""Verify correspondence of component positions and optical weights, reading masks in blocks."""
from c74_secuencia import *
from scipy.sparse import csr_matrix,vstack
from scipy.spatial.distance import cdist
def pairfile(i):return C/'pares'/f'{i:03}.npz'
def optical(g,i):
 z=g[0];sel=z['accepted']
 annotated=all(k in z for k in ('center_x','center_y'))
 if annotated:assert all(np.array_equal(z[k][sel],j[k][sel])for k in ('center_x','center_y')for j in g)
 XY=np.stack([z['center_x'][sel],z['center_y'][sel]],axis=1)if annotated else None
 ix=np.flatnonzero(sel);parts=[]
 with h5py.File(path(i))as f:
  x=f['processing/ophys/ImageSegmentation/PlaneSegmentation/image_mask']
  for start in range(0,len(x),32):
   sel0=sel[start:start+32]
   if sel0.any():
    v=x[start:start+32][sel0]
    assert np.isfinite(v).all()and v.min()>=0 and v.max()>0
    parts.append(csr_matrix(v.reshape(len(v),-1)))
  W=x.shape[2];H=x.shape[1]
 a=vstack(parts,format='csr').astype(float);assert len(ix)==a.shape[0]
 norms=np.sqrt(a.multiply(a).sum(1).A[:,0]);mass=a.sum(1).A[:,0];assert min(norms)>0
 pos=np.stack([a@b.ravel()for b in np.indices((H,W))[::-1]],axis=1)/mass[:,None]
 l2=np.linalg.norm(pos-XY,axis=1)if annotated else np.full(len(ix),np.nan)
 b=a.multiply(1/norms[:,None]).tocsr()
 c=(b@b.T).toarray()
 assert np.allclose(np.diag(c),1)and c.min()>=0
 d=cdist(pos,pos)
 q=pairfile(i);q.parent.mkdir(exist_ok=True,parents=True)
 tmp=q.with_suffix(f'.{os.getpid()}.partial.npz')
 np.savez_compressed(tmp,coord=pos,distance=d,cosine=c,error=l2,nonzero=np.diff(a.indptr),mass=mass,gids=z['gid'][sel],W=W,H=H)
 tmp.replace(q)
def opt_read(g,i):
 f=pairfile(i)
 if not f.exists():optical(g,i)
 with np.load(f,allow_pickle=False) as w:a=dict(w)
 assert np.array_equal(a['gids'],g[0]['gid'][g[0]['accepted']])
 return a
def run():
 v=[]
 for m,g,ix in groups():
  a=opt_read(g,ix[0])
  r,s=np.triu_indices(len(a['gids']),1)
  dist=a['distance'][r,s];cs=a['cosine'][r,s];med=np.median(dist)
  v.append(dict(**m,n=len(a['gids']),pares=len(r),superpuestos=sum(cs>0),medio=med,p10=np.quantile(dist,.1),p90=np.quantile(dist,.9),cerca=dist.min(),
       sin_superposicion_lejanos=sum((dist>=med)&(cs==0)),max_distancia_solapados=np.max(dist[cs>0],initial=0),max_error=a['error'].max(),
       err_med=np.median(a['error']),media_area=np.mean(a['nonzero']),coseno_max=cs.max(),ancho=int(a['W']),alto=int(a['H'])))
  print(m['animal']+1,flush=True)
 a=pd.DataFrame(v);private(a,'optica')
 z=[]
 for k in a.columns.drop(['animal','tarea','grupo','cond','sex','edad','fecha']):
  y=a[k]
  z.append(dict(medida=k,ratones=len(y),total=y.sum(),media=y.mean(),min=y.min(),mediana=y.median(),max=y.max()))
 out(z,'optica');print(pd.DataFrame(z).round(5).to_string(index=False),flush=True)
if __name__=='__main__':run()
