"""Read the deposited temporal components. No movie access, no neuron assigned by activity."""
from c74_espacio import *
from scipy.sparse import csr_matrix
def tracefile(i):return C/'trazas'/f'{i:03}.npz'
def make_quarters(x):
 # Integrate each acquisition frame between adjacent time midpoints and split at bin boundaries.
 t=x['t'];u=np.r_[5.,(t[:-1]+t[1:])*.5,665.]
 assert np.allclose(x['dt'],np.diff(u))
 v=np.unique(np.r_[u,np.arange(2641)/4+5.])
 q=(v[:-1]+v[1:])*.5
 h=csr_matrix((np.diff(v)*4,(np.floor((q-5)*4).astype(int),nearest(q,t))),shape=(2640,len(t)))
 assert np.allclose(h.sum(1),1)and np.allclose(np.array(h.sum(0))[0],4*x['dt'])
 return h
def get_trace(i):
 with np.load(tracefile(i),allow_pickle=False)as f:return dict(f)
def stats0(c,x):
 p=np.quantile(c,[.01,.5,.99],axis=0)
 o=dict(mini=c.min(0),maxi=c.max(0),p1=p[0],p50=p[1],p99=p[2],rango=np.ptp(c,axis=0),amplitud=p[2]-p[0],sd=c.std(0),
        maxpaso=np.abs(np.diff(c,axis=0)).max(0),dif_sd=np.diff(c,axis=0).std(0),cambios=np.count_nonzero(c[1:]!=c[:-1],axis=0),
        positivos=np.mean(c>0,axis=0),todos_ceros=np.all(c==0,axis=0))
 sel=np.floor((x['t']-5)/30).astype(int);assert set(sel)==set(range(22))
 values=np.stack([np.ptp(c[sel==k],axis=0)for k in range(22)])
 o.update(planos=np.sum(values==0,axis=0),segmentos=np.sum(values>0,axis=0),mediana_30=np.median(values,axis=0))
 return o
def extract(z,i,check=False):
 assert z['kind']=='OF'
 k=z['accepted'];x=ofseries(z,k)
 use=(z['t']>=5)&(z['t']<665)
 with h5py.File(path(i))as f:
  v=f['processing/ophys/Fluorescence/C']
  assert np.array_equal(v['timestamps'][:],z['t'])
  r=np.flatnonzero(use)
  a=v['data'][r[0]:r[-1]+1,:][:,k].astype(float)
  assert np.array_equal(v['rois'][:],np.arange(len(k)))
 assert a.shape==(len(x['t']),k.sum())and np.isfinite(a).all()
 s=stats0(a,x);M=make_quarters(x)
 label=spatial(x,6)[0]
 cell=np.eye(36)[label]
 ix=np.floor((x['t'][x['frame']]-5)*4).astype(int)
 z0=np.bincount(ix*x['n']+x['com'],minlength=x['n']*2640).reshape(2640,-1)
 assert np.array_equal(z0.sum(0),counts(z,5,665)[k])and z0.max()<65535
 w=M@cell;assert np.allclose(w.sum(1),1)
 data=dict(**s,component_id=z['gid'][k],trace=(M@a).astype(np.float32),xy=M@x['xy'],r=M@x['r'],speed=M@x['speed'],
         n=z0.astype(np.uint16),zone=w)
 assert np.allclose(np.mean(data['trace'],axis=0,dtype=np.float64),np.average(a,weights=x['dt'],axis=0),atol=2.e-5,rtol=1.e-6)
 d=tracefile(i);d.parent.mkdir(exist_ok=True,parents=True)
 if check:
  stored=get_trace(i)
  assert sorted(data)==sorted(stored)and all(np.array_equal(val,stored[key])for key,val in data.items())
  return
 tmp=d.with_suffix(f'.{os.getpid()}.partial.npz')
 np.savez_compressed(tmp,**data);tmp.replace(d)
def trace_groups():
 for meta,g,ids in groups():
  q=[]
  for z,i in zip(g,ids,strict=True):
   if not tracefile(i).exists():extract(z,i)
   y=get_trace(i)
   assert np.array_equal(y['component_id'],z['gid'][z['accepted']])
   assert np.array_equal(y['n'].sum(0),counts(z,5,665)[z['accepted']])
   q.append(y)
  yield meta,g,q,ids
if __name__=='__main__':
 for m,g,q,i in trace_groups():print('Comprobado',m['animal']+1,len(q),flush=True)
