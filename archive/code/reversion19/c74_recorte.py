"""Geometric features of all independent CNMF-E image masks in EOF. No temporal information used."""
from c74_mascara import *
from scipy.ndimage import map_coordinates
K=31
def cropfile(i):return C/'huellas'/f'{i:03}.npz'
def extract(i,z):
 assert info(i)[1]in ('EOF','OF','CPFE','MOF')
 with h5py.File(path(i))as f:
  x=f['processing/ophys/ImageSegmentation/PlaneSegmentation/image_mask']
  tot,H,W=x.shape
  assert tot==len(z['accepted'])
  positions=[];patch=[];quality=[]
  base=(np.indices((K,K))-(K-1)/2.).astype(float)
  for start in range(0,len(x),32):
   for mask in x[start:start+32]:
    assert np.isfinite(mask).all()and mask.min()>=0
    y0,x0=np.nonzero(mask>0);mass=mask[y0,x0].astype(float)
    if not len(mass):
     positions.append([np.nan,np.nan]);patch.append(np.zeros(K*K,np.float32));quality.append([0.,0.,0.,0.]);continue
    u0=np.stack([x0,y0],axis=1)
    center=mass@u0/mass.sum()
    radius=np.sqrt(np.sum((u0-center)**2,axis=1))
    amps=np.dot(mass,mass)
    q=np.sum(mass[radius<=15]**2)/amps
    moments=mass@(radius*radius)/mass.sum()
    positions.append(center);quality.append([len(mass),q,moments,mass.sum()])
    patch0=map_coordinates(mask,base+center[::-1,None,None],order=1,mode='constant',cval=0.,prefilter=False).reshape(-1)
    patch.append(patch0/max(np.linalg.norm(patch0),1.e-12))
 xy=np.stack(positions);values=np.stack(patch)
 good=z['accepted']
 found=pairfile(i)
 if found.exists():
  with np.load(found,allow_pickle=False)as v:
   assert np.allclose(v['coord'],xy[good],atol=1.e-6)
   assert np.array_equal(v['gids'],z['gid'][good])
 assert np.isfinite(xy[good]).all()
 p=cropfile(i);p.parent.mkdir(exist_ok=True,parents=True)
 tmp=p.with_suffix(f'.{os.getpid()}.partial.npz')
 np.savez_compressed(tmp,coord=xy,patch=values,good=good,tag=z['gid'],stats=np.stack(quality),w=W,h=H)
 tmp.replace(p)
def crop(i):
 with np.load(cropfile(i),allow_pickle=False)as f:return dict(f)
def run():
 v=[]
 for m,g,ids in groups('EOF'):
  for z,i in zip(g,ids,strict=True):
   if not cropfile(i).exists():extract(i,z)
   y=crop(i)
   assert np.array_equal(y['good'],z['accepted'])and np.array_equal(y['tag'],z['gid'])
   for level,ok in [('aceptada',y['good']),('rechazada',~y['good'])]:
    q=y['stats'][ok];p=y['patch'][ok]
    a=np.linalg.norm(p,axis=1)
    v.append(dict(dia=z['step'].item(),tipo=level,total=len(q),sin_masa=np.count_nonzero(q[:,0]==0),
        sin_parche=sum(a<.99),pequena=sum(q[:,0]<10),fraccion90=sum(q[:,1]>=.9),p_ancho=int(y['w']),p_alto=int(y['h'])))
  print('Huellas',m['animal']+1,flush=True)
 a=pd.DataFrame(v);b=a.groupby(['dia','tipo'],as_index=False).agg(n=('total','sum'),sesiones=('total','size'),
       sin_masa=('sin_masa','sum'),sin_parche=('sin_parche','sum'),pequena=('pequena','sum'),fraccion90=('fraccion90','sum'),
       ancho_min=('p_ancho','min'),alto_min=('p_alto','min'))
 out(b,'recorte');print(b.to_string(index=False),flush=True)
if __name__=='__main__':run()
