"""Read the CNMF-E continuous components, residuals and image overlaps of all masks."""
from c74_recorte import *
def tracename(i):return C/'continuas'/f'{i:03}.npz'
def exposure(t,a,b):
 assert t[0]<a<b<t[-1]and np.all(np.diff(t)>0)
 mid=np.r_[t[0],(t[:-1]+t[1:])/2,t[-1]]
 u=np.unique(np.r_[mid[(mid>a)&(mid<b)],a+np.arange((b-a)*4+1)*.25])
 q=np.searchsorted(mid,(u[:-1]+u[1:])/2)-1
 M=csr_matrix((np.diff(u)*4,(np.floor((u[:-1]-a)*4).astype(int),q)),shape=((b-a)*4,len(t)))
 assert np.allclose(M.sum(1),1)and np.min(q)>=0 and np.max(q)<len(t)
 assert np.allclose(M.sum(0).A[0]/4,np.diff(np.clip(mid,a,b)))
 return M
def over(x,n,v):
 parts=[]
 for j in range(0,n,32):
  u=x[j:j+32];parts.append(csr_matrix(u.reshape(len(u),-1)))
 g=vstack(parts,format='csr').astype(float)
 scale=np.sqrt(g.multiply(g).sum(1).A[:,0]);assert np.isfinite(scale).all()and scale.min()>0
 a=g.multiply(1/scale[:,None]).tocsr()
 c=(a@a.T).toarray()
 assert np.allclose(np.diag(c),1)and c.min()>=0 and np.array_equal(np.diff(g.indptr),v['stats'][:,0])
 return c
def fromdisk(i,z,ref=None):
 n=len(z['gid']);t=z['t'];a=5;b={'CPFE':245,'OF':665}.get(str(z['kind']),575);sel=(t>=a)&(t<b)
 M=exposure(t,a,b);v=crop(i if ref is None else ref)
 out0=dict(nf=np.array([sel.sum()]),accepted=z['accepted'],tag=z['gid'],stats=v['stats'],xy=v['coord'])
 with h5py.File(path(i))as f:
  names=['C','residual'];h=f['processing/ophys/Fluorescence']
  assert all(k in h for k in names)
  for k in names:
   obj=h[k];assert np.array_equal(t,obj['timestamps'][:]) and np.array_equal(obj['rois'][:],np.arange(n))
   assert obj['data'].shape==(len(t),n)
   val=obj['data'][:].astype(float)
   assert np.isfinite(val).all()
   out0[k]=(M@val).astype(np.float32)
   z0=val[sel]
   out0[k+'_min']=z0.min(0);out0[k+'_max']=z0.max(0);out0[k+'_sd']=z0.std(0)
   out0[k+'_cambios']=np.sum(np.diff(z0,axis=0)!=0,axis=0)
   out0[k+'_ceros']=np.sum(z0==0,axis=0)
   s=np.floor((t[sel]-a)/30).astype(int)
   out0[k+'_act']=sum(np.ptp(z0[s==j],axis=0)>0 for j in range((b-a)//30))
   del z0,val
  x=f['processing/ophys/ImageSegmentation/PlaneSegmentation/image_mask']
  if ref is None or ref==i:c=over(x,n,v)
  else:c=readall(ref)['over'].astype(float)
 aa=z['accepted'];o=opt_read([z],i if ref is None else ref)
 assert np.allclose(c[aa][:,aa],o['cosine'],atol=1.e-10)
 out0['over']=c.astype(np.float32)
 return out0
def readall(i):
 with np.load(tracename(i),allow_pickle=False)as f:return dict(f)
def export(i,z,check,ref=None):
 p=tracename(i);p.parent.mkdir(parents=True,exist_ok=True)
 if not p.exists()or check:
  q=fromdisk(i,z,ref)
  if p.exists():
   x=readall(i);assert set(q)==set(x)
   for k in q:assert np.array_equal(x[k],q[k]),(i,k)
  else:
   tmp=p.with_suffix(f'.{os.getpid()}.partial.npz')
   np.savez(tmp,**q);tmp.replace(p)
 x=readall(i);assert np.array_equal(x['tag'],z['gid'])
 return x
def run():
 rows=[]
 for m,g,ids in groups('EOF'):
  for i,z in zip(ids,g,strict=True):
   x=export(i,z,'--verificar'in sys.argv)
   for sel,name in [(x['accepted'],'aceptadas'),(~x['accepted'],'rechazadas')]:
    rows.append(dict(dia=z['step'].item(),muestra=name,n=sel.sum(),con_eventos=z['has'][sel].sum(),cuadros=x['nf'][0],
       plana=sum(x['C_cambios'][sel]==0),res_plana=sum(x['residual_cambios'][sel]==0),
       todos=sum(x['C_act'][sel]==19),positivo=sum(x['C_max'][sel]>0),negativo=sum(x['C_min'][sel]<0)))
  print('Extraído',m['animal']+1,flush=True)
 a=pd.DataFrame(rows);t=a.groupby(['dia','muestra'],as_index=False).sum(numeric_only=True)
 out(t,'eof_residuos')
 print(t.to_string(index=False),flush=True)
if __name__=='__main__':run()
