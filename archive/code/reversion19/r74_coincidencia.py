"""Simultaneous toy inputs identifiable by group coincidences, independent of any internal half order."""
from r74_enlace import b,a,torch,os,math,np,pd,sys,time,hist,change,STATES,ast,Path,coords,ledger,init,CODES,SCHEDULE,PROBE,T0
from r74_enlace import one as frozen
from types import FunctionType
ROOT=b.F/'coincidencia'
def ideal(seed,swap,flip):
 r=np.random.default_rng(seed+19212026)
 sign=r.choice([-1,1],size=8);p=r.permutation([1,-1]);q=r.permutation([1,-1])
 rel=np.r_[p,r.permutation([1,1,1,-1])*(-1)**swap,q]
 u=sign[:,None]*np.array([1,-1,-1,1])[None,:]
 v=u*rel[:,None]
 h=np.stack([u,-u,v,-v]).reshape(4,32)*(-1)**flip
 assert np.all(h.sum(0)==0) and np.all(h.sum(1)==0)and np.all(h@np.arange(32)==0)
 for j in range(8):
  assert np.all(h[:,4*j:4*j+4]@np.arange(4)==0)and np.all(h[:,4*j:4*j+4].sum(1)==0)
 return h
def design(n,part,query,mode):
 n,_,_=b.design(n,0,query,mode)
 B=n['B']
 x=np.zeros((34,B,400,2),np.float32)
 a=np.zeros((B,8,400),np.float32)
 labels=np.zeros((B,2),int);given=np.zeros((B,4,32,2),np.int8)
 for j,seed in enumerate(n['seeds']):
  cells,out,perm,code=coords(seed)
  start=cells[:4,:16].reshape(4,2,8)
  for gr in range(4):
   assert n['priv_masks'][j,gr,cells[gr,24:]].sum()==11
   for k in range(2):a[j,2*gr+k,start[gr,k]]=1
  for r,u in enumerate(code[2*part:2*part+2]):
   labels[j,r]=u
   bits=ideal(seed,u%2,u//2)
   alt=ideal(seed,1-u%2,u//2)
   assert np.array_equal(bits[:2],alt[:2])
   assert np.array_equal(bits[:,:8],alt[:,:8])and np.array_equal(bits[:,-8:],alt[:,-8:])
   assert np.array_equal(bits[2:,8:24],-alt[2:,8:24])
   x[:,j,out[:4],r]=1
   for gr in range(4):
    x[0,j,cells[gr,:16],r]=1;x[-1,j,cells[gr,:16],r]=1
    x[1:-1,j,:,r][np.ix_(bits[gr]>0,cells[gr,:16])]=1
   # Count overlap on the actual physical current before storing any metadata.
   def decode(sets):
    z=x[1:-1,j,:,r][:,sets].sum(-1)
    assert np.all((z==16)|(z==0))and (z.sum(1)==32).all()
    return (z[:,:2].T@z[:,2:])/256
   match=decode(cells[:4,:16])
   assert np.array_equal(match,decode(cells[:4,15::-1]))
   assert np.array_equal(match,6+4*np.eye(2)[np.arange(2)^(u%2)])
   given[j,:,:,r]=bits
   assert np.all(x[:,j,:,r].sum(0)[cells[:4,:16].ravel()]==18)
 assert (x[1:-1].sum(2)==36).all()and(x[[0,-1]].sum(2)==68).all()
 assert not np.any((x.max(0)+n['test'].numpy())>1.)
 assert not np.any((a.sum(1)+n['priv_masks'].numpy().sum(1))>1)
 assert np.all(a.sum(2)==8)
 n['pulsos']=torch.from_numpy(x*820.);n['mitades']=torch.from_numpy(a)
 return n,labels,given
# Preserve R74 integration, reload tests, readout locations, noise handling and storage format.
one=FunctionType(frozen.__code__,dict(frozen.__globals__,ROOT=ROOT,design=design))
def main(argv):
 seed=int(argv[0]);assert seed in (88000,89000)
 g=init();p=a.config()[0]['cambio']
 net=g['build_architectures'](list(range(seed,seed+64)))
 ROOT.mkdir(parents=True,exist_ok=True)
 if argv[1:]==['prueba']:
  for query in (0,1):
   for j in (0,1):
    for part in (0,1):
     n=g['slice_arch'](net,j*32,j*32+32)
     z,label,real=design(n,part,query,'sinhint')
     assert np.array_equal(label,ledger(seed)[j*32:j*32+32,part*2:part*2+2])
  print('Comprobados 64 circuitos y cuatro asignaciones por red')
  return
 for tag in (argv[1:]or list(CODES)):
  for part in (0,1):
   for j in (0,1):
    ci=140+(seed-88000)//100+2*part+j
    n=g['slice_arch'](net,j*32,j*32+32);clock=time.monotonic()
    print('Inicio',tag,seed,ci,flush=True)
    one(g,n,p,seed,ci,part,tag)
    print('OK',tag,seed,ci,round(time.monotonic()-clock,1),'s',flush=True)
if __name__=='__main__':main(sys.argv[1:])
