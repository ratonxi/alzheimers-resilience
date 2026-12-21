"""Read one complete public EDF at a time. Emit compact power matrices without patient codes or words."""
from pal74_ventanas import *
import struct
from scipy.fft import rfft
WIN=(-1.,-.6,0.,.2,.6,1.,1.4)
BAND=('alta','alta0','mas_alta','theta','alfa','beta','baja','red')
FREQ=((70,110),(70,110),(110,150),(4,8),(8,13),(13,30),(30,50),(57.5,65))
def prep(hz):
 width=round(hz*.4)
 cut=np.rint(np.array(WIN)*hz).astype(int)
 ids=cut[:,None]+np.arange(width)
 f=np.arange(1+width//2)*2.5
 mask=np.stack([(f>=a)&(f<b)for a,b in FREQ])
 mask[0]&=np.abs(f-100)>2.5;mask[2]&=np.abs(f-120)>2.5
 co=np.hanning(width)
 W=mask.T*2/(co@co)/width
 assert mask.sum(1).min()>0 and mask[0].sum()==13
 edges=np.rint(np.arange(-20,37)*hz*.05).astype(int)
 return ids,co,W,edges
def power(y,co,W):
 dx=y.astype('float64')
 dx-=dx.mean(-1,keepdims=True)
 u=np.abs(rfft(co*dx,axis=-1,workers=1))
 return (u**2)@W
def test_independent(p,t,v,hz,k,result,co,W,edges):
 # independent seek and unpack, explicit sum at each Fourier frequency
 nc=len(t['samples'])-1
 f=np.arange(W.shape[0])*2.5
 width=round(hz*.4)
 mx=0.;n=0;bad=0;sd=0.
 with p.open('rb') as h:
  for j in sorted({0,len(v)//2,len(v)-1}):
   for c in sorted({0,nc//2,nc-1}):
    gain=(t['hi'][c]-t['lo'][c])/(t['raw_hi'][c]-t['raw_lo'][c])
    for l,a in enumerate(WIN):
     st=int(v[j])+int(round(a*hz))
     ar=[]
     while len(ar)<width:
      bi,r=divmod(st+len(ar),int(t['samples'][c]))
      take=min(width-len(ar),int(t['samples'][c])-r)
      ptr=int(t['header'])+2*(bi*int(sum(t['samples']))+int(sum(t['samples'][:c]))+r)
      h.seek(ptr);ar.extend(struct.unpack(f'<{take}h',h.read(2*take)))
     good=min(ar)>t['raw_lo'][c] and max(ar)<t['raw_hi'][c]and min(ar)!=max(ar)
     bad+=good!=result['ok'][j,c,l]
     w=(np.array(ar)-np.mean(ar))*co
     use=(f>=70)&(f<110)&(np.abs(f-100)>2.5)
     ph=-2j*np.pi/width*np.outer(np.flatnonzero(use),np.arange(width))
     alt=np.sum(abs(np.exp(ph)@w)**2)*2/(co@co)/width*gain**2
     comp=result['bands'][j,c,l,0]
     delta=abs(float(comp)-alt)
     mx=max(mx,delta/max(1e-12,alt));sd=max(sd,delta)
     assert np.isclose(alt,comp,atol=1.e-10,rtol=3e-6),(alt,comp);n+=1
 assert bad==0
 return n,mx,sd
def extract(i,p,sha,s,t,hz):
 off=np.stack([a['offset']for a in s])
 v=off.ravel()
 nc=int(valid(t).sum());per=int(t['samples'][0]);rest=int(t['samples'][-1])
 gain=(t['hi'][:-1]-t['lo'][:-1])/(t['raw_hi'][:-1]-t['raw_lo'][:-1])
 zero=t['lo'][:-1]-gain*t['raw_lo'][:-1]
 ids0,co,W,edges=prep(hz)
 lo=int(min(edges.min(),ids0.min()));hi=int(max(edges.max(),ids0.max()+1))
 pos=ids0-lo
 bins=np.diff(edges)
 assert bins.min()>=24 and hi/hz<1.81
 n=len(v);m=len(WIN)
 ans=dict(offset=off,hz=hz,sha=sha,band=np.array(BAND),start=np.array(WIN),labels=np.array([a['number']for a in s],dtype='int32'))
 ans.update(bands=np.empty((n,nc,m,len(BAND)),np.float32),ok=np.empty((n,nc,m),bool),
     flags=np.empty((n,nc,m),np.int8),rms=np.empty((n,nc,m),np.float32),volt=np.empty((n,nc,len(bins)),np.float32))
 raw=np.memmap(p,mode='r',dtype='<i2',offset=t['header'],shape=(t['records'],per*nc+rest))
 buf=raw[:,:nc*per].reshape(t['records'],nc,per)
 try:
  for j in range(0,n,8):
   b=slice(j,min(j+8,n));first=v[b]+lo
   b0,z=first//per,first%per
   block=np.arange(1+(hi-lo+per-2)//per)
   kk=b0[:,None]+block
   assert ((v[b]+hi)<=per*t['records']).all()and kk.min()>=0
   data=buf[np.minimum(kk,t['records']-1)].transpose(0,2,1,3).reshape(len(first),nc,-1)
   t0=(z[:,None,None]+np.arange(hi-lo)[None,None,:])
   d=np.take_along_axis(data,t0,axis=2)
   assert d.shape==(len(first),nc,hi-lo)
   volt=np.add.reduceat(d[:,:,:edges[-1]-lo],edges[:-1]-lo,axis=2,dtype=np.int64)
   ans['volt'][b]=(volt/bins)*gain[:,None]+zero[:,None]
   for l in range(m):
    y=d[:,:,pos[l,0]:pos[l,-1]+1]
    y0=y.min(-1);y1=y.max(-1)
    clip=(y0<=t['raw_lo'][:-1])|(y1>=t['raw_hi'][:-1])
    flat=y0==y1
    ans['flags'][b,:,l]=1*clip+2*flat
    ans['ok'][b,:,l]=~(clip|flat)
    ans['rms'][b,:,l]=np.std(y,-1)*gain
    ans['bands'][b,:,l]=power(y,co,W)*gain[:,None]**2
 finally:
  del buf;del raw
 assert all(np.isfinite(ans[k]).all()for k in ('volt','bands','rms'))
 ans['validate']=np.array(test_independent(p,t,v,hz,i,ans,co,W,edges))
 return ans
def path(i):return loc(i,'potencia.npz')
def opened(i):
 with np.load(path(i),allow_pickle=False)as f:
  return {k:f[k]for k in f.files}
def analyze(i,overwrite=False):
 start=time.monotonic()
 s,r,t,hz=select(i)
 if not s:return (i,'fuera')
 q=path(i)
 if q.exists()and not overwrite:
  with np.load(q,allow_pickle=False)as f:
   assert str(f['sha'])==json.loads(loc(i,'json').read_bytes())['sha_esperado']
   assert np.array_equal(f['offset'],np.stack([a['offset']for a in s]))
   assert np.all(f['band']==np.array(BAND)) and np.all(f['start']==np.array(WIN))
  return (i,'ya')
 with localfile(i)as (p,sha):
  mark=time.monotonic()
  a=extract(i,p,sha,s,t,hz)
  b=q.with_suffix('.nuevo.npz')
  np.savez(b,**a)
  with np.load(b,allow_pickle=False)as h:
   assert all(np.array_equal(a[k],h[k])for k in a)
  b.replace(q)
 return (i,'OK',len(s),r['n_c'],round(mark-start,1),round(time.monotonic()-mark,1),round(r['peso']/1e6))
def run():
 work=sorted(range(len(filelist())),key=lambda i:filelist()[i]['edf']['size'])
 jobs=int(os.environ.get('PAL_WORKERS','2'))
 assert 1<=jobs<=2
 if len(sys.argv)>1:work=list(map(int,sys.argv[1:]))
 assert len(work)==len(set(work))and min(work)>=0 and max(work)<len(filelist())
 def try1(i):
  try:return analyze(i)
  except (RuntimeError,requests.RequestException) as exc:return (i,'ERROR DE RED',type(exc).__name__)
 with ThreadPoolExecutor(max_workers=jobs) as pool:
  for j,r in enumerate(pool.map(try1,work)):
   print(j+1,*r,flush=True)
 if len(work)==len(filelist()):assert len(list(P.glob('archivo_*.potencia.npz')))==137
if __name__=='__main__':run()
