"""Lectura acotada de tablas y trenes de disparos NWB en archivos públicos de DANDI por rangos HTTPS.
No interpreta código ni imágenes de estímulo. Conserva bloques en caché local, separados de las tablas agregadas."""
from pathlib import Path
import numpy as np
import os,json,io,sys,csv,hashlib,time,re,requests,threading,concurrent.futures as cf
os.environ['HDF5_PLUGIN_PRELOAD']='::'
import h5py
D=Path(__file__).parent.resolve()
F=D/'fuentes';R=D/'res'
C=Path(os.environ.get('REV_CACHE','data/reversion_20261219'))/'d73'
VERS={'001187':'0.240904.2347','000469':'0.240123.1806','000004':'0.220126.1852'}
root='https://api.dandiarchive.org/api/'
def digest(t):return hashlib.sha256(t).hexdigest()
def listed(num):
 f=F/('d73_'+num+'_assets.json')
 t=json.loads(f.read_bytes())
 assert t['next']==None and t['count']==len(t['results'])
 z=json.loads((F/('d73_'+num+'_meta.json')).read_bytes());assert z['license']==['spdx:CC-BY-4.0']
 assert VERS[num] in str(z)
 def use(x):return x['path'].endswith('.nwb') and (num!='000469' or 'ses-2_'in x['path'])
 return sorted([x for x in t['results']if use(x)],key=lambda x:x['path'])
def cohort(a):
 # The same public subject folder is a grouping key within a release, never across releases.
 subs=sorted(set(x['path'].split('/')[0] for x in a))
 return [subs.index(x['path'].split('/')[0]) for x in a]
def api(x):
 assert re.fullmatch('[a-f0-9-]{36}',x['asset_id'])
 return root+'assets/'+x['asset_id']+'/download/'
def atomic(p,z):
 if p.is_file():assert digest(p.read_bytes())==digest(z);return
 tmp=p.with_suffix(p.suffix+'.tmp')
 with tmp.open('wb')as f:f.write(z)
 tmp.replace(p)
class Sparse(io.RawIOBase):
 page=262144
 def __init__(self,num,index,download=True):
  super().__init__()
  self.d=listed(num)[index]
  self.url=api(self.d);self.link=None;self.cap=self.d['size']
  self.home=C/num/(str(index).zfill(3)+'_'+self.d['asset_id'])
  self.home.mkdir(parents=True,exist_ok=True)
  self.cursor=0;self.blocks={};self.conn=requests.Session()
  self.allow=download;self.received=0
  self.etag=self.home/'etag.txt'
 def fetch(self,j):
  lo=j*self.page;hi=min((j+1)*self.page,self.cap)-1
  assert 0<=lo<=hi<self.cap
  path=self.home/(str(lo)+'_'+str(hi)+'.bin');proof=path.with_suffix('.sha256')
  if path.exists() and proof.exists():
   b=path.read_bytes()
   assert len(b)==hi-lo+1 and digest(b)==proof.read_text().strip() and self.etag.is_file()
   return b
  if not self.allow:raise FileNotFoundError(path.name)
  for n in range(5):
   if n:time.sleep(min(2**n,10))
   try:
    with self.conn.get(self.link or self.url,headers={'Range':f'bytes={lo}-{hi}','Accept-Encoding':'identity'},stream=True,timeout=(10,45))as v:
     if v.status_code in (408,429,500,502,503,504)or(v.status_code==403 and self.link is not None):self.link=None;continue
     if v.status_code!=206:raise RuntimeError('No se puede leer por intervalos, HTTP '+str(v.status_code))
     assert v.headers.get('Content-Range')==f'bytes {lo}-{hi}/{self.cap}'
     assert int(v.headers.get('Content-Length',hi-lo+1))==hi-lo+1
     assert v.url.startswith('https://')
     etag=v.headers['ETag'].strip('"');assert re.fullmatch(r'[a-zA-Z0-9-]{10,100}',etag)
     b=v.content
     if len(b)!=hi-lo+1:continue
     atomic(self.etag,etag.encode())
     atomic(path,b);atomic(proof,digest(b).encode())
     self.received+=len(b);self.link=v.url
     return b
   except requests.RequestException:self.link=None
  raise IOError('Sin acceso completo al bloque solicitado')
 def readable(self):return True
 def seekable(self):return True
 def tell(self):return self.cursor
 def seek(self,offset,whence=0):
  new=int(offset)+[0,self.cursor,self.cap][whence]
  if new<0:raise ValueError('Posición negativa')
  self.cursor=new;return new
 def readinto(self,b):
  target=memoryview(b).cast('B');size=len(target);i=0
  while i<size and self.cursor<self.cap:
   j,d=divmod(self.cursor,self.page)
   if j not in self.blocks:self.blocks[j]=self.fetch(j)
   v=self.blocks[j];n=min(size-i,len(v)-d)
   assert n>0
   target[i:i+n]=v[d:d+n];i+=n;self.cursor+=n
  return i
 def close(self):
  self.conn.close();self.blocks.clear();super().close()
def info(num,i):
 print(num,len(listed(num)),len(set(cohort(listed(num)))),flush=True)
 with Sparse(num,i) as s:
  with h5py.File(s,'r')as f:
   print('Raíz',list(f.keys()))
   for g in ['units','intervals','intervals/trials','processing','general/extracellular_ephys/electrodes','trials','stimulus/presentation','acquisition']:
    if g not in f:continue
    print(g,len(f[g]),list(f[g].keys())[:63],flush=True)
    for k in ['spike_times','spike_times_index','electrodes','electrodes_index','region','location','trial_type','stimulus','start_time']:
     if k in f[g]:
      x=f[g][k];print(k,x.shape,x.dtype)
  print('Bytes',s.received,flush=True)
if __name__=='__main__':
 for key in sys.argv[1:]:info(key,0)
