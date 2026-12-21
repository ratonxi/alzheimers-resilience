from comun import *
from cohortes_abiertas import DIR
from concurrent.futures import ThreadPoolExecutor,as_completed
from threading import local
import io
root=DIR/'GSE263468'
row=read(R/'geo_extra.tsv').iloc[0]
dst=root/row.archivo
url=row.url
def inspect():
 h=requests.head(url,timeout=45)
 print('HEAD',h.status_code,h.headers.get('Content-Length'),h.headers.get('ETag'),h.headers.get('Last-Modified'))
 with requests.get(url,headers={'Range':'bytes=0-4095','Accept-Encoding':'identity'},stream=True,timeout=35) as r:
  print('range',r.status_code,r.headers.get('Content-Range'),r.headers.get('Last-Modified'),next(r.iter_content(64))[:10])
  assert r.status_code==206
  return int(r.headers['Content-Range'].split('/')[-1]),r.headers.get('Last-Modified')
class Remote(io.RawIOBase):
 def __init__(self):
  self.size,self.stamp=inspect();self.loc=0;self.st=requests.Session()
  self.c=root/'rangos';self.c.mkdir(exist_ok=True)
 def seekable(self):return True
 def readable(self):return True
 def tell(self):return self.loc
 def seek(self,offset,whence=0):
  self.loc=[0,self.loc,self.size][whence]+offset;return self.loc
 def readinto(self,b):
  i=self.loc;stop=min(self.size,i+len(b));step=1024**2
  while i<stop:
   j=i//step*step;k=min(j+step,self.size)
   f=self.c/str(j)
   if not f.exists() or f.stat().st_size!=k-j:
    r=self.st.get(url,headers={'Range':f'bytes={j}-{k-1}','Accept-Encoding':'identity'},timeout=45)
    assert r.status_code==206 and len(r.content)==k-j and r.headers['Last-Modified']==self.stamp
    f.write_bytes(r.content)
   z=min(stop,k)
   b[i-self.loc:z-self.loc]=f.read_bytes()[i-j:z-j];i=z
  n=max(0,i-self.loc);self.loc=i;return n
def look():
 with h5py.File(dst if dst.exists() else Remote(),'r') as h:
  print('root',list(h.keys()))
  for k in ['obs','var','layers','raw','X','raw/X']:
   if k in h:
    q=h[k]
    print(k,q.attrs.get('_index'),q.attrs.get('shape'),getattr(q,'shape',None),list(q.keys())[:70] if hasattr(q,'keys') else q.dtype)
    if hasattr(q,'keys') and 'data' in q:print(q['data'].shape,q['data'][:8])
if __name__=='__main__':look()
