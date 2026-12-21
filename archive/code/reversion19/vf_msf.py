"""Lectura acotada de tablas públicas MSF de PXD037367, por rangos HTTPS y solo lectura.
Descarga únicamente páginas necesarias. No ejecuta SQL, extensiones ni piezas del depósito."""
import concurrent.futures as cf,hashlib,time,threading,requests,json,re,struct,os,csv
from pathlib import Path
from functools import lru_cache
from urllib3.exceptions import HTTPError as HttpReadError
from collections import Counter
ROOT='https://ftp.pride.ebi.ac.uk/pride/data/archive/2023/07/PXD037367/'
P=4096
def u16(b,k):return struct.unpack_from('>H',b,k)[0]
def u32(b,k):return struct.unpack_from('>I',b,k)[0]
def var(b,k):
 u=0
 for j in range(8):
  x=b[k];k+=1;u=(u<<7)|(x&127)
  if x<128:return u,k
 return (u<<8)|b[k],k+1
def rec(b):
 n,h=var(b,0);d=n
 assert 0<n<=len(b)
 out=[]
 while h<n:
  x,h=var(b,h)
  if x==0:u=None
  elif x<7:
   ll=(0,1,2,3,4,6,8)[x]
   u=int.from_bytes(b[d:d+ll],byteorder='big',signed=True);d+=ll
  elif x==7:u=struct.unpack_from('>d',b,d)[0];d+=8
  elif x<=9:u=x-8
  elif x<=11:raise ValueError('Tipo reservado')
  else:
   ll=(x-12)//2
   u=b[d:d+ll];d+=ll
   if x%2:u=u.decode('UTF-8')
  out.append(u)
 assert len(b)==d and h==n
 return tuple(out)
def parts(b,j=0):
 typ=b[j];assert typ in [5,13],typ
 n=u16(b,j+3);h=j+(12 if typ==5 else 8)
 pts=struct.unpack_from('>'+str(n)+'H',b,h)
 assert all(h+2*n<=v<P for v in pts)
 if typ==5:return [u32(b,p) for p in pts]+[u32(b,j+8)],[]
 return [],pts
class DB:
 def __init__(self,lote,cache,first=128,limit=1_000_000_000,block=1024,users=3):
  assert lote in range(1,7)
  self.lote=lote;self.url=ROOT+f'21323-Plex{lote}.msf'
  self.folder=Path(cache)/('msf'+str(lote))
  self.folder.mkdir(parents=True,exist_ok=True)
  self.sites={};self.local=threading.local()
  self.used={};self.last=None;self.limit=limit;self.loaded=0;self.block=block;self.users=users
  self.chk=threading.Lock()
  for p in self.folder.glob('*.dat'):
   m=re.fullmatch(r'(\d+)_(\d+)\.dat',p.name)
   if not m:continue
   a,b=map(int,m.groups())
   assert b-a+1==p.stat().st_size//P
   self.store(a,b,p)
  if 1 not in self.sites:self.fetch(1,first)
  p=self.page(1)
  assert p[:16]==b'SQLite format 3\x00'and u16(p,16)==P and p[20]==0 and u32(p,56)==1
  self.size=u32(p,28)*P
  assert self.size==self.last[0]
  self.schema=self.schema_read()
  self.tables={q[1]:(q[3],q[4])for q in self.schema if q[0]=='table'}
 def client(self):
  if not hasattr(self.local,'session'):
   self.local.session=requests.Session()
  return self.local.session
 def store(self,a,b,p):
  md=json.loads(p.with_suffix('.json').read_text(encoding='UTF8'))
  ident=(md['bytes_total'],md['etag'])
  assert md['original']==self.url and md['desde']==a and md['hasta']==b
  assert self.last in (None,ident)
  self.last=ident
  for k in range(a,b+1):self.sites[k]=(a,p)
 def fetch(self,a,b):
  assert 0<a<=b and b-a+1<=max(4096,self.block)
  if hasattr(self,'size'):assert b*P<=self.size
  sz=P*(b+1-a)
  with self.chk:
   if self.loaded+sz>self.limit:raise RuntimeError('límite de transferencia '+str(self.limit))
   self.loaded+=sz
  filename=self.folder/f'{a}_{b}.dat'
  if filename.exists():
   with self.chk:self.store(a,b,filename)
   return
  st=P*(a-1);end=P*b-1
  for n in range(5):
   try:
    with self.client().get(self.url,headers={'Range':f'bytes={st}-{end}','Accept-Encoding':'identity'},stream=True,timeout=(10,23 if sz<1_000_000 else 75))as resp:
     resp.raise_for_status()
     if resp.status_code!=206:raise RuntimeError('Se requiere rango HTTPS 206')
     code=resp.headers['Content-Range']
     full=int(code.split('/')[-1]);etag=resp.headers['ETag']
     assert code==f'bytes {st}-{end}/{full}'
     assert self.last in (None,(full,etag))
     v=resp.raw.read(sz+1)
     if len(v)!=sz:raise OSError('rango incompleto')
     break
   except (requests.RequestException,OSError,TimeoutError,HttpReadError)as e:
    if n==4:raise
    time.sleep(2**n)
  md=dict(original=self.url,bytes_total=full,etag=etag,desde=a,hasta=b,bytes=len(v),sha256=hashlib.sha256(v).hexdigest())
  tmp=filename.with_suffix('.part')
  tmp.write_bytes(v)
  filename.with_suffix('.json').write_text(json.dumps(md,sort_keys=True),encoding='UTF8')
  tmp.replace(filename)
  with self.chk:self.store(a,b,filename)
 @lru_cache(maxsize=42)
 def data(self,filename):
  v=filename.read_bytes();md=json.loads(filename.with_suffix('.json').read_text(encoding='UTF8'))
  assert hashlib.sha256(v).hexdigest()==md['sha256']
  self.used[filename.name]=md
  return v
 def page(self,number):
  if number not in self.sites:self.fetch(number,number)
  a,p=self.sites[number];st=(number-a)*P
  return self.data(p)[st:st+P]
 def pre(self,pages,gap=32):
  ps=sorted(set(pages)-self.sites.keys())
  if not ps:return
  blocks=[];a=b=ps[0]
  for t in ps[1:]:
   if t-b>gap+1 or t-a>=self.block:
    blocks.append((a,b));a=t
   b=t
  blocks.append((a,b))
  total=sum(b-a+1 for a,b in blocks)
  if self.loaded+P*total>self.limit:raise RuntimeError(f'{len(ps)} páginas, {len(blocks)} grupos, {P*total} bytes')
  if len(blocks)>560:raise RuntimeError(f'{len(blocks)} solicitudes. Revisar rangos.')
  with cf.ThreadPoolExecutor(max_workers=self.users)as service:list(service.map(lambda t:self.fetch(*t),blocks))
 def read(self,b,p,overflow=True):
  n,h=var(b,p);key,h=var(b,h)
  if n<=P-35:return key,rec(b[h:h+n])
  if not overflow:return key,('LARGO',n)
  if n>5_000_000:raise ValueError(n)
  M=(P-12)*32//255-23
  K=M+(n-M)%(P-4);L=K if K<=P-35 else M
  payload=bytearray(b[h:h+L]);q=u32(b,h+L)
  while len(payload)<n:
   assert q>0
   c=self.page(q);payload+=c[4:4+n-len(payload)];q=u32(c,0)
  assert not q and len(payload)==n
  return key,rec(payload)
 def schema_read(self):
  out=[]
  for key,row in self.rows(self.tree(1)[0]):out.append(row)
  return out
 def tree(self,root,levels=10,gap=32):
  layer=[self.tables[root][0]if isinstance(root,str)else root];sizes=[]
  for lev in range(levels):
   self.pre(layer,gap)
   if self.page(layer[0])[100 if layer[0]==1 else 0]==13:return layer,sizes
   new=[]
   for pg in layer:
    b=self.page(pg)
    v,p=parts(b,100 if pg==1 else 0)
    assert v and not p
    new.extend(v)
   sizes.append(len(layer));layer=new
  return layer,sizes
 def rows(self,pages,overflow=True):
  for pg in pages:
   b=self.page(pg);v,pts=parts(b,100 if pg==1 else 0)
   assert not v
   for p in pts:yield self.read(b,p,overflow)
if __name__=='__main__':
 from origenes import C
 db=DB(1,C/'msf_21323',first=512)
 print(len(db.tables),db.size,db.loaded)
 print(' '.join(t for t in db.tables if not re.search(r'Decoy|Workflow|DataType|Distribution|Proteoform|^(?:System|Search|Enum|Report|Schema)',t)))
