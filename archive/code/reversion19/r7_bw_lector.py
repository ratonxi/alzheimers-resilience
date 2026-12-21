from pathlib import Path
import numpy as np,pandas as pd,io,requests,re,sys,time,hashlib,gzip
from concurrent.futures import ThreadPoolExecutor
URL='https://www.catlas.org/data/catlas/humanbrain/bigwig/'
TRACKS='LAMP5 LAMP5_LHX6 VIP SNCG PVALB PV_ChCs SST SST_CHODL ITL23 ITL34 ITL4 ITL45 ITL5 ITL6_1 ITL6_2 ET NP CT L6B SUB MGC OGC OPC ASCNT'.split()
GENES='SSTR4 SSTR2 SSTR1 SSTR3 SSTR5 AL049651.2 AL049651.1 THBD CD93 GAD1 VIP LAMP5 SST PVALB LHX6 GAD2 SLC17A7 SNAP25 GAPDH'.split()
class Remote(io.RawIOBase):
 def __init__(self,tag,root):
  assert tag in TRACKS or re.fullmatch(r'(LAMP5|VIP|PVALB|SST|SNCG|ITL23)_\d+',tag)
  self.url=URL+tag+'.bw';self.path=root/tag
  self.path.mkdir(exist_ok=True,parents=True)
  self.cache={};self._pos=0
  self.session=requests.Session()
  self.block=131072;self.total=None
  self._get(0)
 def _get(self,k):
  if k in self.cache:return self.cache[k]
  p=self.path/(str(k)+'.dat')
  meta=p.with_suffix('.idx')
  a=k*self.block
  if p.is_file()and meta.is_file():
   total,h=meta.read_text('ascii').split()
   total=int(total);v=p.read_bytes()
   assert hashlib.sha256(v).hexdigest()==h
  else:
   n=self.block if self.total is None else min(self.total-a,self.block)
   b=a+n-1
   for j in range(5):
    try:
     with self.session.get(self.url,headers={'Range':f'bytes={a}-{b}','Accept-Encoding':'identity'},stream=True,timeout=(8,28))as r:
      r.raise_for_status()
      assert r.status_code==206
      total=int(r.headers['Content-Range'].split('/')[-1]);assert r.headers['Content-Range']==f'bytes {a}-{b}/{total}'
      v=r.content;assert len(v)==n;break
    except (requests.RequestException,AssertionError):
     if j>=4:raise
     time.sleep(2**j)
   h=hashlib.sha256(v).hexdigest()
   tmp=p.with_suffix('.tmp');tmp.write_bytes(v);tmp.replace(p)
   meta.write_text(f'{total} {h}\n','ascii')
  assert self.total is None or total==self.total
  self.total=total;assert 0<len(v)==min(total-a,self.block)
  self.cache[k]=v
  return v
 def readable(self):return True
 def seekable(self):return True
 def tell(self):return self._pos
 def seek(self,offset,whence=0):
  new=offset+[0,self._pos,self.total][whence]
  if new<0:raise ValueError('Posición negativa')
  self._pos=new;return new
 def read(self,n=-1):
  if n<0:n=self.total-self._pos
  n=max(0,min(self.total-self._pos,n));assert n<64*1024**2
  out=[]
  while n>0:
   j,k=divmod(self._pos,self.block)
   w=self._get(j)[k:k+n];assert len(w)
   out.append(w);self._pos+=len(w);n-=len(w)
  return b''.join(out)
 def readinto(self,b):
  v=self.read(len(b));b[:len(v)]=v;return len(v)
 def close(self):
  self.session.close()
  super().close()
def refs(src):
 rows=[]
 with gzip.open(src/'gencode.v33.annotation.gtf.gz','rt',encoding='UTF8')as f:
  for line in f:
   if '\tgene\t' not in line:continue
   w=line.split('\t')
   m=re.search(r'gene_name "([^"]+)"',w[8])
   if not m or m[1]not in GENES or '_'in w[0]:continue
   rows.append((m[1],w[0],int(w[3]),int(w[4]),w[6]))
 rows+=[('SSTR4_Ensembl_consulta','chr20',23035312,23039237,'+'),('AL049651.2_secundario','chr20',23037301,23039236,'+')]
 z=pd.DataFrame(rows,columns=['gen','chr','desde','hasta','hebra'])
 assert z.gen.is_unique and not set(GENES)-set(z.gen)
 z['tss']=np.where(z.hebra.eq('+'),z.desde,z.hasta)
 return z.sort_values(['chr','tss'])
def summarize(item):
 tag,cache,ref=item;import pybigtools
 path=cache/(tag+'.npz')
 if path.exists():return
 f=Remote(tag,cache)
 try:
  h=pybigtools.open(f)
  assert h.chroms()['chr20']==64444167
  assert h.chroms()['chr17']==83257441
  parts=[]
  for row in ref.itertuples():
   start=row.tss-1-5000;end=start+10001
   y=h.values(row.chr,start,end,fillna=0.)
   assert y.shape==(10001,) and not np.isinf(y).any()
   parts.append(np.nan_to_num(y))
  h.close()
  tmp=path.with_suffix('.tmp.npz')
  np.savez_compressed(tmp,tag=tag,genes=ref.gen.to_numpy(str),tss=ref.tss.to_numpy(),m=np.array(parts),bytes=np.array([len(t)for t in f.cache.values()]).sum())
  tmp.replace(path)
  print(tag,len(f.cache),f.total,flush=True)
 finally:f.close()
def run(root,src,tags):
 cache=root/'catlas';cache.mkdir(exist_ok=True)
 ref=refs(src)
 with ThreadPoolExecutor(3) as ex:list(ex.map(summarize,[(tag,cache,ref)for tag in tags]))
if __name__=='__main__':
 from origenes import C,F
 dst=C/'r7_auditoria'
 sys.path.insert(0,str(dst/'py_lector'))
 run(dst,F,sys.argv[1:]or TRACKS)
