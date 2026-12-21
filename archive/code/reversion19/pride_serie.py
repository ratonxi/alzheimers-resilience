from pride_lector import *
import zipfile,io,zlib
class DataRange(io.RawIOBase):
 """Read the ZIP index and selected tables only. Standard HTTP Range."""
 def __init__(self,url):
  self.url=url;self.pos=0;self.block=b'';self.start=0;self.requests=0;self.transferred=0
  self.http=requests.Session()
  with self.http.get(url,headers={'Accept-Encoding':'identity','Range':'bytes=0-63'},timeout=(26,55),stream=True) as resp:
   resp.raise_for_status()
   assert resp.status_code==206
   self.size=int(resp.headers['Content-Range'].split('/')[-1]);self.bytes0=resp.content
 def readable(self):return True
 def seekable(self):return True
 def tell(self):return self.pos
 def seek(self,offset,whence=0):
  if whence==0:a=offset
  elif whence==1:a=self.pos+offset
  elif whence==2:a=self.size+offset
  else:raise ValueError()
  if a<0:raise ValueError()
  self.pos=a;return a
 def fetch(self,start,end):
  assert 0<=start<end<=self.size and end-start<=32*2**20
  for i in range(4):
   try:
    with self.http.get(self.url,headers={'Accept-Encoding':'identity','Range':f'bytes={start}-{end-1}'},timeout=(20,90),stream=True) as res:
     res.raise_for_status();assert res.status_code==206
     assert res.headers['Content-Range']==f'bytes {start}-{end-1}/{self.size}',res.headers.get('Content-Range')
     b=res.content
     if len(b)!=end-start:raise IOError('Short response')
     self.requests+=1;self.transferred+=len(b)
     return b
   except (requests.RequestException,IOError):
    if i==3:raise
    time.sleep(2**i)
 def read(self,n=-1):
  if n==-1 or n is None:n=self.size-self.pos
  target=min(self.size,self.pos+n)
  if target<=self.pos:return b''
  assert target-self.pos<=128*2**20
  parts=[]
  while self.pos<target:
   if not self.start<=self.pos<self.start+len(self.block):
    start=self.pos
    if start>self.size-262144:start=max(0,self.size-262144)
    end=min(self.size,max(target,start+65536),start+16*2**20)
    self.block=self.fetch(start,end)
    self.start=start
   piece=self.block[self.pos-self.start:target-self.start]
   assert len(piece)
   parts.append(piece)
   self.pos+=len(piece)
  return b''.join(parts)
 def close(self):
  self.http.close();super().close()
archives={'040224':'Search-PD_multiconsensus.zip','052958':'FragPipe_output.zip','072140':'Results.zip','038322':'PROTEIN_GROUP.zip'}
def remote(a):
 fn=archives[a]
 for attempt in range(4):
  try:return DataRange(files(a)[fn])
  except requests.RequestException:
   if attempt==3:raise
   time.sleep(2**attempt)
def dest(a):return C/('pride_'+a+'_miembros.tsv')
def inventory(a):
 with remote(a) as h,zipfile.ZipFile(h) as z:
  rs=[['archivo','bruto','comprimido','crc32','offset','url']]
  for f in z.infolist():
   if not f.is_dir():rs.append([f.filename,f.file_size,f.compress_size,format(f.CRC,'08x'),f.header_offset,h.url])
  save_rows(dest(a),rs)
  print(a,h.size,len(rs)-1,h.transferred,[q[0][-62:] for q in rs[1:6]],flush=True)
def extract(a,pat,max_unzip=400_000_000):
 out=[]
 with remote(a) as h,zipfile.ZipFile(h) as z:
  for i,j in enumerate(z.infolist()):
   if j.is_dir() or not re.search(pat,j.filename,re.I):continue
   rel='pride_'+a+'_'+str(i)+'_'+re.sub('[^0-9A-Za-z._-]','_',j.filename.split('/')[-1])[-65:]
   p=C/rel
   assert j.file_size<=max_unzip,j.file_size
   log=p.with_name(p.name+'.miembro.tsv')
   if p.exists() and log.exists():
    assert digest(p)==log.read_text(encoding='UTF8').splitlines()[1].split('\t')[2]
   else:
    tmp=p.with_name(p.name+'.parcial')
    with z.open(j) as t,tmp.open('wb') as v:
     while s:=t.read(8*2**20):v.write(s)
    assert tmp.stat().st_size==j.file_size
    tmp.replace(p)
    save_rows(log,[['fichero','bytes','sha256','origen','miembro','crc32'],[rel,j.file_size,digest(p),h.url,j.filename,format(j.CRC,'08x')]])
   print(a,i,p.name,p.stat().st_size,flush=True)
   out.append(p)
 return out
if __name__=='__main__':
 with cf.ThreadPoolExecutor(3) as pool:list(pool.map(inventory,archives))
