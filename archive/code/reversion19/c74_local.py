"""Download only curated public NWB containers, never external movies. Check size and DANDI multipart digest before opening."""
from c74_index import *
import shutil
def path(i):
 d=listed()[i]
 return C/'nwb'/(str(i).zfill(3)+'_'+d['asset_id']+'.nwb')
def check(p):
 sh=hashlib.sha256();parts=[];alt=hashlib.md5()
 with p.open('rb') as f:
  while True:
   t=f.read(64*1024**2)
   if not t:break
   sh.update(t);parts.append(hashlib.md5(t).digest())
   if len(parts)==1:alt.update(t)
 etag=hashlib.md5(b''.join(parts)).hexdigest()+'-'+str(len(parts))
 return sh.hexdigest(),etag,alt.hexdigest() if len(parts)==1 else None
def one(i,download=True):
 d=listed()[i];n=d['size']
 p=path(i);p.parent.mkdir(parents=True,exist_ok=True)
 s=p.with_suffix('.json')
 if p.is_file()and s.is_file():
  h=json.loads(s.read_bytes())
  assert p.stat().st_size==h['bytes']==d['size'] and d['asset_id']==h['asset']
  return h
 if not download:raise OSError(p)
 assert not p.exists()and not s.exists()
 tmp=p.with_suffix('.partial')
 for j in range(5):
  try:
   with requests.get(nwb.api(d),headers={'Accept-Encoding':'identity'},timeout=(12,84),stream=True)as z:
    z.raise_for_status()
    assert z.status_code==200 and z.url.startswith('https://')
    etag=z.headers.get('ETag','').strip('"')
    assert re.fullmatch('[a-f0-9]{32}(-[0-9]+)?',etag)
    assert int(z.headers.get('Content-Length',n))==n
    received=0
    with tmp.open('wb')as f:
     for block in z.iter_content(chunk_size=1024**2):
      received+=len(block);assert received<=n
      f.write(block)
   if tmp.stat().st_size!=n:raise requests.RequestException('tamaño')
   h,dm,ds=check(tmp)
   assert etag in (dm,ds),(etag,dm,ds)
   info=dict(asset=d['asset_id'],bytes=n,sha256=h,etag=etag,position=i)
   tmp.replace(p)
   atomic(s,json.dumps(info,sort_keys=True).encode())
   return info
  except requests.RequestException:
   if j==4:raise IOError('Download incomplete at NWB number '+str(i))from None
   time.sleep(2**j)
def getall(which,n=3):
 C.mkdir(exist_ok=True,parents=True)
 need=sum(listed()[i]['size']for i in which if not path(i).exists())
 assert shutil.disk_usage(C).free>need+2_000_000_000
 print('NWB',len(which),'pendientes bytes',need,flush=True)
 with cf.ThreadPoolExecutor(n)as pool:
  tasks={pool.submit(one,i):i for i in which}
  for j,job in enumerate(cf.as_completed(tasks),1):
   try:job.result()
   except Exception as e:
    print('Problema',tasks[job],type(e).__name__,str(e)[:165]if isinstance(e,AssertionError)else '',flush=True)
    if j<=6:
     for v in tasks:v.cancel()
     raise
   if j%20==0:print(j,'de',len(which),flush=True)
 assert all(one(i,False)for i in which)
 print('Completos',len(which),flush=True)
if __name__=='__main__':getall(list(range(len(listed())))if len(sys.argv)==1 else [int(v)for v in sys.argv[1:]])
