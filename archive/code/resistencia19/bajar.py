from recursos import *
from concurrent.futures import ThreadPoolExecutor,as_completed
from threading import local
tls=local()
chunk=8*2**20
def download(code):
 row=M[code];n=int(row['bytes']);etag=row['etag']
 dst=DATA/files[code];tmp=Path(str(dst)+'.part');log=Path(str(tmp)+'.list')
 block=4*chunk; ranges=list(range(0,n,block))
 if not dst.exists():
  if not tmp.exists() or not log.exists():
   with open(tmp,'wb') as f:f.truncate(n)
   log.write_text(etag+'\n')
  seen=log.read_text().splitlines();assert seen[0]==etag and tmp.stat().st_size==n
  done={int(x) for x in seen[1:] if x.isdigit()}
  pending=[i for i in ranges if i not in done]
  def one(i):
   if not hasattr(tls,'s'):tls.s=requests.Session()
   end=min(i+block,n)-1
   for trial in range(10):
    try:
     with tls.s.get(row['url'],headers={'Range':f'bytes={i}-{end}','If-Match':f'"{etag}"','Accept-Encoding':'identity'},stream=True,timeout=(25,120)) as r:
      assert r.status_code==206 and r.headers['ETag'].strip('"')==etag and r.headers['Content-Range']==f'bytes {i}-{end}/{n}',(r.status_code,r.headers)
      with open(tmp,'r+b',buffering=0) as f:
       f.seek(i)
       for b in r.iter_content(2**20):assert f.write(b)==len(b)
       assert f.tell()==end+1
     return i
    except Exception as e:
     print('retry',code,i,trial,repr(e)[:180],flush=True);time.sleep(min(35,1.8**trial))
   raise ValueError(i)
  t=time.monotonic();total=0
  with ThreadPoolExecutor(max_workers=6) as pool, open(log,'a',buffering=1) as manifest:
   for j,f in enumerate(as_completed([pool.submit(one,i) for i in pending]),1):
    i=f.result();print(i,file=manifest);total+=min(n-i,block)
    if j in (1,5,len(pending)) or j%20==0:print(code,len(done)+j,len(ranges),round(total/1e6/(time.monotonic()-t),1),'MB/s',flush=True)
 path=dst if dst.exists() else tmp
 sha=hashlib.sha256();parts=[]
 with open(path,'rb') as f:
  while b:=f.read(chunk):
   sha.update(b);parts.append(hashlib.md5(b).digest())
 test=hashlib.md5(b''.join(parts)).hexdigest()+'-'+str(len(parts))
 assert path.stat().st_size==n and etag==test,(n,test,etag)
 if path!=dst:path.replace(dst)
 (R/('sha_'+code+'.tsv')).write_text('objeto\tbytes\tetag_verificado\tsha256\turl\n'+f'{files[code]}\t{n}\t{test}\t{sha.hexdigest()}\t{row["url"]}\n',encoding='utf-8')
 print('OK',code,n,test,flush=True)
if __name__=='__main__':
 for code in sys.argv[1:]:download(code)
