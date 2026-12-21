from vf_msf_raw import *
import requests,concurrent.futures as cf,time
def segmented(src,root,ids):
 from origenes import digest,save_rows
 h=names(src)
 folder=root/'raw'
 folder.mkdir(exist_ok=True,parents=True)
 for i in ids:
  k=f'21323-{i:03d}.raw';target=folder/k
  if target.exists():
   assert digest(target,'sha1')==h[k]
   print(k,'ok',flush=True);continue
  url=ROOT+k
  def get(a,b,total=None):
   for j in range(5):
    try:
     with requests.get(url,headers={'Range':f'bytes={a}-{b}','Accept-Encoding':'identity'},stream=True,timeout=(15,45))as r:
      r.raise_for_status()
      if r.status_code!=206:raise ValueError(r.status_code)
      m,n=map(int,r.headers['Content-Range'].split('-')[-1].split('/'))
      assert r.headers['Content-Range']==f'bytes {a}-{b}/{n}'and (total is None or total==n)and n<900_000_000
      chunk=r.content
      if len(chunk)!=b-a+1:raise IOError('Lectura incompleta')
      return n,chunk
    except (requests.RequestException,IOError):
     if j>=2 and b-a>=262144:
      mid=(a+b)//2
      size,v1=get(a,mid,total)
      _,v2=get(mid+1,b,size)
      return size,v1+v2
     if j>=4:raise
     time.sleep(2**j)
  step=4*1024**2
  total,first=get(0,step-1)
  tmp=target.with_suffix('.descargando')
  def download(a):return get(a,min(total,a+step)-1,total)[1]
  with cf.ThreadPoolExecutor(4)as ex,tmp.open('wb')as f:
   f.write(first)
   for b in ex.map(download,range(len(first),total,step)):f.write(b)
  assert tmp.stat().st_size==total and digest(tmp,'sha1')==h[k]
  if target.exists():
   assert digest(target,'sha1')==h[k]and digest(target)==digest(tmp)
   tmp.unlink()
  else:
   tmp.replace(target)
   save_rows(folder/(k+'.origen.tsv'),[['fichero','bytes','sha256','origen'],[k,total,digest(target),url]])
  print(k,total,'verificado',flush=True)
if __name__=='__main__':
 from origenes import C,F
 segmented(F,C/'msf_21323',map(int,sys.argv[1:]))
