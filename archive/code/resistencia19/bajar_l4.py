from extra_l4 import *
def download():
 n,stamp=inspect();assert n==28722059495 and stamp=='Tue, 29 Oct 2024 17:27:15 GMT',(n,stamp)
 part=Path(str(dst)+'.part');block=16*1024**2
 tls=local()
 def get(i):
  if not hasattr(tls,'s'):tls.s=requests.Session()
  j=min(i+block,n)
  for attempt in range(10):
   try:
    with tls.s.get(url,headers={'Range':f'bytes={i}-{j-1}','Accept-Encoding':'identity','If-Unmodified-Since':stamp},timeout=(25,120),stream=True) as r:
     assert r.status_code==206 and r.headers['Last-Modified']==stamp and r.headers['Content-Range']==f'bytes {i}-{j-1}/{n}',(r.status_code,r.headers.get('Content-Range'))
     b=r.content
     assert len(b)==j-i
     return b
   except Exception as e:
    print('reintento',i,attempt,str(e)[:90]);time.sleep(min(35,1.8**attempt))
  raise ValueError(i)
 if not dst.exists():
  sha=hashlib.sha256();offset=0
  if part.exists():
   offset=(part.stat().st_size//block)*block
   with part.open('r+b') as f:
    f.truncate(offset)
    while b:=f.read(4*1024**2):sha.update(b)
  t0=time.time()
  with ThreadPoolExecutor(max_workers=4) as pool,part.open('ab') as out:
   waiting={i:pool.submit(get,i) for i in range(offset,min(offset+8*block,n),block)}
   for i in range(offset,n,block):
    b=waiting.pop(i).result()
    ix=i+8*block
    if ix<n:waiting[ix]=pool.submit(get,ix)
    assert out.tell()==i and out.write(b)==len(b)
    sha.update(b)
    if i//block%40==0:print(round((i+len(b))/1e9,3),'GB',round((i+len(b)-offset)/1e6/(time.time()-t0),1),'MB/s')
  assert part.stat().st_size==n
  part.replace(dst)
 else:
  assert dst.stat().st_size==n
  with dst.open('rb') as f:sha=hashlib.file_digest(f,'sha256')
 with h5py.File(dst,'r') as h:
  assert h['X'].attrs['shape'][0]==424528
  for k in h['layers']:
   g=h['layers'][k];print(k,g.attrs.get('shape'),g.attrs.get('encoding-type'),g['data'].dtype,g['data'][:6],g['indices'].shape)
  for key in ['Major_celltypes','author_annotation','Braak.stage','Donor','Assay','Disease.Group','Brain.Region','SORT']:
   x=pd.Series(readcol(h['obs'],key))
   print(key,x.nunique(),x.value_counts().head(12).to_dict() if key!='Donor' else '')
 save(pd.DataFrame([{'url':url,'bytes':n,'last_modified':stamp,'sha256':sha.hexdigest()}]),'sha_l4')
 print('OK',sha.hexdigest())
if __name__=='__main__':download()
