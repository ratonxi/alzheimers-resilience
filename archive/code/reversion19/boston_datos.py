from depositos import *
import gzip,shutil,struct
ZB='13222113'
BOSTON=C/'boston'
BOSTON.mkdir(exist_ok=True)
def get():
 records=zen(ZB)
 name,n,url,md5=next(p for p in records if p[0].endswith('h5ad.gz'))
 path=BOSTON/name
 progress=BOSTON/(name+'.descarga')
 compressed=hashlib.md5();sha=hashlib.sha256()
 if not path.exists():
  pos=progress.stat().st_size if progress.exists() else 0
  with progress.open('ab') as out,requests.Session() as s:
   tries=0
   while pos<n:
    end=min(n-1,pos+128*1024**2-1)
    try:
     with s.get(url,stream=True,headers={'Range':f'bytes={pos}-{end}','Accept-Encoding':'identity'},timeout=(25,120)) as r:
      r.raise_for_status()
      if r.status_code!=206 or r.headers.get('Content-Range')!=f'bytes {pos}-{end}/{n}':raise IOError('Revisar rango '+str(r.status_code)+' '+str(r.headers.get('Content-Range')))
      for b in r.iter_content(2**20):
       assert pos+len(b)<=end+1
       out.write(b);pos+=len(b)
      out.flush();assert pos==end+1
     print('descarga',round(pos/n*100,2),pos,n,flush=True);tries=0
    except Exception as e:
     tries+=1
     print(str(e)[:165],tries,flush=True)
     if tries>=6:raise
     time.sleep(2**tries)
  assert progress.stat().st_size==n
  if digest(progress,'md5')!=md5:raise ValueError('fallo md5')
  progress.replace(path)
 assert path.stat().st_size==n
 with path.open('rb') as f:
  for b in iter(lambda:f.read(2**22),b''):compressed.update(b);sha.update(b)
 assert compressed.hexdigest()==md5
 save_rows(path.with_name(name+'.origen.tsv'),[['fichero','bytes','sha256','origen','md5'],[name,n,sha.hexdigest(),url,md5]])
 print('md5 y sha256 comprobados',sha.hexdigest(),flush=True)
 h=path.with_suffix('')
 if not h.exists():
  tmp=h.with_name(h.name+'.tmp');sh=hashlib.sha256()
  with tmp.open('wb') as out,gzip.open(path,'rb') as f:
   while True:
    piece=f.read(4*1024**2)
    if not piece:break
    if not out.tell():assert piece[:8]==b'\x89HDF\r\n\x1a\n'
    if out.tell()>125_000_000_000 or shutil.disk_usage(BOSTON).free<60_000_000_000:raise RuntimeError('limite')
    sh.update(piece);out.write(piece)
  tmp.replace(h)
  save_rows(h.with_name(h.name+'.origen.tsv'),[['fichero','bytes','sha256','origen'],[h.name,h.stat().st_size,sh.hexdigest(),name]])
 print('preparado',h.stat().st_size,flush=True)
 return h
def basic():
 pick(ZB,'Table_S1')
if __name__=='__main__':basic();get()
