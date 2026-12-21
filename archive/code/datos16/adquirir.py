from pathlib import Path
import csv,requests,json,gzip,hashlib,time,sys,threading,zipfile,concurrent.futures as cf
from urllib.parse import urljoin,unquote,urlsplit
from lxml import html
lock=threading.Lock()
def get(u):
 for n in range(3):
  try:
   r=requests.get(u,timeout=45);r.raise_for_status();return r
  except Exception:
   if n==2:raise
   time.sleep(2)
def fetch(pair):
 path,url,*extra=pair
 cap=250_000_000; p=Path(path);p.parent.mkdir(parents=True,exist_ok=True)
 err=''
 for n in range(3):
  try:
   if not p.exists():
    with requests.get(url,timeout=70,stream=True) as r:
     r.raise_for_status()
     if 'text/html' in r.headers.get('Content-Type',''):raise ValueError('HTML no datos')
     if int(r.headers.get('Content-Length',0))>cap:raise ValueError('supera límite')
     tmp=p.with_suffix(p.suffix+'.tmp')
     with tmp.open('wb') as out:
      for b in r.iter_content(1024*256):
       out.write(b)
       if out.tell()>cap:raise ValueError('supera límite')
    tmp.replace(p)
   assert p.stat().st_size>0
   if extra:
    assert p.stat().st_size==int(extra[0])
    with open(p,'rb') as f:assert hashlib.file_digest(f,'md5').hexdigest()==extra[1]
   if p.suffix=='.gz':
    with gzip.open(p) as f:
     while f.read(1048576):pass
   if p.suffix=='.xlsx':
    with zipfile.ZipFile(p) as z:assert z.testzip()==None
   with open(p,'rb') as f:sha=hashlib.file_digest(f,'sha256').hexdigest()
   with lock:
    with open(Path(path.split('/')[0])/'origen.tsv','a',encoding='utf8',newline='') as f:csv.writer(f,delimiter='\t').writerow([p.as_posix(),p.stat().st_size,sha,url])
   return p
  except Exception as e:
   err=repr(e)
   if 'límite' in err:break
   time.sleep(2)
 print('ERROR',path,err[:110],flush=True)
def lote(pairs,n=4):
 pairs=list(dict.fromkeys(tuple(a) for a in pairs))
 with cf.ThreadPoolExecutor(n) as pool:
  ok=[p for p in pool.map(fetch,pairs) if p]
 print('descargas',len(ok),'de',len(pairs),sum(p.stat().st_size for p in ok),'bytes',flush=True)
if __name__=='__main__':
 pairs=[('mount/GSE84422_97.gz','https://ftp.ncbi.nlm.nih.gov/geo/series/GSE84nnn/GSE84422/matrix/GSE84422-GPL97_series_matrix.txt.gz'),('mount/GPL97.annot.gz','https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPLnnn/GPL97/annot/GPL97.annot.gz'),('genetica/manifiesto.csv','https://st1.niagads.org/portal/download-public/NG00156.v1/fm'),('genetica/ficheros.json','https://st1.niagads.org/portal/v1/fileset_public/NG00156')]
 lote(pairs)
 man={a['file_name']:a for a in csv.DictReader(open('genetica/manifiesto.csv'))}
 pairs=[]
 for a in json.load(open('genetica/ficheros.json'))['data']:
  name=a['file_name'];m=man[name]
  if m['consent']=='NONE':
   pairs.append(('genetica/'+ name, 'https://st1.niagads.org/portal/v1/download-public/NG00156/fileset/'+str(a['file_ID']),m['file_size_bytes'],m['md5']))
 lote(pairs)
