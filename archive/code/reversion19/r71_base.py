"""Obtención reproducible del fichero oficial sqlite de ChEMBL 37.
Datos de licencia CC BY-SA 3.0. No se extrae ni ejecuta código de terceros."""
import concurrent.futures as cf,hashlib,time,tarfile,sqlite3,sys,shutil,requests,json
from pathlib import Path
ROOT='https://ftp.ebi.ac.uk/pub/databases/chembl/ChEMBLdb/releases/chembl_37/'
NAME='chembl_37_sqlite.tar.gz'
SHA='33c203740555f96067710cdfc1c3c55d890660e5908ec5cbf5817492c290d281'
SIZE=5764252857
CHUNK=32*1024*1024
def digest(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for a in iter(lambda:f.read(2*1024**2),b''):h.update(a)
 return h.hexdigest()
def get(folder):
 folder.mkdir(exist_ok=True,parents=True)
 dest=folder/NAME
 if dest.exists():
  if dest.stat().st_size!=SIZE or digest(dest)!=SHA:raise ValueError('Archivo diferente al esperado')
  return dest
 if shutil.disk_usage(folder).free<54*1024**3:raise IOError('Espacio insuficiente para la base temporal')
 tmp=folder/(NAME+'.descarga')
 if not tmp.exists():
  with tmp.open('xb') as f:f.truncate(SIZE)
 if tmp.stat().st_size!=SIZE:raise ValueError('Longitud inesperada')
 manifest=folder/'partes.json'
 known=json.loads(manifest.read_text())if manifest.exists()else {}
 def step(start):
  end=min(SIZE-1,start+CHUNK-1);sz=end-start+1
  if str(start)in known:
   with tmp.open('rb')as f:
    f.seek(start)
    if hashlib.sha256(f.read(sz)).hexdigest()==known[str(start)]:return start,None,known[str(start)]
  for i in range(7):
   try:
    with requests.get(ROOT+NAME,headers={'Range':f'bytes={start}-{end}','Accept-Encoding':'identity'},stream=True,timeout=(30,160)) as r:
     r.raise_for_status()
     if r.status_code!=206 or r.headers.get('Content-Range')!=f'bytes {start}-{end}/{SIZE}':raise IOError('Rango insuficiente')
     data=r.content
     if len(data)!=sz:raise IOError('Cantidad incompleta')
     return start,data,hashlib.sha256(data).hexdigest()
   except (requests.RequestException,IOError):
    if i==6:raise
    time.sleep(2**i)
 starts=list(range(0,SIZE,CHUNK))
 with cf.ThreadPoolExecutor(max_workers=3)as pool,tmp.open('r+b')as f:
  for ix in range(0,len(starts),6):
   for j,data,sha in pool.map(step,starts[ix:ix+6]):
    if data is not None:
     f.seek(j);f.write(data);f.flush()
     known[str(j)]=sha
     temp=manifest.with_suffix('.partial')
     temp.write_text(json.dumps(known),encoding='utf-8');temp.replace(manifest)
   print('Bloques',len(known),'/',len(starts),flush=True)
 if len(known)!=len(starts)or digest(tmp)!=SHA:raise ValueError('SHA-256 diferente a la publicada')
 tmp.replace(dest)
 return dest
def connect(p):
 c=sqlite3.connect(p.resolve().as_uri()+'?mode=ro&immutable=1',uri=True)
 c.execute('PRAGMA trusted_schema=OFF')
 c.execute('PRAGMA query_only=ON')
 return c
def extract(folder,src):
 dest=folder/'chembl_37.db'
 if not dest.exists():
  found=False
  with tarfile.open(src,'r|gz',bufsize=2**20)as t:
   for item in t:
    if item.isfile()and Path(item.name).name=='chembl_37.db':
     assert not found and item.size<47*1024**3 and item.size<shutil.disk_usage(folder).free-1024**3
     print(item.name,item.size,flush=True)
     tmp=dest.with_suffix('.partial')
     with t.extractfile(item)as fin,tmp.open('wb')as out:
      shutil.copyfileobj(fin,out,1024**2)
     if tmp.stat().st_size!=item.size:raise IOError('SQLite incompleto')
     found=True
  if not found: raise ValueError('SQLite no encontrado')
  tmp.replace(dest)
 c=connect(dest)
 try:
  n=c.execute('SELECT count(*) FROM activities').fetchone()[0]
  assert n==24527044
  print('Actividades',n,flush=True)
 finally:c.close()
 d={'db':dest.name,'bytes':dest.stat().st_size,'sha256':digest(dest),'url':ROOT+NAME,'archive_sha256':SHA}
 (folder/'fuente.json').write_text(json.dumps(d,indent=2),encoding='utf-8')
 print(d,flush=True)
 return dest
if __name__=='__main__':
 folder=Path(sys.argv[1])
 extract(folder,get(folder))
