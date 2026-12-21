"""Descarga reanudable de los dos objetos finales. Rangos HTTP fijados por ETag. Nunca altera objetos remotos."""
import time, csv, hashlib, requests, threading, shutil, concurrent.futures as cf
from pathlib import Path
from collections import deque
dest=Path('data/resiliencia_20261216/regiones')
MB=1024**2
part=8*MB
step=4*part
local=threading.local()
def tramo(u,i,size,tag):
 last=min(size,i+step)-1
 for n in range(7):
  try:
   if not hasattr(local,'s'):local.s=requests.Session()
   with local.s.get(u,headers={'Range':f'bytes={i}-{last}','If-Match':'"'+tag+'"'},stream=True,timeout=(14,90)) as r:
    if r.status_code!=206: raise OSError('HTTP '+str(r.status_code))
    assert r.headers.get('Content-Range')==f'bytes {i}-{last}/{size}' and r.headers['ETag'].strip('"')==tag
    data=r.content
    assert len(data)==last-i+1
    return i,data
  except Exception as e:
   print('reintento',i,str(e)[:90],flush=True)
   if n==6:raise
   time.sleep(2+n*2)
def fichero(a):
 name,size,_,tag,_,url=a
 size=int(size)
 p=dest/name.split('/')[-1]
 tmp=p.with_suffix('.h5ad.part')
 if not p.exists():
  pos=(tmp.stat().st_size//step)*step if tmp.exists() else 0
  start=time.time()
  assert shutil.disk_usage(dest).free>size-pos+40_000_000_000
  with tmp.open('r+b' if tmp.exists() else 'wb') as f, cf.ThreadPoolExecutor(9) as ex:
   f.seek(pos);f.truncate()
   pending=deque()
   def dump():
    offset,b=pending.popleft().result()
    assert f.tell()==offset
    f.write(b)
    if f.tell()%(512*MB)==0 or f.tell()==size: print(p.name[:9],round(f.tell()/1e9,2),'GB de',round(size/1e9,2),round((f.tell()-pos)/(time.time()-start)/1e6,1),'MB/s',flush=True)
   for i in range(pos,size,step):
    pending.append(ex.submit(tramo,url,i,size,tag))
    if len(pending)>=15:dump()
   while pending: dump()
 q=p if p.exists() else tmp
 assert q.stat().st_size==size
 md=hashlib.md5();sha=hashlib.sha256()
 with q.open('rb') as f:
  assert f.read(8)==b'\x89HDF\r\n\x1a\n';f.seek(0)
  while b:=f.read(part):
   sha.update(b);md.update(hashlib.md5(b).digest())
 assert tag==md.hexdigest()+'-'+str((size+part-1)//part)
 if q!=p:q.rename(p)
 with open('sea/regiones.tsv','a',encoding='utf8',newline='') as f:csv.writer(f,delimiter='\t').writerow([p.as_posix(),size,sha.hexdigest(),tag,url])
 print('OK',name,flush=True)
if __name__=='__main__':
 dest.mkdir(exist_ok=True,parents=True)
 rows=[r for r in csv.reader(open('sea/sea-ad-single-cell-profiling.tsv',encoding='utf-8-sig'),delimiter='\t') if r[0] in [x+'/RNAseq/SEAAD_'+x+'_RNAseq_final-nuclei.2026-06-22.h5ad' for x in ['HIP','MTG']]]
 assert len(rows)==2
 with open('sea/regiones.tsv','w',encoding='utf8') as f:f.write('ruta\tbytes\tsha256\tetag_s3\torigen\n')
 for a in rows:fichero(a)
