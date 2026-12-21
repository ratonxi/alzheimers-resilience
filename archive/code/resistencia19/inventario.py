"""Huellas locales de la entrega y de las cachés. No envía datos ni genera una tarea programada."""
import sys,csv,hashlib,zipfile,os
from pathlib import Path
from collections import Counter
D=Path(__file__).resolve().parent
C=Path(os.environ.get("ESTUDIO_CACHE","data/resistencia_20261219"))
OTHER=C.parent/'resiliencia_20261216'/'regiones'
OUT=D.parents[1]/'outputs'
ROOTS={'entrega':OUT,'estudio':D,'cache':C,'matriz_previa':OTHER}
DATA=D/'manifiesto_datos.tsv'
MAN=D/'manifiesto.tsv'
def digest(path):
 h=hashlib.sha256()
 with path.open('rb') as f:
  for block in iter(lambda:f.read(8*1024*1024),b''):h.update(block)
 return h.hexdigest()
def read(p):
 with p.open('r',encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f,delimiter='\t'))
def save(path,rows):
 tmp=path.with_suffix('.tmp')
 with tmp.open('w',encoding='utf8',newline='') as f:
  w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(['origen','ruta','bytes','sha256','modificado_ns']);w.writerows(rows)
 tmp.replace(path)
def checksum(label,p,check=None):
 dt0=p.stat();h=digest(p);dt1=p.stat()
 assert dt0.st_size==dt1.st_size and dt0.st_mtime_ns==dt1.st_mtime_ns,p.name
 if check:assert h==check,p.name
 return [label,p.relative_to(ROOTS[label]).as_posix(),dt1.st_size,h,dt1.st_mtime_ns]
def caches():
 rows=[]
 checks={}
 for file in sorted((D/'res').glob('sha_*.tsv')):
  for t in read(file):
   if 'objeto' in t:checks[t['objeto']]=t['sha256']
 assert len(checks)==8
 for name,h in checks.items():
  p=C/name
  rows.append(checksum('cache',p,h))
  print('Huella de origen comprobada',name,flush=True)
 f=OTHER/'SEAAD_MTG_RNAseq_final-nuclei.2026-06-22.h5ad'
 rows.append(checksum('matriz_previa',f));print('Huella de matriz previa',f.name,flush=True)
 for p in sorted(C.iterdir()):
  if p.is_file() and p.name not in checks and p.suffix in {'.parquet','.npz','.npy','.list','.json','.ind','.val'}:
   rows.append(checksum('cache',p))
 for p in sorted((D/'literatura').iterdir()):
  if p.is_file() and p.suffix.lower() in {'.xlsx','.xml','.tsv','.csv','.gz','.txt','.pdf','.xls'}:
   rows.append(checksum('estudio',p))
 save(DATA,rows)
 print('Archivos registrados',len(rows),'bytes',sum(t[2] for t in rows),flush=True)
def finalize():
 from portatil import PAGES,page
 rows=[checksum('entrega',OUT/page(x)) for x,_,_ in PAGES]
 path=OUT/'Tablas_resistencia_20261219.zip';rows.append(checksum('entrega',path))
 with zipfile.ZipFile(path) as z:
  lines=csv.DictReader(z.read('INVENTARIO.tsv').decode('utf8').splitlines(),delimiter='\t')
  for t in lines:
   name=t['ruta']
   if t['clase']=='sintesis':label,p='entrega',OUT/Path(name).name
   elif t['clase']=='pesos':label,p='cache',C/Path(name).name
   elif t['clase'] in {'informe','inicio'}:continue
   elif (D/name).is_file():label,p='estudio',D/name
   elif (C/'exportar_20261219'/Path(name).name).is_file():label,p='cache',C/'exportar_20261219'/Path(name).name
   else:raise FileNotFoundError(name)
   rows.append(checksum(label,p,t['sha256']))
 for p in sorted(D.glob('verif_*.log')):rows.append(checksum('estudio',p))
 for p in sorted((D/'fuentes_aux').iterdir()):
  if p.is_file() and p.suffix in {'.pdf','.xlsx','.tsv'}:rows.append(checksum('estudio',p))
 rows.append(checksum('estudio',DATA))
 for t in read(DATA):
  p=ROOTS[t['origen']]/t['ruta'];u=p.stat()
  assert u.st_mtime_ns==int(t['modificado_ns']) and u.st_size==int(t['bytes']),p.name
 assert len(set((a,b) for a,b,*_ in rows))==len(rows)
 save(MAN,rows)
 print('Inventario final',Counter(t[0] for t in rows),'huella de la entrega',digest(path),flush=True)
def check(path):
 for t in read(path):
  base=ROOTS[t['origen']].resolve()
  p=(base/t['ruta']).resolve();assert p.is_relative_to(base)
  assert p.stat().st_size==int(t['bytes']) and digest(p)==t['sha256'],p.name
 print(path.name,len(read(path)),'huellas correctas')
if __name__=='__main__':
 assert __debug__
 if '--fuentes' in sys.argv:caches()
 elif '--verificar' in sys.argv:check(MAN)
 elif '--verificar-fuentes' in sys.argv:check(DATA)
 else:finalize()
