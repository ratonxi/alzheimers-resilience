from pathlib import Path
import numpy as np,pandas as pd,sys,io,os,argparse,time,urllib.request,hashlib
ROOT=Path(__file__).resolve().parent
def checkhash():
 files=(ROOT/'SHA256.txt').read_text(encoding='UTF8').splitlines()
 for line in files:
  h,n=line.split('  ',1)
  if hashlib.sha256((ROOT/n).read_bytes()).hexdigest()!=h:raise RuntimeError('El archivo no coincide '+n)
 print('Huellas correctas',len(files),flush=True)
def args0():
 if not __debug__:raise SystemExit('Ejecute el programa sin -O.')
 a=argparse.ArgumentParser()
 a.add_argument('--entradas',type=Path,default=ROOT/'originales')
 a.add_argument('--descargar',action='store_true')
 a.add_argument('--salidas',type=Path,default=ROOT/'recalculo')
 opt=a.parse_args()
 checkhash()
 src=opt.entradas.resolve()
 out=opt.salidas.resolve()
 if out in [ROOT,ROOT/'resultados',src]:raise ValueError('Utilice otra carpeta de salida.')
 out.mkdir(parents=True,exist_ok=True)
 src.mkdir(parents=True,exist_ok=True)
 rows=pd.read_csv(ROOT/'entradas.tsv',sep='\t',keep_default_na=False)
 for r in rows.itertuples():
  dest=src/r.fichero
  if not dest.exists()and opt.descargar:
   for attempt in range(3):
    try:
     with urllib.request.urlopen(r.origen,timeout=60)as conn:data=conn.read(r.bytes+1)
     if len(data)!=r.bytes or hashlib.sha256(data).hexdigest()!=r.sha256:raise ValueError('Versión diferente en '+r.fichero)
     with dest.open('xb')as handle:handle.write(data)
     break
    except OSError:
     if attempt==2:raise
     time.sleep(2.)
  if not dest.is_file():raise FileNotFoundError('Se requiere '+str(dest)+' o --descargar.')
  assert dest.stat().st_size==r.bytes and hashlib.sha256(dest.read_bytes()).hexdigest()==r.sha256,r.fichero
 print('Originales verificados',len(rows),flush=True)
 return src,out
def finish(out,pattern='*.tsv',num=None):
 names=sorted((ROOT/'resultados').glob(pattern))
 if num is not None:assert len(names)==num
 total=0
 for n in names:
  t=pd.read_csv(n,sep='\t',low_memory=False)
  q=pd.read_csv(out/n.name,sep='\t',low_memory=False)
  try:pd.testing.assert_frame_equal(q,t,check_dtype=False,check_exact=False,atol=2e-9,rtol=3e-7)
  except AssertionError:
   print('Discrepancia en',n.name);raise
  total+=t.size
 print('Tablas coincidentes',len(names),'celdas',total,flush=True)
