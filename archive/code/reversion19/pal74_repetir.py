"""Reproduce the public-data analysis. Does not publish raw records. Python 3.12, assertions required."""
from pathlib import Path
import os,sys
D=Path(__file__).parent.resolve()
os.environ.setdefault('REV_CACHE',str(D/'cache_local'))
os.environ['OPENBLAS_NUM_THREADS']='2'
os.environ['OMP_NUM_THREADS']='2'
if not __debug__:raise SystemExit('Ejecutar Python sin -O')
from pal74_fuentes import *
import subprocess,numpy as np
def stage(script,*args):
 print('Ejecutando',script,*args,flush=True)
 subprocess.run([sys.executable,'-u','-W','error',str(D/('pal74_'+script+'.py')),*args],cwd=D,check=True)
def source(offline=False):
 if offline:
  for key in VERS:
   assert (C/(key+'.json')).is_file()
   for q in index(key):assert file(q).is_file()
 stage('fuentes')
 expected=D/'esperado'/'pal74_fuentes.tsv'
 assert (R/expected.name).read_bytes()==expected.read_bytes(),'Cambio de versión o de fuente. Revisar antes de continuar.'
STEPS='orden evaluar doble historia duplicada cambio errores'.split()
def check_integrity():
 f=D/'SHA256SUMS.txt'
 assert f.is_file()
 paths=set()
 for line in f.read_text(encoding='UTF8').splitlines():
  value,filename=line.split('  ',1)
  path=(D/filename).resolve()
  assert path.is_relative_to(D)and path.is_file()and path not in paths
  assert digest(path.read_bytes())==value,filename
  paths.add(path)
 assert len(paths)>35
 for f in D.glob('PAL74_*.sha256'):
  assert f in paths and digest(f.with_suffix('.md').read_bytes())==f.read_text().strip(),f
 print('Huellas verificadas',len(paths),flush=True)
def compare(ref,new):
 # First use byte identity. Other platforms may differ slightly owing to BLAS and string formatting.
 rows=[];names=set()
 for f in sorted(ref.glob('pal74_*.tsv')):
  target=new/f.name
  assert f.resolve()!=target.resolve() and target.is_file(),f.name
  same=f.read_bytes()==target.read_bytes()
  def parse(x):
   with x.open(encoding='UTF8',newline='')as f:return list(csv.reader(f,delimiter='\t'))
  a=parse(f);b=parse(target)
  assert len(a)==len(b) and a[0]==b[0] and len(a)>1
  assert not {'id','ses','per','who','trial','unit','spike_times','native_id','stimulus','area_unit','persona','sesion','pista','voz_literal','meta','vieja','respuesta_literal'}&set(a[0])
  n=0
  for i,(u,v)in enumerate(zip(a[1:],b[1:],strict=True)):
   assert len(u)==len(a[0])==len(v)
   for j,(s,t)in enumerate(zip(u,v,strict=True)):
    if s!=t:
     assert s and t and a[0][j]not in ('coleccion','version','sha256','orden','clase')
     assert np.isclose(float(s),float(t),rtol=1.e-10,atol=1.e-11), (f.name,i,j)
     n+=1
  rows.append(dict(tabla=f.name,filas=len(a)-1,columnas=len(a[0]),celdas=(len(a)-1)*len(a[0]),identica=same,redondeos=n,sha256=digest(target.read_bytes())))
  names.add(f.name)
 assert len(names)==26 and names==set(f.name for f in new.glob('pal74_*.tsv'))
 print('Tablas',len(rows),'Celdas',sum(x['celdas']for x in rows),'Idénticas byte a byte',sum(x['identica']for x in rows),flush=True)
 return rows
def write(rows,dest):
 with dest.open('w',encoding='utf8',newline='')as f:
  w=csv.DictWriter(f,fieldnames=rows[0].keys(),delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(rows)
def analyze():
 for n in STEPS:stage(n)
 stage('pruebas')
 write(compare(D/'esperado',R),D/'comparacion_local.tsv')
def main():
 import argparse
 p=argparse.ArgumentParser(description='Reanálisis PAL1 y PAL2 con datos públicos y resultados agregados.')
 p.add_argument('--accion',choices=['verificar','descargar','repetir','local','comparar'],default='verificar')
 m=p.parse_args().accion
 check_integrity()
 if m=='verificar':
  stage('pruebas','--archivo')
 elif m=='comparar':write(compare(D/'esperado',R),D/'comparacion_local.tsv')
 else:
  source(m=='local')
  if m!='descargar':analyze()
if __name__=='__main__':main()
