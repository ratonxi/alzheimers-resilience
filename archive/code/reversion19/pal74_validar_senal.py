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
 assert len(names)==68 and names==set(f.name for f in new.glob('pal74_*.tsv'))
 print('Tablas',len(rows),'Celdas',sum(x['celdas']for x in rows),'Idénticas byte a byte',sum(x['identica']for x in rows),flush=True)
 return rows
def write(rows,dest):
 with dest.open('w',encoding='utf8',newline='')as f:
  w=csv.DictWriter(f,fieldnames=rows[0].keys(),delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(rows)
ADDED='actividad entre segunda fiabilidad ajustar responder eje_control anadido contexto diagonal traspaso'.split()
def offline(folder):
 import pandas as pd
 def table(k):
  q=pd.read_csv(folder/('pal74_'+k+'.tsv'),sep='\t',low_memory=False)
  assert len(q)>0
  return q
 def shape(k,n,m):assert table(k).shape==(n,m)
 assert len(list(folder.glob('pal74_*.tsv')))==68
 for k in ('anadido_cuatro','seis','eje_seis','contexto_seis','diagonal_seis','traspaso_seis','ocho_controles'):
  t=table(k);n=4 if 'cuatro'in k else 8 if 'ocho'in k else 6
  assert len(t)==n
  p=t.p_inversion.to_numpy();ix=np.argsort(p)
  assert ((p>=0)&(p<=1)).all()
  ref=np.minimum(1,np.maximum.accumulate(p[ix]*np.arange(n,0,-1)))
  assert np.allclose(t['holm'+str(n)].to_numpy()[ix],ref,rtol=1.e-10,atol=1.e-12)
 c=table('senales').set_index('seleccion')
 assert c.loc['unica','personas']==65 and c.loc['unica','contrastes']==18090 and c.loc['todo','bytes']==87796977810
 d=table('doble_edf').iloc[0]
 assert d.distinto_sha_edf and d.digital_completo and d.digitos_cotejados==655480000
 assert np.all([d[v+'_total']==d[v+'_iguales']for v in ('volt','bands','ok','rms','flags')])
 s=table('segundo_calculo')
 assert s.comparaciones.sum()==83531 and s.error_max.max()<1.e-12
 v=table('eje_verificacion')
 a=table('eje_seis')
 q=a.merge(v,on=['fase','clase'],validate='one_to_one')
 assert len(q)==6 and np.allclose(q.media,q.acierto)and np.array_equal(q.pares_x,q.incluidos)
 assert v.diferencias_signo.sum()==0 and v.pares.sum()==8953 and v.diferencia_max.max()<1.e-11
 p=table('diagonal_seis')
 for z in ('nivel','cambio'):
  y=table('contexto_seis').query("medida==@z").iloc[0]
  q=p[(p.escala==z)&(p.medida!='mitades')]
  assert len(q)==2 and np.isclose(q.media.sum(),y.media)and q.n.eq(y.n).all()
 w=table('traspaso_pesos')
 assert np.array_equal(w.entra,w.personas>=10)
 assert table('traspaso_soporte').personas.eq(29).all()
 if (D/'PAL74_REPETICION_TOTAL.tsv').is_file():
  rows=csv.DictReader((D/'PAL74_REPETICION_TOTAL.tsv').read_text(encoding='UTF8').splitlines(),delimiter='\t')
  rows=list(rows)
  assert len(rows)==68
  for r in rows:
   assert r['sha256']==digest((D/'esperado'/r['tabla']).read_bytes())
 print('Comprobadas seis familias, coincidencias, sumas y controles.',flush=True)
def math0():
 from pal74_anadido import logistic,splitpairs
 from pal74_diagonal import calc
 rng=np.random.default_rng(746837)
 for n in (10,31,137):
  m=rng.normal(size=(n,6));h=rng.normal(size=m.shape)
  r={w['medida']:w['r']for w in calc(m,h)}
  norm=np.linalg.norm(m.sum(1))*np.linalg.norm(h.sum(1))
  assert np.isclose(r['misma'],np.sum(m*h)/norm)
  alt=sum(m[:,i]@h[:,j]for i in range(6)for j in range(6)if i!=j)/norm
  assert np.isclose(r['resto'],alt)
  y=np.arange(n)%2
  for c in (.1,1.,10.):
   b=logistic(m,y,c);op=logistic(m,1-y,c)
   assert np.allclose(b,-op,atol=1.e-5)
   g=np.column_stack([np.ones(n),m]);pr=1/(1+np.exp(-g@b))
   assert np.linalg.norm(g.T@(pr-y)+np.r_[0,b[1:]/c])<5.e-4
 q=dict(L=2,idx=np.tile(np.arange(6),2),di=np.zeros(12))
 y=np.r_[np.array([2,0,2,0,2,0]),np.array([0,2,0,2,0,2])]
 a,b=splitpairs(q,np.ones(12,bool),y,'igual')
 assert len(a)==6 and np.all(abs(b-a)==6)
 c,d=splitpairs(q,np.ones(12,bool),y,'interna')
 assert len(c)==0
 print('Control sintético de posiciones, diagonal y regresión superado.',flush=True)
def calculate():
 source()
 for n in STEPS:stage(n)
 stage('pruebas')
 for n in ('electrodos','cabecera','ventanas'):
  stage(n)
  k={'electrodos':'electrodos','cabecera':'cabeceras','ventanas':'seleccion'}[n]
  f='pal74_'+k+'.tsv'
  assert (R/f).read_bytes()==(D/'esperado'/f).read_bytes(),f
 for n in ('potencia','matrices','reloj_senal'):stage(n)
 stage('reloj_senal','--doble')
 for n in ADDED:stage(n)
def main():
 import argparse
 p=argparse.ArgumentParser(description='Señal y conducta PAL1. Repetir implica unos 91 GB de descarga sin caché.')
 p.add_argument('--accion',choices=['verificar','repetir','comparar'],default='verificar')
 m=p.parse_args().accion
 check_integrity()
 if m=='verificar':
  stage('pruebas','--archivo')
  stage('matrices')
  offline(D/'esperado');math0()
 else:
  if m=='repetir':calculate()
  result=compare(D/'esperado',R)
  offline(R)
  write(result,D/'comparacion_senal.tsv')
if __name__=='__main__':main()
