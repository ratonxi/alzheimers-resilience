"""Reproduce the public-data analysis. Does not publish raw records. Python 3.12, assertions required."""
from pathlib import Path
import os,sys
D=Path(__file__).parent.resolve()
os.environ.setdefault('REV_CACHE',str(D/'cache_local'))
os.environ['OPENBLAS_NUM_THREADS']='2'
os.environ['OMP_NUM_THREADS']='2'
if not __debug__:raise SystemExit('Ejecutar Python sin -O')
from d73_nwb import VERS,listed,cohort,root,F,R,C,digest,atomic
from d73_local import readlocal
import time,requests,csv,hashlib,subprocess,io,json,numpy as np
def download(url):
 for k in range(5):
  if k:time.sleep(min(2**k,12))
  try:
   with requests.get(url,timeout=(15,45),stream=True)as response:
    if response.status_code in (408,429,500,502,503,504):continue
    response.raise_for_status()
    assert response.url.startswith('https://') and int(response.headers.get('Content-Length',0))<1_000_000
    b=b''.join(response.iter_content(chunk_size=65536))
    assert 0<len(b)<1_000_000
    return json.loads(b),b
  except requests.RequestException:continue
 raise IOError('Sin acceso a '+url)
def index(connected):
 F.mkdir(exist_ok=True)
 for num,ver in VERS.items():
  for kind,tail in [('meta',''),('assets','assets/?page_size=100')]:
   dest=F/('d73_'+num+'_'+kind+'.json')
   if not dest.is_file():
    assert connected,'Falta índice de DANDI'
    v,b=download(root+'dandisets/'+num+'/versions/'+ver+'/'+tail)
    if kind=='meta':assert v['doi']=='10.48324/dandi.'+num+'/'+ver
    else:assert v['count']==len(v['results'])and v['next']is None
    atomic(dest,b)
def summary(traces=True):
 out=[]
 for n in VERS:
  z=listed(n);w=cohort(z);t=hashlib.sha256();v=hashlib.sha256()
  for i,q in enumerate(z):
   t.update(json.dumps([i,w[i],q['asset_id'],q['size'],q['blob']],separators=(',',':')).encode())
   if not traces:continue
   d=readlocal(n,i)
   for k,x in sorted(d.items()):
    x=np.ascontiguousarray(x)
    v.update(json.dumps([i,k,str(x.dtype),x.shape],separators=(',',':')).encode())
    v.update(x.tobytes(order='C'))
  a=dict(conjunto=n,version=VERS[n],archivos=len(z),bytes_NWB=sum(x['size']for x in z),agrupaciones=len(set(w)),indice_sha256=t.hexdigest())
  if traces:a.update(matrices_sha256=v.hexdigest())
  out.append({k:str(v)for k,v in a.items()})
 return out
def validate(traces):
 with (D/'R73_HUELLAS.tsv').open(encoding='UTF8')as f:ref=list(csv.DictReader(f,delimiter='\t'))
 tab=summary(traces)
 for a,b in zip(tab,ref,strict=True):
  assert all(a[k]==b[k]for k in a),('Cambió el contenido',a['conjunto'],list(k for k in a if b.get(k)!=a[k]))
 print('Verificados tres índices'+(' y matrices extraídas'if traces else ''),flush=True)
def stage(script,*args):
 print('Ejecutando',script,*args,flush=True)
 subprocess.run([sys.executable,'-u','-W','error',str(D/('d73_'+script+'.py')),*args],cwd=D,check=True)
def collect(offline=False):
 C.mkdir(parents=True,exist_ok=True);R.mkdir(exist_ok=True)
 index(not offline);validate(False)
 if not offline:
  stage('local','001187','000469')
  stage('otra')
 stage('local','+001187','+000469')
 stage('otra','--cotejar')
 validate(True)

STEPS='base historia sonda controles verificar_otra repeticion trenes rafagas rafagas_otra solapa cuenta dispersion'.split()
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
 for f in D.glob('R73_*.sha256'):
  assert f in paths and digest(f.with_suffix('.md').read_bytes())==f.read_text().strip(),f
 print('Huellas verificadas',len(paths),flush=True)
def compare(ref,new):
 # First use byte identity. Other platforms may differ slightly owing to BLAS and string formatting.
 rows=[];names=set()
 for f in sorted(ref.glob('d73_*.tsv')):
  target=new/f.name
  assert f.resolve()!=target.resolve() and target.is_file(),f.name
  same=f.read_bytes()==target.read_bytes()
  def parse(x):
   with x.open(encoding='UTF8',newline='')as f:return list(csv.reader(f,delimiter='\t'))
  a=parse(f);b=parse(target)
  assert len(a)==len(b) and a[0]==b[0] and len(a)>1
  assert not {'id','ses','per','who','trial','unit','spike_times','native_id','stimulus','area_unit'}&set(a[0])
  n=0
  for i,(u,v)in enumerate(zip(a[1:],b[1:],strict=True)):
   assert len(u)==len(a[0])==len(v)
   for j,(s,t)in enumerate(zip(u,v,strict=True)):
    if s!=t:
     assert s and t and a[0][j]not in ('datos','version')
     assert np.isclose(float(s),float(t),rtol=1.e-10,atol=1.e-11), (f.name,i,j)
     n+=1
  rows.append(dict(tabla=f.name,filas=len(a)-1,columnas=len(a[0]),celdas=(len(a)-1)*len(a[0]),identica=same,redondeos=n,sha256=digest(target.read_bytes())))
  names.add(f.name)
 assert len(names)==19 and names==set(f.name for f in new.glob('d73_*.tsv'))
 print('Tablas',len(rows),'Celdas',sum(x['celdas']for x in rows),'Idénticas byte a byte',sum(x['identica']for x in rows),flush=True)
 return rows
def write(rows,dest):
 with dest.open('w',encoding='utf8',newline='')as f:
  w=csv.DictWriter(f,fieldnames=rows[0].keys(),delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(rows)
def analyze():
 for n in STEPS:stage(n,*(["--repetir"]if n=="rafagas"else []))
 stage('pruebas')
 write(compare(D/'esperado',R),D/'comparacion_local.tsv')
def main():
 import argparse
 p=argparse.ArgumentParser(description='Reanálisis DANDI con datos públicos y resultados agregados.')
 p.add_argument('--accion',choices=['verificar','descargar','repetir','local','comparar'],default='verificar')
 m=p.parse_args().accion
 check_integrity()
 if m=='verificar':
  stage('pruebas','--archivo')
 elif m=='comparar':write(compare(D/'esperado',R),D/'comparacion_local.tsv')
 else:
  collect(m=='local')
  if m!='descargar':analyze()
if __name__=='__main__':main()
