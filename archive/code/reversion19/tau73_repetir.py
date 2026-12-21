"""Independent workspace for regeneration of the aggregate results. No source code from the internet is executed."""
from pathlib import Path
import math,csv,hashlib,sys,shutil,tempfile,os,argparse,time,subprocess
from concurrent.futures import ThreadPoolExecutor
ROOT=Path(__file__).parent.resolve()
SCRIPTS='curvas mixto independiente ratones primero efectos meftah umbral enumeracion elli solapa elli_funcion escala colas bloques frecuencia cronologia estados pendiente capas permutar compatibilidad'.split()
CODE=['tau73_'+i+'.py'for i in SCRIPTS]+['datos_prism.py','tau73_repetir.py']
META=['tau73_xls_origen.tsv','tau73_indice_15044305.tsv','tau73_indice_15044381.tsv']
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def safe(link,root):
 p=(root/link).resolve()
 if not p.is_relative_to(root):raise ValueError(link)
 return p
def verify():
 assert __debug__,'Use Python sin -O'
 with (ROOT/'SHA256SUMS.txt').open(encoding='UTF8') as f:
  for line in f:
   s,rel=line.rstrip().split('  ',1)
   if sha(safe(rel,ROOT))!=s:raise RuntimeError('Archivo distinto '+rel)
 print('Integridad local correcta',flush=True)
def sources():
 import requests
 from datos_prism import get
 from tau73_umbral import verify as meftah
 folder=ROOT/'fuentes';folder.mkdir(exist_ok=True)
 with (ROOT/'res'/META[0]).open(encoding='utf8')as f:items=list(csv.DictReader(f,delimiter='\t'))
 assert len(items)==38
 def fetch(x):
  p=safe(x['archivo'],folder);url=x['url']
  assert p.suffix=='.xls'and url.startswith('https://zenodo.org/api/records/15044305/files/')
  if not p.exists():
   for j in range(5):
    try:
     with requests.get(url,timeout=(12,50))as resp:
      resp.raise_for_status()
      b=resp.content
      if len(b)!=int(x['bytes'])or hashlib.sha256(b).hexdigest()!=x['sha256']:raise ValueError(p.name)
      p.write_bytes(b);break
    except requests.RequestException:
     if j>=4:raise
     time.sleep(2**j+1)
  assert sha(p)==x['sha256']and p.stat().st_size==int(x['bytes']) and hashlib.md5(p.read_bytes()).hexdigest()==x['md5']
 with ThreadPoolExecutor(3) as pool:list(pool.map(fetch,items))
 print('Harris, 38 Excel comprobados',flush=True)
 for f in ('1','2','6','7','S2','S7'):
  for j in range(4):
   try:get(folder,f,download=True);break
   except OSError:
    if j==3:raise
    time.sleep(2**j+1)
 print('Ellingford, seis Prism comprobados',flush=True)
 meftah()
 print('Meftah, dos Excel comprobados',flush=True)
def run(work,existing=None):
 assert work!=ROOT and not work.exists(),work
 work.mkdir(parents=True)
 for t in ['fuentes','res','logs']:(work/t).mkdir()
 for name in CODE:shutil.copyfile(ROOT/name,work/name)
 for name in META:shutil.copyfile(ROOT/'res'/name,work/'res'/name)
 if existing:
  with (ROOT/'res'/META[0]).open(encoding='utf8')as f:items=list(csv.DictReader(f,delimiter='\t'))
  others=['18623500__Figure_'+t+'.prism'for t in ('1','2','6','7','S2','S7')]+['tau73_dpy4jt7d7v.xlsx','PMC13195132__42003_2026_9918_MOESM3_ESM.xlsx']
  for name in [x['archivo']for x in items]+others:
   if (existing/name).exists():shutil.copyfile(existing/name,work/'fuentes'/name)
 def invoke(part,args):
  o=work/'logs'/(part+'.txt')
  environ=dict(os.environ,OPENBLAS_NUM_THREADS='2',OMP_NUM_THREADS='2',PYTHONUTF8='1',MKL_NUM_THREADS='2')
  with o.open('wb')as f:
   code=subprocess.run([sys.executable,'-u','-W','error']+args,cwd=work,env=environ,stdout=f,stderr=subprocess.STDOUT,
          creationflags=getattr(subprocess,'CREATE_NO_WINDOW',0)).returncode
  if code:
   print(o.read_text(encoding='UTF8',errors='replace')[-860:],flush=True)
   raise RuntimeError(part)
  print('Completado',part,flush=True)
 invoke('fuentes',['-c','import tau73_repetir as q; q.sources()'])
 for s in SCRIPTS:invoke(s,['tau73_'+s+'.py'])
 return compare(ROOT/'res',work/'res',work/'reproduccion.tsv')
def compare(ref,calc,save):
 def names(p):return sorted(k.name for k in p.glob('tau73_*.tsv')if k.name not in META)
 if names(ref)!=names(calc):raise ValueError(sorted(set(names(ref))^set(names(calc))))
 info=[]
 for name in names(ref):
  def data(p):
   with p.open(encoding='utf-8-sig',newline='')as f:return list(csv.reader(f,delimiter='\t'))
  a,b=data(ref/name),data(calc/name)
  if not a or a[0]!=b[0]or len(a)!=len(b):raise ValueError(name)
  width=len(a[0]);e=0.;f=0
  for i,(p,q)in enumerate(zip(a[1:],b[1:],strict=True)):
   if len(p)!=len(q)or len(q)!=width:raise ValueError(name)
   for j,(r,s)in enumerate(zip(p,q,strict=True)):
    if r==s:continue
    u,v=float(r),float(s)
    if not math.isclose(u,v,abs_tol=1.e-9,rel_tol=1.e-7):raise ValueError((name,i,j,r,s))
    e=max(e,abs(u-v));f+=1
  info.append(dict(tabla=name,filas=len(a)-1,columnas=width,celdas=(len(a)-1)*width,diferencias_textuales=f,max_abs=e,
                   mismos_bytes=sha(ref/name)==sha(calc/name),sha_repetido=sha(calc/name)))
 with save.open('w',newline='',encoding='UTF8')as w:
  z=csv.DictWriter(w,fieldnames=info[0].keys(),delimiter='\t',lineterminator='\n');z.writeheader();z.writerows(info)
 print('Comprobadas',len(info),'tablas y',sum(a['celdas']for a in info),'celdas. Tablas idénticas byte a byte',sum(a['mismos_bytes']for a in info),flush=True)
 return info
if __name__=='__main__':
 parser=argparse.ArgumentParser()
 parser.add_argument('--salida',type=Path);parser.add_argument('--fuentes',type=Path)
 opt=parser.parse_args();verify()
 if opt.salida:run(opt.salida.resolve(),opt.fuentes)
