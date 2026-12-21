"""Valida la figura 4F desde el CSV solo con Python estándar."""
import argparse,csv,hashlib,itertools,math,statistics,urllib.request,io
from pathlib import Path
from collections import defaultdict
ROOT=Path(__file__).resolve().parent
def check(buf,source):
 assert len(buf)==int(source['bytes']) and hashlib.sha256(buf).hexdigest()==source['sha256']
 return buf
def original(src,entry,download):
 for path in [entry/src['fichero'],entry/src['fichero'].split('_',1)[1]]:
  if path.exists():return check(path.read_bytes(),src)
 assert download and src['origen'].startswith('https://datashare.ed.ac.uk/server/api/core/bitstreams/')
 with urllib.request.urlopen(src['origen'],timeout=90)as req:
  buf=check(req.read(int(src['bytes'])+1),src)
 entry.mkdir(exist_ok=True,parents=True)
 with (entry/src['fichero']).open('xb')as handle:handle.write(buf)
 return buf
def calc(buf,code):
 assert b'cor.test(To_Correlate$RO, To_Correlate$Fret_Positive,  method = "spearman")'in code
 groups=defaultdict(list);ro={}
 for x in csv.DictReader(io.StringIO(buf.decode('utf-8-sig'))):
  if x['treatment']!='CT1812':continue
  key=x['Case']
  f=x['Fret_Positive']
  if not f or f in {'NA','NaN'}:continue
  groups[key].append(float(f));val=float(x['RO'])
  if key in ro:assert ro[key]==val
  ro[key]=val
 a=sorted((ro[k],statistics.mean(v))for k,v in groups.items())
 assert len(a)==9 and len(set(y for x,y in a))==9 and len(set(x for x,y in a))==9
 for limit in [80,0]:
  xx,yy=zip(*[(x,y)for x,y in a if x>limit]);n=len(xx)
  r=statistics.correlation(xx,yy);s=statistics.correlation(xx,yy,method='ranked')
  rank=tuple(sorted(yy).index(y)for y in yy)
  d=sum((i-j)**2 for i,j in enumerate(rank))
  den=n*(n*n-1);v=den-6*d
  assert abs(v/den-s)<1.e-12
  perms=math.factorial(n);count=0
  for x in itertools.permutations(range(n)):
   dev=den-6*sum((i-j)**2 for i,j in enumerate(x))
   count+=(abs(dev)>=abs(v))
  if limit:
   assert n==5 and count==10 and abs(r+.9407833025)<1.e-7
   # Distribución nula de Pearson si 5 pares proceden de una normal bivariante sin correlación.
   p=2*(math.acos(abs(r))-abs(r)*math.sqrt(1-r*r))/math.pi
   assert abs(p-.017143696)<1.e-8
   print('n=5 Pearson',r,'p normal bivariante',p)
  else:assert count==113400
  print('n=',n,'Spearman',round(s,6),'p bilateral exacta',count,'/',perms,'=',round(count/perms,7))
if __name__=='__main__':
 p=argparse.ArgumentParser()
 p.add_argument('--entradas',type=Path,default=ROOT/'originales')
 p.add_argument('--descargar',action='store_true');w=p.parse_args()
 with (ROOT/'resultados'/'ct_fuentes.tsv').open(encoding='UTF8')as f:s={r['clave']:r for r in csv.DictReader(f,delimiter='\t')}
 calc(*(original(s[k],w.entradas,w.descargar)for k in ['raton','R_raton']))
