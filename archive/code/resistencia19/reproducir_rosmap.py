"""Reproduce los cuatro modelos principales directamente desde XLSX. Python estándar, sin datos de otros proyectos."""
from pathlib import Path
from xml.etree import ElementTree as ET
from math import sqrt,log,fsum,isclose,isfinite
from statistics import stdev
import argparse, csv, hashlib, zipfile, re
from urllib.request import urlopen
if not __debug__:raise SystemExit('Ejecutar Python sin -O')
D=Path(__file__).parent.resolve()
ref=D/'res'
TARGETS={'Inh.1','Inh.5','Inh.6','Inh.7'}
URL='https://static-content.springer.com/esm/art%3A10.1038%2Fs41586-024-07871-6/MediaObjects/'
HASH={3:'f667c02bf136822b1a0f2d2a4f93767541eeed4acadfb06546ba2fd4f8664521',5:'1e714ee38fb28c3137395dfba2f4c36aa7536679272754fea35d3834ea4cbf42'}
def book(folder,k,online):
 name='41586_2024_7871_MOESM'+str(k)+'_ESM.xlsx';p=folder/name
 if not p.exists() and online:
  with urlopen(URL+name,timeout=100) as f:data=f.read(16000000)
  assert hashlib.sha256(data).hexdigest()==HASH[k]
  p.parent.mkdir(parents=True,exist_ok=True)
  with p.open('xb') as f:f.write(data)
 if not p.is_file():raise SystemExit('Falta '+name+'. Para obtener las dos hojas públicas, usar --descargar.')
 assert hashlib.sha256(p.read_bytes()).hexdigest()==HASH[k],name
 return p
def sheet(p,n):
 with zipfile.ZipFile(p) as z:
  shared=[''.join(t.itertext()) for t in ET.fromstring(z.read('xl/sharedStrings.xml'))]
  with z.open('xl/worksheets/sheet%d.xml'%n) as inp:
   cols={}
   for event,e in ET.iterparse(inp,events=('end',)):
    if e.tag.rsplit('}',1)[-1]!='row':continue
    values={}
    for c in e:
     v=c.findtext('{*}v')
     if v is None or v=='':continue
     k=re.sub('[0-9]+','',c.get('r',''))
     values[k]=shared[int(v)] if c.get('t')=='s' else v
    if not cols:
     cols=values
    elif values:yield {cols[k]:v for k,v in values.items() if k in cols}
    e.clear()
def dot(x,y):return fsum(a*b for a,b in zip(x,y))
def subtract(u,q):
 a=dot(u,q);return [x-a*y for x,y in zip(u,q)]
def residual(v,Q):
 for _ in range(2):
  for q in Q:v=subtract(v,q)
 return v
def norm(x):return sqrt(dot(x,x))
def normalize(x):
 a=norm(x);assert a>1.e-10
 return [i/a for i in x]
def regress(data,k):
 n=len(data);cols=list(zip(*data))
 y,x=cols[:2]
 basis=[[1./sqrt(n)]*n]
 for col in cols[2:2+k]:basis.append(normalize(residual(col,basis)))
 u=residual(y,basis);v=residual(x,basis)
 r=dot(v,u)/(norm(v)*norm(u))
 b=dot(v,u)/dot(v,v)
 w=normalize(v)
 e=subtract(u,w)
 def outside(err,Q):return [j/(1-dot(q,q)) for j,q in zip(err,zip(*Q))]
 e0=outside(u,basis);ee=outside(e,[*basis,w])
 se=norm([a*z for a,z in zip(v,ee)])/dot(v,v)
 return {'n':n,'r':r,'beta':b*stdev(x),'se':se*stdev(x),'rmse0':norm(e0)/sqrt(n),'rmse':norm(ee)/sqrt(n),'mejora':100*(1-norm(ee)/norm(e0)),'fav':sum(abs(g)<abs(h) for g,h in zip(ee,e0))}
def run(folder,online=False):
 p=book(folder,3,online);q=book(folder,5,online)
 g={};h={}
 for row in sheet(q,3):
  i=row['individualID'];assert i not in g
  g[i]={s:float(row[s]) for s in TARGETS}
 for row in sheet(q,4):
  if row['set']!='validation' or row['subpopulation'] not in TARGETS:continue
  i=row['individualID'];k=row['subpopulation']
  assert k not in h.setdefault(i,{})
  h[i][k]=float(row['prev_mean'])
 assert len(g)==437 and len(h)==673 and not set(g)&set(h)
 assert all(set(w)==TARGETS for m in [g,h] for w in m.values())
 with (ref/'rosmap_modelos.tsv').open(encoding='utf-8-sig',newline='') as f:
  expected={(t['fuente'],t['modelo']):t for t in csv.DictReader(f,delimiter='\t')}
 nchecks=0
 for name,rows,j in [('nucleos',g,2),('inferida',h,3)]:
  seen=set();valid=[]
  for t in sheet(p,j):
   i=t['individualID']
   if i not in rows:continue
   assert i not in seen;seen.add(i)
   try:z=[float(t[k]) for k in ('cogng_demog_slope','age_death','msex','sqrt.amyloid','sqrt.tangles')]
   except (ValueError,KeyError):continue
   if all(isfinite(a) for a in z):valid.append([z[0],log(fsum(rows[i].values())),*z[1:]])
  assert seen==set(rows)
  for t,k in [('demografia',2),('lesiones',4)]:
   results=regress(valid,k)
   for col,a in results.items():
    b=float(expected[name,t][col])
    assert isclose(a,b,abs_tol=1.e-8,rel_tol=1.e-8),(name,t,col,a,b)
    nchecks+=1
   print(name,t,'n',results['n'],'r',round(results['r'],5),'cambio del error en %',round(results['mejora'],4))
 print('Reproducidos',nchecks,'valores mediante ortogonalización, con lectura directa de las hojas originales.')
if __name__=='__main__':
 p=argparse.ArgumentParser(description=__doc__)
 p.add_argument('--carpeta',type=Path,default=D/'literatura')
 p.add_argument('--descargar',action='store_true',help='Obtener solo las dos hojas públicas de Nature si faltan')
 a=p.parse_args()
 run(a.carpeta,a.descargar)
