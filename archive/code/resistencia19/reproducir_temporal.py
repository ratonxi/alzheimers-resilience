"""Reproducir las dos comparaciones principales de temporal en el atlas de Mathys 2024. Python 3.10+ sin paquetes."""
from pathlib import Path
from urllib.request import urlopen
from collections import defaultdict,Counter
import argparse,csv,hashlib,itertools,math
from math import fsum,log,sqrt
if not __debug__:raise SystemExit('Ejecutar Python sin -O')
D=Path(__file__).parent.resolve()
TARGET={'Inh L3-5 SST MAFB','Inh L6 SST NPY','Inh FBN2 EPB41L4A','Inh ENOX2 SPHKAP'}
def rows(p):
 with p.open(encoding='utf-8-sig',newline='') as f:yield from csv.DictReader(f,delimiter='\t')
def table(n):return list(rows(D/'res'/(n+'.tsv')))
def get(folder,name,online):
 t=next(r for r in table('mathys_fuentes') if r['archivo']==name)
 p=folder/name
 if not p.exists() and online:
  assert t['url'].startswith(('https://cells.ucsc.edu/ad-multi-region/','https://personal.broadinstitute.org/cboix/multiregion/supplement/'))
  with urlopen(t['url'],timeout=150) as resp:raw=resp.read(int(t['bytes'])+1)
  assert hashlib.sha256(raw).hexdigest()==t['sha256']
  folder.mkdir(exist_ok=True,parents=True)
  with p.open('xb') as f:f.write(raw)
 if not p.exists():raise FileNotFoundError('Falta '+name+'. Usar --descargar para obtener las copias públicas del artículo.')
 assert hashlib.sha256(p.read_bytes()).hexdigest()==t['sha256']
 return p
def near(x,y):
 assert math.isclose(x,float(y),abs_tol=1.e-8,rel_tol=1.e-8),(x,y)
def dot(a,b):return fsum(u*v for u,v in zip(a,b))
def resid(x,qs):
 r=list(x)
 for q in qs:
  v=dot(r,q)
  r=[a-v*b for a,b in zip(r,q)]
 return r
def fit(d,y):
 Q=[]
 for x in [[1.]*len(d)]+[[r[k] for r in d] for k in ['edad','sexo','horas']]:
  e=resid(x,Q);l=sqrt(dot(e,e))
  Q.append([a/l for a in e])
 u=resid([r['g'] for r in d],Q);v=resid([r[y] for r in d],Q)
 beta=dot(u,v)/dot(u,u)
 pc=dot(u,v)/sqrt(dot(u,u)*dot(v,v))
 return dict(coef=beta,r=pc,cambio=100*math.expm1(beta))
def perm(records,keys,y):
 blocks=defaultdict(list)
 for r in records:blocks[tuple(r[k] for k in keys)].append(r)
 stats=[];orig=0.;den=0.;count=0
 for b in blocks.values():
  n=len(b);m=sum(r['g'] for r in b)
  if m==0 or m==n:continue
  count+=n
  den+=m*(1.-m/n)
  av=fsum(r[y] for r in b)/n
  orig+=fsum(r[y]-av for r in b if r['g'])
  stats.append([fsum(r[y]-av for r in ix) for ix in itertools.combinations(b,m)])
 allvals=list(map(fsum,itertools.product(*stats)))
 prob=sum(abs(v)>=abs(orig)-1.e-10 for v in allvals)/len(allvals)
 return dict(n=count,asignaciones=len(allvals),p=prob,coef=orig/den,cambio=100*math.expm1(orig/den))
def run(folder,online):
 tags=list(rows(get(folder,'Mathys_T1.tsv',online)))
 assert len(tags)==283
 keys={(a['subject'],a['region']) for a in tags}
 pos={a['subject']:a for a in tags if a['pathAD']=='AD' and a['region']=='MT'}
 assert len(keys)==283 and len(pos)==26
 neurons=Counter();hits=Counter();seen=set();n=0
 for r in rows(get(folder,'Mathys_UCSC.tsv',online)):
  n+=1
  t=(r['Individual'],r['Region']);seen.add(t)
  if r['Major_Cell_Type']=='Inh':
   neurons[t]+=1
   if r['Sub_Cell_Type'] in TARGET:hits[t]+=1
 assert seen==keys and n==1353074 and sum(neurons.values())==159838
 def lf(d,k):return log((hits[d,k]+.5)/(neurons[d,k]+1.))
 bands=['(75,80]','(80,85]','(85,90]','90+']
 data=[dict(MT=lf(d,'MT'),MT_PFC=lf(d,'MT')-lf(d,'PFC'),horas=float(t['pmi']),sexo=int(t['msex']),edad=bands.index(t['age_death']),g=int(t['clinicalDiag']=='no dementia')) for d,t in pos.items()]
 nchecks=0
 for target in ['MT','MT_PFC']:
  ref=next(r for r in table('mathys_clinica') if r['principal']=='1' and r['contraste']==target)
  values=fit(data,target)
  for k,v in values.items():near(v,ref[k]);nchecks+=1
  print(target,'n',len(data),'diferencia relativa en %',round(values['cambio'],5))
  for strata in [['edad'],['edad','sexo']]:
   ref=next(r for r in table('mathys_exacta') if r['bloques']=='_'.join(strata) and r['contraste']==target)
   vals=perm(data,strata,target)
   for k,v in vals.items():near(v,ref[k]);nchecks+=1
   print('  ',strata,vals['asignaciones'],'permutaciones, p bilateral',round(vals['p'],6))
 print('Reproducidos',nchecks,'valores a partir de dos tablas públicas. Las claves solo se utilizan dentro del mismo estudio.')
if __name__=='__main__':
 p=argparse.ArgumentParser(description=__doc__)
 p.add_argument('--carpeta',type=Path,default=D/'fuentes_aux')
 p.add_argument('--descargar',action='store_true',help='Obtener solo las dos tablas públicas si faltan')
 a=p.parse_args()
 run(a.carpeta,a.descargar)
