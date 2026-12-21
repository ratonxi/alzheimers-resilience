"""Lectura independiente con la biblioteca estándar. No usa Calamine, pandas, NumPy ni el código de cálculo anterior."""
import statistics as s,itertools as it,math,sys,re,hashlib,zipfile,random,csv,urllib.request as url,xml.etree.ElementTree as ET
from pathlib import Path
from functools import lru_cache
D=Path(__file__).parent.resolve()
F=D/'fuentes';R=D/('replica' if (D/'tablas').exists() else 'res')
F.mkdir(exist_ok=True);R.mkdir(exist_ok=True)
def write(x,n):
 with (R/(n+'.tsv')).open('w',encoding='utf8',newline='') as f:
  w=csv.DictWriter(f,fieldnames=x[0],delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(x)
def check(download=False):
 for line in csv.DictReader((D/'pv_origen.tsv').open(encoding='utf-8-sig'),delimiter='\t'):
  p=F/line['fichero']
  assert p.resolve().parent==F and line['origen'].startswith(('https://pmc-oa-opendata.s3.amazonaws.com/PMC12222018.1/','https://ftp.ncbi.nlm.nih.gov/geo/series/GSE223nnn/GSE223038/suppl/'))
  if download and not p.exists():
   with url.urlopen(line['origen'],timeout=70) as src:data=src.read(int(line['bytes'])+1)
   assert hashlib.sha256(data).hexdigest()==line['sha256']
   p.write_bytes(data)
  assert hashlib.sha256(p.read_bytes()).hexdigest()==line['sha256']
def sheet(num,z):
 name=F/f'PMC12222018__41586_2025_8933_MOESM{num}_ESM.xlsx'
 with zipfile.ZipFile(name) as w:
  def tree(n):return ET.fromstring(w.read('xl/'+n))
  ss=[''.join(t.text or '' for t in j.iterfind('.//{*}t')) for j in tree('sharedStrings.xml').findall('{*}si')]
  key=[x for x in tree('workbook.xml').findall('.//{*}sheet') if x.attrib['name']==z][0]
  uid=next(t for k,t in key.attrib.items() if k.endswith('}id'))
  file=next(u.attrib['Target'] for u in tree('_rels/workbook.xml.rels') if u.get('Id')==uid).removeprefix('/xl/')
  out=[]
  for row in tree(file).findall('.//{*}row'):
   r={}
   for t in row.findall('{*}c'):
    a=t.find('{*}v')
    if a is None or a.text is None:continue
    ix=re.match(r'[A-Z]+',t.get('r'))[0]
    v=ss[int(a.text)] if t.get('t')=='s' else float(a.text)
    if v!='':r[ix]=v
   if r:out.append(r)
  return out
STUDIES={'Aumento':(3,'1e','1g',5,8),'Disminucion':(9,'ED2h','ED2j',7,7),'Control':(8,'ED1e','ED1g',3,3),'VGF':(16,'ED9i','ED9k',4,4)}
def vals(label,i):
 n,e,g,k,l=STUDIES[label]
 def raw(q):
  out={}
  table=sheet(n,q)
  label=next(z for z in table if 'Frequency' in z.values())
  file,freq=[sorted(col for col,v in label.items() if v==key)[i]for key in ('File','Frequency')]
  for r in table:
   if type(r.get(freq))!=float:continue
   day=re.search(r'20\d\d_\d\d_\d\d',r[file])[0]
   out.setdefault(day,[]).append(math.log(r[freq]))
  return out
 a,b=raw(e),raw(g)
 assert {j:len(d) for j,d in a.items()}=={j:len(d) for j,d in b.items()}
 return [(a[m],b[m])for m in sorted(a)],(k,l)[i]
def dot(x,y):return math.fsum(a*b for a,b in zip(x,y))
@lru_cache(None)
def parts(n,k=1):
 return ([(n,)] if k<=n else [])+[(m,)+p for m in range(k,n//2+1) for p in parts(n-m,m)]
def local(e,i,cross=False):
 n=len(e);r=[]
 for p in parts(n):
  w=sorted([1./m for m in p for _ in range(m)])
  a,b=sorted(e),sorted(i);z=sorted(x-y for x,y in zip(e,i))
  lo=dot(w,a[::-1])-dot(w,b);hi=dot(w,a)-dot(w,b[::-1])
  m1=dot(w,z[::-1]);m2=dot(w,z)
  assert lo<=m1+1.e-10 and m2<=hi+1.e-10
  if cross:
   u=[dot(w,h) for h in it.permutations(e)]
   v=[dot(w,h) for h in it.permutations(i)]
   f=[dot(w,h) for h in it.permutations(z)]
   assert abs(lo-min(u)+max(v))<1.e-10 and abs(hi-max(u)+min(v))<1.e-10
   assert abs(m1-min(f))<1.e-10 and abs(m2-max(f))<1.e-10
  r.append([len(p),lo,hi,m1,m2])
 return r
def bounds(a,k):
 q=[local(v,u,True) for v,u in a]
 b=[tuple(sum(x) for x in zip(*z))for z in it.product(*q)if sum(y[0] for y in z)==k]
 assert b
 return [f(t)/k for f,t in zip([min,max,min,max],list(zip(*b))[1:])]+[len(b)]
def calc(x):
 out=[]
 for label in STUDIES:
  val=[]
  for j in [0,1]:
   a,k=vals(label,j)
   dd=[s.mean(v)-s.mean(u)for v,u in a]
   m=bounds(a,k)
   for i in [0,2]:
    if len(a)==k:assert abs(m[i]-s.mean(dd))<1.e-10 and abs(m[i+1]-s.mean(dd))<1.e-10
   val.append(m+[s.mean(dd),min((sum(dd)-v)/(len(dd)-1)for v in dd),max((sum(dd)-v)/(len(dd)-1)for v in dd)])
  ctrl,test=val
  def pct(y):return 100*math.expm1(y)
  out.append(dict(serie=label,mismos_tamanos_min=pct(test[0]-ctrl[1]),mismos_tamanos_max=pct(test[1]-ctrl[0]),
  misma_fila_min=pct(test[2]-ctrl[3]),misma_fila_max=pct(test[3]-ctrl[2]),configuraciones=ctrl[4]*test[4],
  media_fechas=pct(test[5]-ctrl[5]),fecha_omitida_min=pct(min(test[6]-ctrl[5],test[5]-ctrl[7])),
  fecha_omitida_max=pct(max(test[7]-ctrl[5],test[5]-ctrl[6]))))
 for r in out:
  print(r['serie'],[round(v,5)for k,v in r.items()if k!='serie'])
 write(out,'r6_pv_parejas')
 def audit():
  for r in out:
   a=next(j for j in csv.DictReader(x.open(encoding='utf8'),delimiter='\t')if j['serie']==r['serie']and j['modo']=='fecha'and j['medida']=='log_frecuencias')
   for k in ['min','max']:assert abs(r['misma_fila_'+k]-float(a['pct_'+k]))<1.e-6
 if x.exists():audit()
def main():
 check('--download'in sys.argv)
 calc((D/'tablas' if (D/'tablas').exists() else R)/'r6_pv_direccion.tsv')
if __name__=='__main__':main()
