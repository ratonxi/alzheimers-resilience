from pathlib import Path
import hashlib,csv,os,sys,requests,time,re,concurrent.futures as cf
D=Path(__file__).parent.resolve()
F=D/'fuentes'
A=D.parent/'resistencia19'
R=D/'res'
T=D/'tmp'
L=D/'logs'
C=Path(os.environ.get('REV_CACHE','data/reversion_20261219'))
OLD=C.parent/'resistencia_20261219'
for a in [F,R,T,L,C]:a.mkdir(exist_ok=True,parents=True)
def digest(p,algo='sha256'):
 h=hashlib.new(algo)
 with p.open('rb') as f:
  for b in iter(lambda:f.read(2**20),b''):h.update(b)
 return h.hexdigest()
def save_rows(path,rows):
 with path.open('w',encoding='utf8',newline='') as f:
  w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerows(rows)
def public(name,src,limit=75_000_000,root=F,sha=None,md5=None,wait=45):
 p=root/name
 assert p.resolve().is_relative_to(root.resolve()) and src.startswith('https://')
 log=root/(name+'.origen.tsv')
 def check(q):
  h=digest(q)
  if sha:assert h==sha,q.name
  if md5:assert digest(q,'md5')==md5
  return h
 if p.exists():
  h=check(p)
  if log.exists():
   ref=log.read_text(encoding='utf8').splitlines()[1].split('\t')
   assert h==ref[2] and ref[3]==src,(p.name,h)
   return p
  elif not sha and not md5:raise ValueError('Falta el origen de '+name)
 else:
  tmp=p.with_suffix(p.suffix+'.parcial')
  with requests.get(src,stream=True,timeout=(12,wait)) as r:
   r.raise_for_status()
   assert 'text/html' not in r.headers.get('Content-Type','').lower() or p.suffix=='.html',p.name
   if 'Content-Length' in r.headers:assert int(r.headers['Content-Length'])<=limit
   with tmp.open('wb') as f:
    for s in r.iter_content(2**20):
     f.write(s);assert f.tell()<=limit
  h=check(tmp)
  tmp.replace(p)
 save_rows(log,[['fichero','bytes','sha256','origen'],[name,p.stat().st_size,h,src]])
 return p
def pmc(k):
 return 'https://pmc-oa-opendata.s3.amazonaws.com/PMC'+k+'.1/PMC'+k+'.1.xml'
def art(k):
 try:
  p=public('PMC'+k+'.1.xml',pmc(k));s=p.read_text(encoding='utf8');l=re.findall(r'xlink:href="([^"/]+[.](?:zip|xls[x]?|csv|tsv|pdf|tgz|RData|txt))"',s)
  print(k,len(s),sorted(set(l))[:7],flush=True)
 except Exception as e:print(k,str(e)[:95],flush=True)
if __name__=='__main__':
 with cf.ThreadPoolExecutor(4) as ex:list(ex.map(art,sys.argv[1:]))
