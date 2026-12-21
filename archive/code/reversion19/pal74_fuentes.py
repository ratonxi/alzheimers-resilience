"""Download public OpenNeuro event tables, not recordings, from CC0 PAL1/2. Keep participants local only."""
from pathlib import Path
import json,csv,hashlib,requests,os,re,sys,time,collections
import xml.etree.ElementTree as ET
from concurrent.futures import ThreadPoolExecutor
D=Path(__file__).resolve().parent
R=D/'res';R.mkdir(exist_ok=True)
C=Path(os.environ.get('REV_CACHE','data/reversion_20261219'))/'pal74'
C.mkdir(exist_ok=True,parents=True)
S='https://s3.amazonaws.com/openneuro.org/'
VERS={'ds005059':'1.0.6','ds005494':'1.0.1'}
def digest(b):return hashlib.sha256(b).hexdigest()
def get(url,params=None):
 assert url.startswith(S)
 for j in range(5):
  try:
   with requests.get(url,params=params,timeout=40)as r:
    r.raise_for_status()
    assert len(r.content)<=8_000_000
    return r.content
  except requests.RequestException:
   if j>=4:raise
   time.sleep(2**j)
def atomic(p,b):
 tmp=p.with_suffix(p.suffix+f'.{os.getpid()}.partial')
 tmp.write_bytes(b);tmp.replace(p)
def index(key):
 assert key in VERS
 p=C/(key+'.json')
 if p.exists():return json.loads(p.read_bytes())
 a=[];query={'list-type':'2','prefix':key+'/','max-keys':'1000'}
 total=0;alln=collections.Counter()
 for _ in range(30):
  tree=ET.fromstring(get(S,query));cnt=tree.findall('.//{*}Contents')
  for o in cnt:
   u=o.find('{*}Key').text;v=int(o.find('{*}Size').text)
   assert u.startswith(key+'/')
   alln[u.rsplit('_',1)[-1]]+=1
   tail=u[len(key)+1:]
   if tail not in ('README','CHANGES','dataset_description.json')and not tail.endswith(('_events.json','_events.tsv','_beh.tsv','_beh.json')):continue
   assert v<2_000_000 and re.fullmatch('[a-zA-Z0-9._/-]+',u)and '..'not in u
   a.append(dict(key=u,size=v,etag=o.find('{*}ETag').text.strip('"'),updated=o.find('{*}LastModified').text))
  total+=len(cnt)
  if tree.find('{*}IsTruncated').text=='false':break
  query['continuation-token']=tree.find('{*}NextContinuationToken').text
 else:raise ValueError('Demasiadas entradas')
 assert len(set(q['key']for q in a))==len(a)>15
 atomic(p,json.dumps(a,sort_keys=True).encode())
 return a
def file(q):return C/(digest(q['key'].encode())[:32]+Path(q['key']).suffix)
def download(q):
 p=file(q)
 b=p.read_bytes()if p.exists()else get(S+q['key'])
 assert len(b)==q['size']
 if re.fullmatch('[a-f0-9]{32}',q['etag']):assert hashlib.md5(b).hexdigest()==q['etag']
 if not p.exists():atomic(p,b)
 return digest(b)
def keyset(key):
 a=index(key)
 q=next(z for z in a if z['key'].endswith('dataset_description.json'));download(q)
 d=json.loads(file(q).read_bytes())
 assert d['License']=='CC0'and d['DatasetDOI']=='doi:10.18112/openneuro.'+key+'.v'+VERS[key]
 return a
def run():
 rows=[]
 for key in VERS:
  a=keyset(key)
  with ThreadPoolExecutor(max_workers=5)as pool:
   for j,h in enumerate(pool.map(download,a)):
    q=a[j]
    rows.append(dict(coleccion=key,version=VERS[key],orden=j,clase=q['key'].rsplit('/',1)[1].rsplit('_',1)[-1],longitud=q['size'],sha256=h))
    if (j+1)%50==0:print(key,j+1,'/',len(a),flush=True)
  print(key,len(a),sum(q['size']for q in a),flush=True)
 dest=R/'pal74_fuentes.tsv'
 if dest.exists():
  with dest.open(encoding='UTF8') as f:assert list(csv.DictReader(f,delimiter='\t'))==[{k:str(v)for k,v in t.items()}for t in rows]
 else:
  with dest.open('w',encoding='UTF8',newline='')as f:
   e=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t',lineterminator='\n');e.writeheader();e.writerows(rows)
if __name__=='__main__':run()
