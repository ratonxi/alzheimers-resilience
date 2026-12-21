from origenes import *
import json
from collections import Counter
UP='https://api.dandiarchive.org/api/dandisets/002047/versions/0.261106.0903/'
CACHE=C/'dandi47'
CACHE.mkdir(exist_ok=True,parents=True)
def get(n,url,limit=10_000_000):
 for t in range(5):
  try:return public(n,url,limit,CACHE,wait=82)
  except Exception as e:
   print(n,type(e).__name__,getattr(getattr(e,'response',None),'status_code',0),flush=True)
   if t==4:raise RuntimeError('No se pudo obtener '+n) from None
   time.sleep(2**t)
def js(name,url):return json.loads(get(name+'.json',url).read_bytes())
def dataset():
 m=js('dandiset',UP)
 assert m['access'][0]['status']=='dandi:OpenAccess' and m['version']=='0.261106.0903'
 base=UP+'assets/?page_size=500'
 x=js('lista_001',base)
 arr=list(x['results'])
 def one(i):
  a=js('lista_%03d'%i,base+'&page='+str(i))
  assert len(a['results'])==len(x['results']) or not a['next']
  return a['results']
 with cf.ThreadPoolExecutor(3) as pool:
  for add in pool.map(one,range(2,(x['count']+len(arr)-1)//len(arr)+1)):arr.extend(add)
 assert len(arr)==len(set(i['asset_id'] for i in arr))==len(set(i['path'] for i in arr))==x['count']==m['assetsSummary']['numberOfFiles']
 assert sum(i['size'] for i in arr)==m['assetsSummary']['numberOfBytes']
 return [i for i in arr if i['path'].endswith('.nwb')]
def info(a):
 url=UP+'assets/'+a['asset_id']+'/'
 name=Path(a['path']).name
 assert re.fullmatch(r'[-_a-zA-Z0-9.+]+\.nwb',name)
 return js(name+'.meta',url)
def fetch(a):
 url=UP+'assets/'+a['asset_id']+'/download/'
 name=Path(a['path']).name
 assert re.fullmatch(r'[-_a-zA-Z0-9.+]+\.nwb',name)
 p=get(name,url,400_000_000)
 assert p.stat().st_size==a['size']
 assert p.open('rb').read(8)==b'\x89HDF\r\n\x1a\n'
 return p
def load47(a):
 m=info(a);assert m['path']==a['path'] and int(m['contentSize'])==a['size']
 p=fetch(a)
 assert digest(p)==m['digest']['dandi:sha2-256'],p.name
 return p
def sublist(*names):
 return sorted([i for i in dataset() if i['path'].split('_ses-')[-1].split('-')[0] in names and '+' in i['path']],key=lambda i:i['path'])
def getall(*names):
 arr=sublist(*names)
 print(len(arr),sum(i['size'] for i in arr),flush=True)
 start=time.time()
 with cf.ThreadPoolExecutor(3) as pool:
  for i,p in enumerate(pool.map(load47,arr)):
   if i%7==0:print(i,p.name,'elapsed',round(time.time()-start),flush=True)
 return arr
if __name__=='__main__':getall(*sys.argv[1:] or ['CPFE','OF'])
