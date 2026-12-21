from pathlib import Path
import numpy as np
import os,json,io,sys,csv,hashlib,time,re,requests,threading,concurrent.futures as cf
import d73_nwb as nwb
from d73_nwb import root,atomic,digest,h5py
D=Path(__file__).parent.resolve()
F=D/'fuentes';R=D/'res';F.mkdir(exist_ok=True,parents=True);R.mkdir(exist_ok=True,parents=True)
C=Path(os.environ.get('REV_CACHE','data/reversion_20261219'))/'c74'
N='002047';VER='0.261106.0903';BASE=root+f'dandisets/{N}/versions/{VER}/'
def retrieve(url,local):
 if not local.exists():
  for j in range(5):
   try:
    with requests.get(url,timeout=40)as z:
     z.raise_for_status()
     data=z.json()
     assert len(z.content)<5_000_000
     atomic(local,z.content)
     break
   except (requests.RequestException,ValueError):
    if j==4:raise
    time.sleep(2**j)
 return json.loads(local.read_bytes())
def init():
 md=retrieve(BASE,F/'c74_nwb_meta.json')
 assert md['version']==VER and md['license']==['spdx:CC-BY-4.0']and md['access'][0]['status']=='dandi:OpenAccess'
 a=[];s=1
 while True:
  d=retrieve(BASE+'assets/?page_size=1000&page='+str(s),F/f'c74_nwb_{s}.json')
  if s==1:count=d['count']
  assert d['count'] in (None,count)
  a+=d['results']
  if not d['next']:break
  s+=1;assert s<21
 assert len(a)==count==len(set(x['path']for x in a))
 b=sorted([x for x in a if x['path'].endswith('.nwb')],key=lambda r:r['path'])
 assert len(set(q['asset_id']for q in b))==len(b)
 return b
from functools import lru_cache
@lru_cache(None)
def listed(num=N):
 assert num==N
 return init()
def setup():
 nwb.C=C
 nwb.listed=listed
 nwb.VERS[N]=VER
setup()
def peek():
 from collections import Counter
 b=listed();sizes=np.array([v['size']for v in b])
 print('NWB',len(b),sizes.sum(),np.quantile(sizes,[0,.25,.5,.75,.9,1]))
 print('n_grupos',len(set(nwb.cohort(b))))
 print('First',[(x['path'],x['size'])for x in b[:7]],flush=True)
 print('Last',[(x['path'],x['size'])for x in b[-5:]],flush=True)
 print('Alternatives',Counter(t for x in b for t in x['path'].split('_')if len(t)<24).most_common(24))
if __name__=='__main__':peek()
