from origenes import *
import json
from urllib.parse import urlencode
url='https://storage.googleapis.com/storage/v1/b/public-download-files/o?'+urlencode({'prefix':'hgnc/archive/archive/quarterly/tsv/hgnc_complete_set','fields':'items(name,size)'})
def archive():
 t=json.loads(public('HGNC_trimestre.json',url).read_bytes())['items']
 return [v for v in t if v['name'].endswith('.txt') and '2020-07'<v['name'].split('_set_')[-1]<'2023-08']
def load_hgnc(item):
 name=Path(item['name']).name
 p=public(name,'https://storage.googleapis.com/public-download-files/'+item['name'],limit=40000000,wait=82,root=C)
 assert p.stat().st_size==int(item['size'])
 return p
if __name__=='__main__':
 with cf.ThreadPoolExecutor(3) as pool:
  for f in pool.map(load_hgnc,archive()):print(f.name,f.stat().st_size,flush=True)
