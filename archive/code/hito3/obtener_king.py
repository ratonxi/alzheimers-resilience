from pathlib import Path
import re,requests
from concurrent.futures import ThreadPoolExecutor
b=Path(__file__).resolve().parent/'fuentes'
b.mkdir(exist_ok=True)
def get(item):
 name,id=item
 if name.endswith(('.txt','.csv','.xlsx')) and not name.endswith(('xlsx.txt','csv.txt','license.txt')):
  r=requests.get('https://datashare.ed.ac.uk/server/api/core/bitstreams/'+id+'/content',timeout=50)
  r.raise_for_status()
  print(name,len(r.content),r.content[:20])
  (b/name).write_bytes(r.content)
if __name__=='__main__':
 r=requests.get('https://doi.org/10.7488/ds/3777',timeout=45)
 r.raise_for_status()
 items=dict(re.findall(r'"_name":"([^"]+)","id":"([0-9a-f-]{36})"',r.text))
 with ThreadPoolExecutor(5) as pool:list(pool.map(get,items.items()))
