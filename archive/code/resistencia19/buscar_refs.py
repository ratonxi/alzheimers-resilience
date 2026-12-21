from recursos import *
from concurrent.futures import ThreadPoolExecutor
terms=['AUTH_FIRST:"Litwin-Kumar" AND AUTH:"Doiron" AND PUB_YEAR:2016','TITLE:"Inhibition of inhibition in visual cortex"','TITLE:"RNA velocity" AND TITLE:"challenges"','EXT_ID:7838375 AND SRC:MED','DOI:10.1038/s41467-026-68920-4','EXT_ID:36865305 AND SRC:MED','EXT_ID:32989152 AND SRC:MED','EXT_ID:33432193 AND SRC:MED','EXT_ID:36544231 AND SRC:MED','EXT_ID:41620473 AND SRC:MED','TITLE:"Single-nucleus and spatial transcriptomic profiling of human temporal cortex"','TITLE:"Molecular hallmarks of excitatory and inhibitory neuronal resilience to"','TITLE:"Somatostatin" AND TITLE:"transcript" AND TITLE:"Alzheimer"']
import json
def query(t):
 try:
  r=requests.get('https://www.ebi.ac.uk/europepmc/webservices/rest/search',params={'query':t,'resultType':'core','format':'json','pageSize':5},timeout=(12,28))
  r.raise_for_status()
  z=r.json()['resultList']['result']
  for x in z[:2]:
   if 'id' not in x:continue
   (D/'literatura'/(x['id']+'.json')).write_text(json.dumps(x,ensure_ascii=False),encoding='utf8')
  return [[t,x.get('id'),x.get('pmcid',''),x.get('doi',''),x['title'],x['pubYear']] for x in z[:2]]
 except Exception as e:print(t,str(e)[:70]);return []
with ThreadPoolExecutor(max_workers=2) as pool:
 raw=[r for out in pool.map(query,terms) for r in out]
with (R/'referencias.tsv').open('w',encoding='utf8',newline='') as h:
 w=csv.writer(h,delimiter='\t');w.writerow(['query','pmid','pmcid','doi','titulo','anio']);w.writerows(raw)
print('obtenidas',len(raw))
