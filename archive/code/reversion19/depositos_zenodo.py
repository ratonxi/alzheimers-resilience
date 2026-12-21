from origenes import *
from urllib.parse import quote
def depos(k):
 k=str(k)
 assert re.fullmatch(r'[0-9]{6,9}',k)
 p=public('zenodo_'+k+'.json','https://zenodo.org/api/records/'+k)
 import json
 return json.loads(p.read_bytes())['files']
def take(k,pat,limit=75_000_000,root=F,num=2):
 data=depos(k)
 def get(a):
  key=a['key']
  if not re.search(pat,key,re.I):return
  name=str(k)+'__'+re.sub('[^\\w.-]','_',key)
  assert len(name)<150
  base='https://zenodo.org'
  url=base+'/records/'+str(k)+'/files/'+quote(key)+'?download=1'
  if a['size']>limit:
   print('Oversize',name,a['size']);return
  algo,md=a['checksum'].split(':')
  assert algo=='md5'
  try:
   if (root/(name+'.origen.tsv')).exists():url=(root/(name+'.origen.tsv')).read_text().splitlines()[1].split('\t')[3]
   try:r=public(name,url,limit,root,md5=md)
   except requests.HTTPError as ex:
    if ex.response.status_code not in [404,502,503]:raise
    r=public(name,base+'/api/records/'+str(k)+'/files/'+quote(key)+'/content',limit,root,md5=md)
   print(name,r.stat().st_size,flush=True);return r
  except Exception as e:print(name,str(e)[:143],flush=True)
 with cf.ThreadPoolExecutor(num) as pool:return [p for p in pool.map(get,data) if p]
if __name__=='__main__':take(18623500,r'\.prism$')
