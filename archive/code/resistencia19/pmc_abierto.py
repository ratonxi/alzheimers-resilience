from recursos import *
from xml.etree import ElementTree as ET
from concurrent.futures import ThreadPoolExecutor
import re
host='https://pmc-oa-opendata.s3.amazonaws.com/'
def scan(p):
 xs=[]
 q=requests.get(host,params={'list-type':2,'prefix':p+'.'},timeout=40)
 q.raise_for_status()
 for z in ET.fromstring(q.content).findall('.//{*}Contents'):
  k=z.find('{*}Key').text;size=int(z.find('{*}Size').text)
  if k.endswith(('.xml','.xlsx','.xls','.csv','.tsv','.zip','.txt.gz','.json')):xs.append([p,k,size,host+k])
 return xs
def obtain(z):
 fn=D/'literatura'/Path(z[1]).name
 if not fn.exists():
  u=requests.get(z[3],timeout=45);u.raise_for_status()
  assert len(u.content)==z[2]
  fn.write_bytes(u.content)
 if fn.suffix=='.xml':
  node=ET.parse(fn)
  pars=[' '.join(''.join(i.itertext()).split()) for i in node.findall('.//body//p')+node.findall('.//back//p')+node.findall('.//sec[@sec-type="data-availability"]//p')]
  (fn.with_suffix('.txt')).write_text('\n'.join(pars),encoding='utf8')
 return [*z,hashlib.sha256(fn.read_bytes()).hexdigest()]
def run(ids,extras=[]):
 with ThreadPoolExecutor(4) as pool:
  req=[(i,pool.submit(scan,i)) for i in ids];allk=[]
  for i,q in req:
   try:
    items=q.result()
    print(i,len(items),[(Path(z[1]).name,z[2]) for z in items[:6]]);allk+=items
   except Exception as e:print(i,str(e)[:90])
  with (R/'pmc_abierta.tsv').open('w',encoding='utf8',newline='') as fh:
   w=csv.writer(fh,delimiter='\t');w.writerow(['ref','clave','bytes','url']);w.writerows(allk)
  grab=[z for z in allk if z[1].endswith('.xml') or (z[0] in extras and z[1].endswith(('.xlsx','.csv','.tsv')) and z[2]<=80e6)]
  complete=[]
  for future in [pool.submit(obtain,j) for j in grab]:
   try:complete.append(future.result())
   except Exception as e:print('descarga',str(e)[:90])
  with (R/'pmc_descarga.tsv').open('w',encoding='utf8',newline='') as fh:
   w=csv.writer(fh,delimiter='\t');w.writerow(['ref','clave','bytes','url','sha256']);w.writerows(complete)
if __name__=='__main__':
 run(['PMC'+p for p in '10966065 12644730 12963381 12487324 10601493 12726904 13612511 13763844 9231610 11107481'.split()],['PMC10966065'])
