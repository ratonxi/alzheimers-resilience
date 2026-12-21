from recursos import *
from xml.etree import ElementTree as ET
import json,re
BASE='https://www.ebi.ac.uk/europepmc/webservices/rest/'
def articles(ids):
 dest=D/'literatura';dest.mkdir(exist_ok=True)
 url=BASE+'search'
 refs=[]
 for x in ids:
  try:
   path=dest/(x+'.json')
   if not path.exists():
    r=requests.get(url,params={'query':f'EXT_ID:{x} AND SRC:MED','format':'json','resultType':'core'},timeout=40);r.raise_for_status()
    path.write_text(json.dumps(r.json()['resultList']['result'][0],ensure_ascii=False),encoding='utf8')
   z=json.loads(path.read_text(encoding='utf8'))
   pub=z.get('pmcid','')
   print(x,pub,z['title'][:45],z.get('doi','-'),z.get('isOpenAccess'))
   refs.append([x,pub,z['title'],z.get('doi',''),z['pubYear'],z.get('isOpenAccess',''),f'https://pubmed.ncbi.nlm.nih.gov/{x}/'])
   if not pub or z['isOpenAccess']!='Y':continue
   new=dest/(pub+'.xml')
   if not new.exists():
    r=requests.get(BASE+pub+'/fullTextXML',timeout=50);r.raise_for_status()
    new.write_bytes(r.content)
   node=ET.parse(new)
   lines=[]
   for item in node.findall('.//body//p'):
    tx=''.join(item.itertext())
    lines.append(re.sub(r'\s+',' ',tx))
   (dest/(pub+'.txt')).write_text('\n'.join(lines),encoding='utf8')
  except Exception as e:print(x,str(e)[:100])
 with (R/'articulos.tsv').open('w',encoding='utf8',newline='') as f:
  w=csv.writer(f,delimiter='\t');w.writerow(['pmid','pmcid','titulo','doi','anio','abierto','url']);w.writerows(refs)
if __name__=='__main__':articles(['39402379','40752494','39868232','37774677','32232904','35754708','43024710','32609320']+sys.argv[1:])
