from origenes import *
from xml.etree import ElementTree as ET
def excel(k):
 t=ET.parse(F/f'PMC{k}.1.xml')
 return sorted(set(v for e in t.iter() for key,v in e.attrib.items() if key.endswith('href') and v.endswith('.xlsx') and '/' not in v))
def one(v):
 k,name=v
 try:
  p=public(name,pmc(k).rsplit('/',1)[0]+'/'+name)
  return p.stat().st_size
 except Exception as e:print(name,str(e)[:90],flush=True);return 0
if __name__=='__main__':
 pairs=[(k,v) for k in sys.argv[1:] for v in excel(k)]
 with cf.ThreadPoolExecutor(4) as ex:ok=list(ex.map(one,pairs))
 print('XLSX',len(ok),ok.count(0),'ausentes',sum(ok),'bytes',flush=True)
