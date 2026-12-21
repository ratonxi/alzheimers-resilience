from mapa_externo import *
from itertools import islice
folder=XDIR
NBB=folder/'41467_2025_65350_MOESM4_ESM.xlsx'
RB=folder/'13024_2025_892_MOESM2_ESM.xlsx'
def shared(f):
 if 'xl/sharedStrings.xml' not in f.namelist():return []
 b=f.getinfo('xl/sharedStrings.xml');print('shared',b.file_size)
 if b.file_size>250000000:return []
 node=ET.fromstring(f.read('xl/sharedStrings.xml'))
 return [''.join(nd.itertext()) for nd in node.findall('.//{*}si')]
def rows(f,j,sh):
 import re
 with f.open(f'xl/worksheets/sheet{j}.xml') as ff:
  for event,e in ET.iterparse(ff,events=['end']):
   if not e.tag.endswith('}row'):continue
   v={}
   for t in e.findall('{*}c'):
    nm=re.sub('[0-9]','',t.get('r',''))
    val=t.find('{*}v')
    if val is not None:
     s=val.text
     if t.get('t')=='s' and sh:s=sh[int(s)]
    elif t.get('t')=='inlineStr':s=''.join(t.itertext())
    else:s=''
    v[nm]=s
   yield v
   e.clear()
def inspect1(src,keep=None,n=2):
 with zipfile.ZipFile(src) as f:
  sh=shared(f)
  table=ET.fromstring(f.read('xl/workbook.xml')).findall('.//{*}sheet')
  for j,z in enumerate(table,1):
   if keep and j not in keep:continue
   x=list(islice(rows(f,j,sh),n));print(j,z.get('name'),len(x[0]) if x else '-',str(x)[:325],flush=True)
if __name__=='__main__':
 inspect1(RB,[2,6,12,15,18,19,20,21])
 inspect1(NBB)
