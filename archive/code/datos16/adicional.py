from adquirir import *
import re
def pride():
 url='https://www.ebi.ac.uk/pride/ws/archive/v2/projects/PXD072371'
 lote([('glico/proyecto.json',url)])
 files=[]
 for i in range(10):
  r=get(url+'/files?pageSize=100&page='+str(i))
  li=r.json()
  if not li or (files and li[0]==files[0]):break
  files.extend(li)
  if len(li)<100:break
 print('pride',len(files),sum(t['fileSizeBytes'] for t in files),[(t['fileName'],t['fileSizeBytes']) for t in files if 'raw' not in t['fileName'].lower()][:10],flush=True)
 with open('glico/lista.tsv','w',encoding='utf8',newline='') as f:
  wr=csv.writer(f,delimiter='\t');wr.writerow(['archivo','bytes','origen','checksum'])
  for t in files:wr.writerow([t['fileName'],t['fileSizeBytes'],t['publicFileLocations'][0]['value'],str(t['checksum'])])
def pmc(i):
 try:
  r=get('https://pmc-oa-opendata.s3.amazonaws.com/PMC'+i+'.1/PMC'+i+'.1.xml')
  from lxml import etree
  root=etree.fromstring(r.content)
  Path('tmp/'+i+'.xml').write_bytes(r.content)
  print(i,' '.join(''.join(root.find('.//article-title').itertext()).split())[:100],list(set(t for t in root.xpath('//@*[local-name()="href"]') if t.endswith(('.xlsx','.zip','.csv','.tsv','.xls'))))[:6],flush=True)
  print(i,' '.join(' '.join(t.itertext()) for t in root.xpath('//sec[title[contains(.,"ata avail")]]|//sec[title[contains(.,"ata Avail")]]'))[:310],flush=True)
 except Exception as e:print(i,str(e)[:85])
def nat():
 r=get('https://www.nature.com/articles/s43587-026-01267-z')
 d=html.fromstring(r.content)
 links=list(dict.fromkeys(t for t in d.xpath('//a/@href') if 'MOESM' in t or 'SourceData' in t));print('Nature',links[:2],len(links))
 Path('tmp/nat.url').write_text('\n'.join(links))
 print(''.join(d.xpath('//*[@id="data-availability-content"]//text()'))[:350])
if __name__=='__main__':
 with cf.ThreadPoolExecutor(5) as pool:
  fs=[pool.submit(pride),pool.submit(nat)]+[pool.submit(pmc,s) for s in '13836341 13684636 12865325 10233303 12060125 8673771 10601493 13826695'.split()]
  for a in fs:
   if a.exception():print(str(a.exception())[:100])
