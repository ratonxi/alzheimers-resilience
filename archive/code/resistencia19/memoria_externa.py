from pmc_abierto import *
import zipfile
import csv
L=D/'literatura'
ROOT=['https://www.nature.com/articles/s41593-023-01356-x','https://www.nature.com/articles/s41586-024-07871-6']
def get_one(pair):
 url,link=pair
 p=L/Path(link).name
 err=None
 for u in [link,link.replace('static-content.springer.com','static-content.springer-cdn.net')]:
  try:
   if not p.exists():
    r=requests.get(u,timeout=60)
    r.raise_for_status()
    assert r.content[:2]==b'PK'
    p.write_bytes(r.content)
   with zipfile.ZipFile(p) as z:
    cat=ET.fromstring(z.read('xl/workbook.xml'))
    sheets=[s.attrib['name'] for s in cat.findall('.//{*}sheet')]
    print(p.stem,p.stat().st_size,len(sheets),str(sheets)[:129],flush=True)
   return [url,u,p.name,p.stat().st_size,hashlib.sha256(p.read_bytes()).hexdigest()]
  except Exception as e:err=e
 print('no disponible',link[-31:],str(err)[:85],flush=True)
def download():
 def links(url):
  res=requests.get(url,timeout=40);res.raise_for_status()
  return [(url,x) for x in dict.fromkeys(re.findall('href=["\']([^"\']+?xlsx)["\']',res.text,re.I)) if 'static-content.springer.com' in x]
 with ThreadPoolExecutor(4) as pool:
  pairs=sum(pool.map(links,ROOT),[])
  got=list(pool.map(get_one,pairs))
 with (R/'memoria_externa_fuentes.tsv').open('w',encoding='utf-8',newline='') as f:
  w=csv.writer(f,delimiter='\t');w.writerow(['origen','url','archivo','bytes','sha256']);w.writerows(a for a in got if a)
if __name__=='__main__':download()
