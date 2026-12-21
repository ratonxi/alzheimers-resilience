from pmc_abierto import *
from concurrent.futures import ThreadPoolExecutor
P='10789499 10601493 9231610 11877878'.split()
def main():
 with ThreadPoolExecutor(4) as pool:
  allfiles=sum(pool.map(scan,['PMC'+p for p in P]),[])
 for p,k,b,url in allfiles:
  if k.endswith(('.xml','.xlsx','.xls','.csv','.zip','.tsv','.gz')):print(p,Path(k).name,b,flush=True)

def download():
 with ThreadPoolExecutor(5) as pool:
  allfiles=sum(pool.map(scan,['PMC'+p for p in P]),[])
  source=[s for s in allfiles if s[1].endswith(('.xml','.csv'))]
  rows=list(pool.map(obtain,source))
 with (R/'memoria_fuentes.tsv').open('w',encoding='utf8',newline='') as f:
  w=csv.writer(f,delimiter='\t')
  w.writerow(['id_pmc','clave','bytes','url','sha256']);w.writerows(rows)
 for s in source:
  file=D/'literatura'/Path(s[1]).name
  print(s[0],file.name)
  if file.suffix=='.xml':
   t=ET.parse(file)
   for e in t.iter('media'):
    name=e.get('{http://www.w3.org/1999/xlink}href','')
    if not name.endswith(('.pdf','.jpg')):print(name[:90])
  else:print(file.read_text(encoding="utf-8-sig",errors="replace").splitlines()[0][:145])


if __name__=='__main__':download()
