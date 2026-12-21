from recursos import *
from concurrent.futures import ThreadPoolExecutor
import re,html
DIR=DATA/'cohortes';DIR.mkdir(exist_ok=True)
def source(num):
 root=f'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE{num[:-3]}nnn/GSE{num}/'
 done=DIR/f'GSE{num}'
 done.mkdir(exist_ok=True)
 ret=[]
 for folder in ['suppl','matrix']:
  path=done/(folder+'.html');url=root+folder+'/'
  try:
   if not path.exists():
    a=requests.get(url,timeout=(15,35));a.raise_for_status()
    path.write_bytes(a.content)
   rows=path.read_text().splitlines()
   for line in rows:
    m=re.search(r'<a href="(GSE[^"]+)">[^<]+</a>\s+\S+ \S+\s+([0-9.]+[KMG]?)',line)
    if m:ret.append([num,folder,html.unescape(m[1]),m[2],url+html.unescape(m[1])])
   if not ret:print(num,rows[0][:120],len(rows))
  except Exception as e:print(num,str(e)[:100])
 print(num,[(x[2][:75],x[3]) for x in ret][:8])
 return ret
if __name__=='__main__':
 nums=['188545','220442','212606','147528','157827','129308','308007','268599']
 with ThreadPoolExecutor(max_workers=3) as pool:
  rows=[r for g in pool.map(source,nums) for r in g]
 with open(R/'geo.tsv','w',encoding='utf8',newline='') as h:
  w=csv.writer(h,delimiter='\t');w.writerow(['serie','tipo','archivo','tamano','url']);w.writerows(rows)
