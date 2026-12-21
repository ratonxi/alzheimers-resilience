from origenes import *
import urllib.parse as ur
import gzip,json
from concurrent.futures import ThreadPoolExecutor
P=C/'contraste_publico';P.mkdir(exist_ok=True)
def pathgeo(code):
 return f'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE{code[:-3]}nnn/GSE{code}/'
def getgeo(code):
 for folder in ['suppl','matrix']:
  url=pathgeo(code)+folder+'/'
  try:
   p=public('GSE'+code+'_'+folder+'.html',url,root=P,wait=20)
   files=re.findall(r'<a href="(GSE[^"]+)">[^<]+</a>\s+\S+ \S+\s+([0-9.]+[KMG]?)',p.read_text())
   print(code,folder,len(files),str(files[:4])[:281],flush=True)
   if folder=='matrix':
    for name,_ in files:public(name,ur.urljoin(url,name),root=P,wait=50)
  except Exception as e:print(type(e),str(e)[:165],flush=True)
def cx():
 base='https://api.cellxgene.cziscience.com/curation/v1/collections'
 for code in ['/c53573b2-eff4-4c5e-9ad0-b24d422dfd9b','']:
  code=code.replace('9ad0-b','9ad0b')
  try:
   p=public('cx_'+code[1:]+'.json',base+code,root=P,wait=22,limit=110_000_000)
   d=json.loads(p.read_bytes())
   print('CZ',len(d),list(d[0]if not code else d)[:24],flush=True)
  except Exception as e:print(str(e)[:153],flush=True)
if __name__=='__main__':
 with ThreadPoolExecutor(max_workers=2) as pool:
  list(pool.map(getgeo,'243292 296091 272082 325391 222494 287651 287652 297004'.split()))
 cx()
def fetch_geo(name):
 code=name.split('_')[0][3:]
 u=pathgeo(code)+'suppl/'+name
 return public(name,u,root=P,limit=4500*2**20,wait=150)
def rex():
 coll=json.loads(next(P.glob('cx_c53573b2*.json')).read_bytes())
 a=next(j for j in coll['datasets'][0]['assets'] if j['filetype']=='H5AD')
 assert a['url'].startswith('https://datasets.cellxgene.cziscience.com/') and a['filesize']==4993733632
 name='Rexach_2024_'+a['url'].split('/')[-1]
 q=P/name
 if not q.exists():
  try:
   from pride_serie import DataRange
   d=DataRange(a['url'])
   assert d.size==a['filesize'] and d.bytes0[:8]==b'\x89HDF\r\n\x1a\n'
  except (AssertionError,requests.RequestException) as e:
   print('Vía de transferencia secuencial',str(e)[:76],flush=True)
   q=public(name,a['url'],root=P,limit=a['filesize'],wait=180)
  else:
   with d:
    part=q.with_suffix('.descarga')
    with part.open('ab') as out:
     i=out.tell()
     while i<d.size:
      out.write(d.fetch(i,min(i+24*2**20,d.size)));i=out.tell()
      if (i//(24*2**20))%20==1:print('Rexach bytes',i,flush=True)
    assert part.stat().st_size==d.size
    part.replace(q)
    save_rows(P/(name+'.origen.tsv'),[['fichero','bytes','sha256','origen'],[name,d.size,digest(q),a['url']]])
 assert q.stat().st_size==a['filesize'] and digest(q)==(P/(name+'.origen.tsv')).read_text().splitlines()[1].split('\t')[2]
 return q
def descarga(n):
 for i in range(3):
  try:
   a=rex() if n=='rexach' else fetch_geo(n)
   if n.endswith('h5ad.gz'):
    import shutil
    f=a.with_suffix('')
    if not f.exists():
     with gzip.open(a,'rb') as r, f.with_suffix('.part').open('wb') as w:shutil.copyfileobj(r,w,length=2**20)
     f.with_suffix('.part').replace(f)
   print(n,a.stat().st_size,flush=True);return
  except requests.RequestException as e:print(n,str(e)[:91],flush=True)
 raise IOError(n)
def baja():
 with ThreadPoolExecutor(max_workers=2) as pool:
  list(pool.map(descarga,['GSE243292_ADsnRNAseq_GEO.h5ad.gz','rexach','GSE297004_metadata_all_neurons.rds','GSE287652_Inh_neu.rds.gz','GSE222494_BrainFRONTAL_metadata.csv.gz']))
