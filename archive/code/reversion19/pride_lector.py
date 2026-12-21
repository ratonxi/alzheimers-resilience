from origenes import *
import json,html
from urllib.parse import urlparse,urljoin,unquote
from datetime import datetime
ARC='https://www.ebi.ac.uk/pride/ws/archive/v2/projects/'
FTP='https://ftp.pride.ebi.ac.uk/pride/data/archive/'
pxs=['040224','012114','008739','014371','014372','038322','010560','052958','012524','008753','072140']
def ident(a):
 return 'PXD'+a if len(a)==6 and a.isdigit() else a
def project(a):
 k=ident(a)
 assert re.fullmatch('PXD[0-9]{6}',k)
 file=public('pride_'+k+'.json',ARC+k,wait=20)
 js=json.loads(file.read_bytes())
 d=js.get('publicationDate','')
 if d:
  return k,d[:7].replace('-','/'),js.get('title','')
 return k,'',js.get('title','')
def index(k,ym):
 url=FTP+ym+'/'+k+'/'
 path=public('pride_'+k+'.html',url,limit=12000000,wait=25)
 raw=path.read_text(encoding='UTF8')
 dirs={unquote(html.unescape(s)):urljoin(url,s) for s in re.findall(r'href="([^"]+)"',raw) if not s.startswith(('?','.','/','http:','https:')) and '..' not in s}
 return dirs
def check(a):
 try:
  k,ym,title=project(a)
  print(k,ym,title[:83],flush=True)
  d=index(k,ym)
  print(k,len(d),[x for x in d if not x.lower().endswith(('.raw','.raw.gz','.wiff','.scan','.mzml','.mzxml','.mgf','.d.zip','.raw.zip'))][:5],flush=True)
 except Exception as e:print(a,str(e)[:114],flush=True)
if __name__=='__main__':
 with cf.ThreadPoolExecutor(3) as pool:list(pool.map(check,sys.argv[1:] or pxs))
def files(a):
 k,ym,t=project(a)
 return index(k,ym)
def get(a,pattern,limit=55_000_000,root=F):
 d=files(a);out=[]
 for name,url in d.items():
  if not re.search(pattern,name,re.I):continue
  assert Path(name).name==name
  dest=public(ident(a)+'_'+name,url,limit=limit,root=root,wait=80)
  out.append(dest)
 return out
def size_check(a,pat):
 d=files(a)
 for name,url in d.items():
  if not re.search(pat,name,re.I):continue
  with requests.get(url,stream=True,headers={'Range':'bytes=0-63','Accept-Encoding':'identity'},timeout=(12,28)) as r:
   print(a,name,r.status_code,r.headers.get('Content-Range'),r.headers.get('Content-Length'),r.headers.get('Content-Type'),r.raw.read(5),flush=True)
