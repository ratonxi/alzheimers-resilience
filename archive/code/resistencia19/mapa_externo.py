from estadistica import *
import zipfile
from xml.etree import ElementTree as ET
XDIR=DATA/'espacial';XDIR.mkdir(exist_ok=True)
def get(code):
 q=read(R/'pmc_abierta.tsv');q=q[q.clave.str.contains(code,regex=False)]
 assert len(q)==1,code
 tt=q.iloc[0];dst=XDIR/Path(tt.clave).name
 tmp=dst.with_suffix('.tmp')
 if not dst.exists():
  for trial in range(3):
   try:
    with requests.get(tt.url,stream=True,timeout=(30,160)) as r,open(tmp,'wb') as fh:
     r.raise_for_status()
     for j,a in enumerate(r.iter_content(2**20)):
      fh.write(a)
      if j%100==0:print(code,j,'MB',flush=True)
     assert fh.tell()==tt.bytes,(fh.tell(),tt.bytes)
    tmp.replace(dst);break
   except Exception as e:
    print('error',str(e)[:120],flush=True);time.sleep(3)
 with dst.open('rb') as f:sha=hashlib.file_digest(f,'sha256').hexdigest()
 print(code,tt.bytes,sha,flush=True)
 save(pd.DataFrame([[dst.name,tt.url,tt.bytes,sha]],columns=['archivo','url','bytes','sha256']),'sha_'+code)
 return dst
def inspect(dst):
 with zipfile.ZipFile(dst) as f:
  ix=ET.fromstring(f.read('xl/workbook.xml'))
  sheets=[t.get('name') for t in ix.findall('.//{*}sheet')]
  print('hojas',len(sheets),sheets,flush=True)
  for j,nm in enumerate(sheets):
   key=f'xl/worksheets/sheet{j+1}.xml';b=f.getinfo(key)
   with f.open(key) as r:
    s=r.read(1024).decode('utf8','ignore').split('<dimension ref="')
   print(j+1,nm,b.file_size,b.compress_size,s[-1].split('"')[0][:30] if len(s)>1 else '?')
  if 'xl/sharedStrings.xml' in f.namelist():print('shared',f.getinfo('xl/sharedStrings.xml').file_size)
if __name__=='__main__':
 for code in sys.argv[1:]:inspect(get(code))
