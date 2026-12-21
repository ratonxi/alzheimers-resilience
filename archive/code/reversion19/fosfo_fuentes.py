from pride_lector import *
from zipfile import ZipFile
def acs():
 for id in [32927628,32927625]:
  p=public('fig_'+str(id)+'.json','https://api.figshare.com/v2/articles/'+str(id));d=json.loads(p.read_bytes())
  for z in d['files']:
   print(id,z['name'],z['size'],flush=True)
   if z['size']<195000000 and z['name'].endswith(('.xlsx','.zip','.tsv','.csv','.pdf')):
    f=public(z['name'],z['download_url'],md5=z['computed_md5'],limit=195000000,wait=80)
    if f.name.endswith('.zip'):
     with ZipFile(f) as w:print([j.split('/')[-1] for j in w.namelist()][:14])
def na():
 p=public('pride_020087_files.json',ARC+'PXD020087/files?pageSize=1500',limit=12500000)
 j=json.loads(p.read_bytes())
 print(len(j),[(a['fileName'],a['fileSizeBytes']) for a in j if not a['fileName'].lower().endswith(('.raw','.mzml'))][:13])
if __name__=='__main__':
 with cf.ThreadPoolExecutor(2) as pool:list(pool.map(lambda f:f(),[na,acs]))
