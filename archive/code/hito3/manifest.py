from pathlib import Path
import csv,requests,json,re,hashlib
from concurrent.futures import ThreadPoolExecutor
P=Path(__file__).resolve().parent
b=P/'fuentes'
url='https://s3.amazonaws.com/openneuro.org/'
def sha(p):
 with open(p,'rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def manifest():
 rows=[]
 def add(f,u):
  p=b/f
  rows.append([f,u,p.stat().st_size,sha(p)])
 for ds,key,nm in [('ds004504','eeg','participants.tsv'),('ds006036','luz','photic.tsv')]:
  r=requests.get(url+ds+'/dataset_description.json',timeout=40);r.raise_for_status()
  f=key+'_meta.json';(b/f).write_bytes(r.content)
  add(f,url+ds+'/dataset_description.json');add(nm,url+ds+'/participants.tsv')
  add('readme.tsv' if key=='eeg' else 'photic_readme.txt',url+ds+'/README')
  def one(t):
   f,size,etag=t
   p=key+'/'+Path(f).name.split('_')[0]+Path(f).suffix
   assert (b/p).stat().st_size==size
   with open(b/p,'rb') as h:
    if '-' not in etag:assert hashlib.file_digest(h,'md5').hexdigest()==etag
   return [p,url+f,size,sha(b/p)]
  with ThreadPoolExecutor(4) as pool:rows.extend(pool.map(one,json.loads((b/(key+'.json')).read_text())))
 z=(b/'edin.html').read_text('utf8');ids=dict(re.findall(r'"_name":"([^"]+)","id":"([0-9a-f-]{36})"',z))
 for p in ['File King_et_al_All_data.csv','File_King_et_al_All_omic_data.csv']:
  add(p,'https://datashare.ed.ac.uk/server/api/core/bitstreams/'+ids[p]+'/content')
 for f,link in [('GSE1297.gz','https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE1297'),('GPL96.gz','https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL96'),('GSE84422_96.gz','https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE84422'),('entrada/arn.npz','Hito_1_resiliencia.zip'),('entrada/seattle.csv','Hito_1_resiliencia.zip'),('entrada/mount.csv','Hito_1_resiliencia.zip'),('entrada/kentucky.csv','Hito_1_resiliencia.zip')]:
  p=P.parent/'hito'/f;rows.append(['../hito/'+f,link,p.stat().st_size,sha(p)])
 with open(P/'fuentes.csv','w',encoding='utf-8-sig',newline='') as h:
  w=csv.writer(h,delimiter=';');w.writerow(['fichero','origen','bytes','SHA256']);w.writerows(rows)
 print(len(rows),'ficheros verificados')
if __name__=='__main__':manifest()
