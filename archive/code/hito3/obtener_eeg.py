from pathlib import Path
import xml.etree.ElementTree as ET
import requests,time,hashlib,sys,json
from concurrent.futures import ThreadPoolExecutor,as_completed
w=Path(__file__).resolve().parent
b=w/'fuentes';b.mkdir(exist_ok=True)
EEG=b/'eeg';EEG.mkdir(exist_ok=True)
url='https://s3.amazonaws.com/openneuro.org'
def manifest():
 if not (b/'participants.tsv').exists():
  rr=requests.get(url+'/ds004504/participants.tsv',timeout=40);rr.raise_for_status()
  (b/'participants.tsv').write_bytes(rr.content)
 if not (b/'eeg.json').exists():
  r=requests.get(url+'?prefix=ds004504/derivatives/&max-keys=1000',timeout=35)
  r.raise_for_status()
  files=[]
  for s in ET.fromstring(r.content).findall('{*}Contents'):
   k,n,tag=[s.find('{*}'+field).text for field in ('Key','Size','ETag')]
   if k.endswith('_eeg.set'):files.append([k,int(n),tag.strip('"')])
  assert len(files)==88
  (b/'eeg.json').write_text(json.dumps(files,indent=1))
 return json.loads((b/'eeg.json').read_text())
def fetch(job):
 f,n,tag=job
 dest=EEG/(f.split('/')[2]+'.set')
 if dest.is_file() and dest.stat().st_size==n:
  return True
 for i in range(3):
  try:
   with requests.get(url+'/'+f,timeout=(15,100)) as response:
    response.raise_for_status()
    buf=response.content
    assert len(buf)==n and buf.startswith(b'MATLAB'),len(buf)
    if '-' not in tag:assert hashlib.md5(buf).hexdigest()==tag
    dest.write_bytes(buf)
    return True
  except Exception as e:
   if i==2:print(dest.name,str(e)[:85],flush=True);return False
   time.sleep(2+i)
if __name__=='__main__':
 jobs=manifest()
 print(len(jobs),'GB',round(sum(x[1] for x in jobs)*1e-9,3),flush=True)
 with ThreadPoolExecutor(5) as pool:
  tasks=[pool.submit(fetch,k) for k in jobs];n=0
  for i,t in enumerate(as_completed(tasks)):
   n+=int(t.result())
   if (i+1)%15==0:print(i+1,n,flush=True)
 print('OK',n)
