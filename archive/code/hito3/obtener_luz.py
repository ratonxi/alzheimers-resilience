from pathlib import Path
import xml.etree.ElementTree as ET
import requests,time,hashlib,sys,json
from concurrent.futures import ThreadPoolExecutor,as_completed
w=Path(__file__).resolve().parent
b=w/'fuentes';b.mkdir(exist_ok=True)
EEG=b/'luz';EEG.mkdir(exist_ok=True)
url='https://s3.amazonaws.com/openneuro.org'
def manifest():
 if not (b/'photic.tsv').exists():
  rr=requests.get(url+'/ds006036/participants.tsv',timeout=40);rr.raise_for_status()
  (b/'photic.tsv').write_bytes(rr.content)
 if not (b/'luz.json').exists():
  r=requests.get(url+'?prefix=ds006036/&max-keys=1000',timeout=35)
  r.raise_for_status()
  files=[]
  for s in ET.fromstring(r.content).findall('{*}Contents'):
   k,n,tag=[s.find('{*}'+field).text for field in ('Key','Size','ETag')]
   if '/derivatives/' not in k and k.endswith(('_eeg.set','_eeg.fdt','_events.tsv')):files.append([k,int(n),tag.strip('"')])
  assert len(files)==264
  (b/'luz.json').write_text(json.dumps(files,indent=1))
 return json.loads((b/'luz.json').read_text())
def fetch(job):
 f,n,tag=job
 dest=EEG/(f.split('/')[1]+Path(f).suffix)
 if dest.is_file() and dest.stat().st_size==n:
  return True
 for i in range(3):
  try:
   with requests.get(url+'/'+f,timeout=(15,100)) as response:
    response.raise_for_status()
    buf=response.content
    assert len(buf)==n and (dest.suffix!='.set' or buf.startswith(b'MATLAB')),len(buf)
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
