from pathlib import Path
import numpy as np,pandas as pd,requests,xml.etree.ElementTree as ET
import hashlib,sys,os,json,time,re
from concurrent.futures import ThreadPoolExecutor,as_completed
P=Path(__file__).resolve().parent
b=P/'fuentes';b.mkdir(exist_ok=True)
data=P/'entrada';data.mkdir(exist_ok=True)
out=P/'resultados';out.mkdir(exist_ok=True)
ds='ds004856'
url='https://s3.amazonaws.com/openneuro.org'
def list_s3():
 s=P/'indice.json'
 if s.exists():return json.loads(s.read_text('utf8'))
 z=b/'listado';z.mkdir(exist_ok=True)
 records=[]
 token=None
 for i in range(90):
  p=z/f'lote{i:03d}.xml'
  if not p.exists():
   q={'list-type':'2','prefix':ds+'/sub-','max-keys':1000}
   if token:q['continuation-token']=token
   for trial in range(4):
    try:
     r=requests.get(url,params=q,timeout=(8,24));r.raise_for_status();p.write_bytes(r.content);break
    except Exception as e:
     if trial==3:raise
  t=ET.fromstring(p.read_bytes())
  for d in t.findall('{*}Contents'):
   f=d.find('{*}Key').text
   if 'Scenes' in f or 'eprime' in f.lower() or 'beh/' in f or 'recog' in f.lower():
    records.append((f,int(d.find('{*}Size').text),d.find('{*}ETag').text.strip('"')))
  if not i%12:print(i,len(records),flush=True)
  token=t.findtext('{*}NextContinuationToken')
  if not token:break
 assert token is None
 s.write_text(json.dumps(records,indent=1))
 return records
def fetch(job):
 f,n,tag=job
 where=b/('bold' if f.endswith('.nii.gz') else 'eventos')
 where.mkdir(exist_ok=True)
 dest=where/Path(f).name
 if dest.exists() and dest.stat().st_size==n:return True
 for i in range(4):
  try:
   with requests.get(url+'/'+f,timeout=(10,60)) as r:
    r.raise_for_status()
    buf=r.content
    assert len(buf)==n and ('-' in tag or hashlib.md5(buf).hexdigest()==tag)
    dest.write_bytes(buf)
    return True
  except Exception as e:
   if i==3:print('Fallo',dest.name,str(e)[:76],flush=True);return False
   time.sleep(1+i)
def batch(jobs,parallel=10):
 print('archivos',len(jobs),'GB',round(sum(t[1] for t in jobs)/1e9,3),flush=True)
 with ThreadPoolExecutor(parallel) as pool:
  tasks=[pool.submit(fetch,k) for k in jobs];n=0
  for i,t in enumerate(as_completed(tasks)):
   n+=int(t.result())
   if (i+1)%100==0:print(i+1,n,flush=True)
 print('OK',n,flush=True)
 assert n==len(jobs)
if __name__=='__main__':
 rr=list_s3()
 print(len(rr),'registros',len([f for f,n,t in rr if 'eprime' in f.lower()]))
 batch([x for x in rr if x[0].endswith('events.tsv') and 'Scenes' in x[0] and ('wave2' in x[0] or 'wave3' in x[0])],16)
