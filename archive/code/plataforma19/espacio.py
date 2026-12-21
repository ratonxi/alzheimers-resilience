from inspeccion import *
import sys,io,os,math,time,hashlib
sys.path.insert(0,str(B.parent/'vendor'))
import h5py
import pandas as pd,numpy as np
from concurrent.futures import ThreadPoolExecutor
class Parcial(io.RawIOBase):
 def __init__(self,row):
  self.kind=row['clave'].split('/')[-1];self.row=row;self.p=0;self.size=int(row['bytes']);self.step=1024**2
  self.root=Path('rangos')/self.kind
  self.root.mkdir(parents=True,exist_ok=True)
  self.session=requests.Session()
 def seekable(self):return True
 def readable(self):return True
 def seek(self,offset,whence=0):
  self.p=[0,self.p,self.size][whence]+offset
  return self.p
 def tell(self):return self.p
 def getchunk(self,num):
  dst=self.root/str(num)
  start=num*self.step;end=min(self.size,start+self.step)-1
  if not dst.is_file() or dst.stat().st_size!=end-start+1:
   for j in range(4):
    try:
     r=self.session.get(self.row['url'],headers={'Range':f'bytes={start}-{end}','If-Match':'"'+self.row['etag']+'"'},timeout=30)
     assert r.status_code==206 and r.headers['Content-Range']==f'bytes {start}-{end}/{self.size}' and r.headers['ETag'].strip('"')==self.row['etag']
     assert len(r.content)==end-start+1
     dst.write_bytes(r.content)
     break
    except Exception as e:
     if j>=3:raise
     time.sleep(2**j)
  return dst.read_bytes()
 def readinto(self,b):
  if self.p>=self.size:return 0
  stop=min(self.p+len(b),self.size)
  filled=0
  while self.p<stop:
   i=self.p//self.step; chunk=self.getchunk(i)
   fr=self.p%self.step;nbytes=min(stop-self.p,len(chunk)-fr)
   b[filled:filled+nbytes]=chunk[fr:fr+nbytes]
   self.p+=nbytes;filled+=nbytes
  return filled
 def audit(self):
  with open('fuente_espacial.tsv','w',encoding='utf-8',newline='') as f:
   writer=csv.writer(f,delimiter='\t')
   writer.writerow(['url','etag','bytes_totales','rango_inicio','bytes','sha256_rango'])
   for name in sorted(self.root.iterdir(),key=lambda x:int(x.name)):
    writer.writerow([self.row['url'],self.row['etag'],self.size,int(name.name)*self.step,name.stat().st_size,hashlib.sha256(name.read_bytes()).hexdigest()])
def readcol(obs,key):
 a=obs[key]
 if isinstance(a,h5py.Group):
  cats=a['categories']
  if cats.dtype.kind in 'SO':cats=cats.asstr()[:]
  else:cats=cats[:]
  return pd.Categorical.from_codes(a['codes'][:],categories=cats)
 if a.dtype.kind in 'SO':return a.asstr()[:]
 return a[:]
if __name__=='__main__':
 R=Parcial(s)
 with h5py.File(R,'r') as f:
  obs=f['obs']
  print('obs',list(obs.keys()),'var',list(f['var'].keys()),'obsm',list(f['obsm'].keys()),'uns',list(f['uns'].keys()),flush=True)
  for key in ['Donor ID','Class','Subclass','Supertype','Layer','Section','Brain Region','Donor','Specimen','class','subclass','donor_id','section']:
   if key in obs:
    x=pd.Series(readcol(obs,key))
    print(key,len(x),x.nunique(),x.isna().sum(),x.value_counts().head(24).to_dict() if 'donor' not in key.lower() else '',flush=True)
 R.audit()
 print(len(list(R.root.iterdir())))
