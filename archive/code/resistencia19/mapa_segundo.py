from mapa_crudo import *
class Remote:
 def __init__(self,row):
  self.url=row.url;self.n=int(row.bytes);self.p=0
 def tell(self):return self.p
 def seekable(self):return True
 def seek(self,where,method=0):
  self.p=[0,self.p,self.n][method]+where;return self.p
 def read(self,n=-1):
  end=min(self.n,self.p+n) if n>=0 else self.n
  if self.p>=end:return b''
  r=requests.get(self.url,headers={'Range':f'bytes={self.p}-{end-1}','Accept-Encoding':'identity'},timeout=45)
  r.raise_for_status()
  assert r.status_code==206 and len(r.content)==end-self.p
  self.p=end;return r.content
if __name__=='__main__':
 t=read(R/'pmc_abierta.tsv')
 row=t[t.clave.str.contains('41467_2025_65350_MOESM6')].iloc[0]
 with zipfile.ZipFile(Remote(row)) as f,zipfile.ZipFile(NBB) as old:
  t=ET.fromstring(f.read('xl/workbook.xml')).findall('.//{*}sheet')
  for j,u in enumerate(t,1):
   a=f.getinfo(f'xl/worksheets/sheet{j}.xml')
   print(j,u.get('name'),a.file_size,a.compress_size,hex(a.CRC),a.CRC==old.getinfo(a.filename).CRC if a.filename in old.namelist() else '')
