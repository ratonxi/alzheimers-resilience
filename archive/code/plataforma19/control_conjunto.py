from fuente_tiempo import *
from espacio import Parcial
from zipfile import ZipFile
from io import BytesIO
addr=url.replace('3_ESM.xlsx','6_ESM.zip')
def connect():
 h=requests.head(addr,timeout=12);h.raise_for_status()
 data={'url':addr,'etag':h.headers['ETag'].strip('"'),'bytes':int(h.headers['Content-Length']),'clave':addr.split('/')[-1]}
 R=Parcial(data)
 z=ZipFile(R)
 return R,z
if __name__=='__main__':
 R,z=connect()
 for k in z.infolist():
  if '__MAC' not in k.filename:print(k.filename,k.file_size)
