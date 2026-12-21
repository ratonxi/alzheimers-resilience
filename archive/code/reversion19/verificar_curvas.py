"""Comprobación mínima de tablas publicadas. Python 3.10+ y solo biblioteca estándar.
Si no se indica un XLSX local, descarga únicamente el suplemento identificado por su huella.
No abre Excel, no ejecuta macros, no recalcula fórmulas ni escribe archivos.
"""
from pathlib import Path
import urllib.request,sys,hashlib,zipfile,io,itertools
import xml.etree.ElementTree as ET
from decimal import Decimal
NOMBRE='10571_2026_1689_MOESM3_ESM.xlsx'
URL='https://static-content.springer.com/esm/art%3A10.1007%2Fs10571-026-01689-8/MediaObjects/'+NOMBRE
URL2='https://pmc-oa-opendata.s3.amazonaws.com/PMC12960918.1/'+NOMBRE
SHA='55554017f6bd8b5ce1a32869275d546db2587101c192f6f2f10f0955e39f2bf5'
def obtener(ruta=None):
 if ruta:
  data=Path(ruta).read_bytes()
 else:
  for loc in (URL,URL2):
   try:
    with urllib.request.urlopen(loc,timeout=45)as conn:data=conn.read(800000)
    if hashlib.sha256(data).hexdigest()==SHA:break
   except OSError:continue
  else:raise RuntimeError('No se ha podido verificar la copia remota. Indique un archivo local.')
 if hashlib.sha256(data).hexdigest()!=SHA:raise ValueError('Esta versión del fichero difiere de la comprobada.')
 return data
def letra(columna):
 r=''
 while columna:
  columna,c=divmod(columna-1,26)
  r=chr(65+c)+r
 return r
def abrir(data):
 with zipfile.ZipFile(io.BytesIO(data))as f:
  def xml(k):return ET.fromstring(f.read(k))
  nombres=xml('xl/workbook.xml').findall('.//{*}sheet')
  links={s.attrib['Id']:s.attrib['Target'] for s in xml('xl/_rels/workbook.xml.rels')}
  textos=[''.join(t.text or ''for t in s.iter()if t.tag.endswith('}t'))for s in xml('xl/sharedStrings.xml')]
  tabs={};formulas={}
  for n in ('Fig.6','Fig.7'):
   s=next(v for v in nombres if v.attrib['name']==n)
   uid=next(v for k,v in s.attrib.items()if k.endswith('}id'))
   hoja=links[uid];p=hoja.lstrip('/')if hoja.startswith('/')else 'xl/'+hoja
   t=xml(p);z={};qs={}
   for c in t.findall('.//{*}c'):
    adr=c.attrib['r'];v=c.find('{*}v');fo=c.find('{*}f')
    if fo is not None:qs[adr]=(fo.text,dict(fo.attrib))
    if v is not None and v.text is not None:
     z[adr]=textos[int(v.text)]if c.attrib.get('t')=='s'else v.text
   tabs[n]=z;formulas[n]=qs
 return tabs,formulas
def extraer(tabs):
 listas=[]
 for n in ['Fig.6','Fig.7']:
  u=tabs[n]
  for offset in ([0,85,170]if n=='Fig.6'else[0]):
   for ini in ([1,28]if n=='Fig.6'else[47,90]):
    tam=12 if n=='Fig.6'else 20
    h=letra(ini)
    nombre=u[h+str(1+offset)]
    assert 'fEPSP' in nombre
    for g in (0,1):
     j=ini+1+g*tam
     tr=u[letra(j)+str(2+offset)]
     assert tr in ('VEH','CCK-4','HT-267')
     for col in range(j,j+tam):
      c=letra(col)
      for k in range(60):assert int(u[h+str(24+offset+k)])==k+1
      datos=tuple(Decimal(u[c+str(24+offset+k)])for k in range(60))
      listas.append((n,nombre,tr,c,24+offset,datos))
 assert len(listas)==224
 return listas
def afin(a,b):
 # Ajustar la recta por mínimos cuadrados, en decimales usando solo sumas.
 n=len(a)
 v=sum(a)/n;z=sum(b)/n
 pend=sum((x-v)*(y-z)for x,y in zip(a,b))/sum((x-v)**2 for x in a)
 interc=z-pend*v
 return pend,interc,max(abs(y-x*pend-interc) for x,y in zip(a,b))
def rango(t,long):
 n,nm,br,c,row,vs=t
 return f'{n}!{c}{row+60-long}:{c}{row+59} [{nm.split("(")[-1].rstrip(")")}, {br}]'
def diagnostico(data):
 t,form=abrir(data)
 q=form['Fig.6']
 assert q['L109'][0]=='H109*1.002472'
 assert q['L109'][1]['ref']=='L109:L168'
 assert all(q['L'+str(j)][1]['si']==q['L109'][1]['si'] for j in range(109,169))
 err=max(abs(Decimal(t['Fig.6']['H'+str(j)])*Decimal('1.002472')-Decimal(t['Fig.6']['L'+str(j)]))for j in range(109,169))
 print('SHA256',SHA)
 print('Fórmula compartida',q['L109'],'error de la caché',float(err))
 v=extraer(t)
 for n in (60,10):
  out=[];used=set()
  for i,j in itertools.combinations(range(len(v)),2):
   a,b=v[i][-1][-n:],v[j][-1][-n:]
   if n==60:
    # Descartar en ocho puntos si ni una recta con margen ampliado es posible.
    u0,l0,z0=afin(a[::8],b[::8])
    if z0>Decimal('0.00001'):continue
   B,I,r=afin(a,b)
   if r<Decimal('0.000001'):
    out.append((rango(v[i],n),rango(v[j],n),a==b,float(B),float(I),float(r)))
    used.update((i,j))
  print(f'{n} instantes, {len(out)} pares, {len(used)} columnas, {sum(k[2]for k in out)} pares idénticos')
  if n==60:
   for a,b,eq,B,I,r in out:
    print(a,b,'iguales'if eq else f'pendiente {B:.11g}, constante {I:.11g}, residuo máximo {r:.4g}')
  assert (len(out),len(used))==((6,12)if n==60 else(52,77))
if __name__=='__main__':diagnostico(obtener(sys.argv[1]if len(sys.argv)>1 else None))
