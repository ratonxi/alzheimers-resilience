"""Reproducir las auditorías y los análisis de ARN.
Lee archivos de fuente presentes y comprueba su integridad. La descarga es opcional, con --download.
Utiliza tablas de anotaciones congeladas en la carpeta paneles.
"""
from pathlib import Path
import argparse, csv, gzip, hashlib, io, json, shutil
import requests
import pandas as pd,numpy as np
from auditar_arn import run
from auditar_versiones import versions
import pares_arn, arn_global, arn_firma, arn_cotejo, arn_neuronas
BASE=Path(__file__).parent
def check(path,h):
 return path.exists() and hashlib.sha256(path.read_bytes()).hexdigest()==h
def obtain(base,download):
 with (BASE/'fuentes_ARN.tsv').open('rt',encoding='utf-8-sig',newline='') as f:items=list(csv.DictReader(f,delimiter='\t'))
 for row in items:
  file=row['fichero'];assert Path(file).name==file
  dst=base/file
  other=base/('PMC11309398__'+file) if file.startswith('pgen.') else dst
  h=row['sha256']
  if check(dst,h) or check(other,h):continue
  if dst.exists():raise ValueError('Ya existe una versión con otra huella de '+file)
  if not download:raise FileNotFoundError(file)
  url=row['origen'];assert url.startswith('https://')
  length=int(row['bytes']);temp=base/(file+'.partial')
  assert length<100_000_000
  for i in range(6):
   if temp.exists() and temp.stat().st_size==length and check(temp,h):break
   ini=temp.stat().st_size if temp.exists() else 0
   try:
    with requests.get(url,timeout=(35,65),headers={'Range':f'bytes={ini}-','Accept-Encoding':'identity'},stream=True) as resp:
     resp.raise_for_status()
     if resp.status_code==206:assert resp.headers['Content-Range'].startswith(f'bytes {ini}-')
     with temp.open('ab' if resp.status_code==206 else 'wb') as w:
      for s in resp.iter_content(2**16):
       w.write(s);assert w.tell()<=length
   except requests.RequestException as err:
    if i>=5:raise
  if not check(temp,h):raise ValueError('Verificar versión de '+file)
  temp.replace(dst)
  print('Verificado',file,flush=True)
def full(src,dest,download=False):
 dest.mkdir(exist_ok=True,parents=True);src.mkdir(exist_ok=True,parents=True)
 obtain(src,download)
 for name in ['arn_elm_ref.tsv','arn_mito.tsv','arn_sondas.tsv']:
  path=BASE/'paneles'/name
  shutil.copyfile(path,dest/name)
 print('Suplementos',flush=True)
 run(src,dest)
 pares_arn.test_est();arn_global.validate()
 print('Versiones',flush=True)
 pares_arn.write(versions(src),dest/'arn_versiones.tsv')
 for k,tag in [(31,'arn'),(29,'arn29')]:
  a,b,t,w,c,f,h=pares_arn.extract(src,k)
  data=(a,b.values,t.values,w.values,c,f,h)
  pares_arn.run(data,dest,tag)
  arn_global.main(data,tag,dest,loo=k==31)
 print('Transferencia',flush=True)
 arn_firma.go(src,dest,data)
 arn_cotejo.compare_mice(src,dest)
 arn_cotejo.transfer(dest)
 arn_neuronas.run(src,dest)
 print('Terminado',flush=True)
if __name__=='__main__':
 arg=argparse.ArgumentParser(description=__doc__);arg.add_argument('directorio',type=Path);arg.add_argument('--out',type=Path,default=Path('resultados'));arg.add_argument('--download',action='store_true')
 opt=arg.parse_args();full(opt.directorio,opt.out,opt.download)
