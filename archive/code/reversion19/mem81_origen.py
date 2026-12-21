"""Lector de los 55 archivos públicos de mt4w8. Conserva los 49 archivos de datos solo localmente."""
import csv,hashlib,time,sys,os,re,shutil
import requests
from pathlib import Path
KEY='80cdcbeae777ec23f665c9c3f138642d8264733018f5524fb0a6010f43cc1986'
TABLE=Path(__file__).parent/'res'/'mem81_manifest.tsv'
def need(x,message):
    if not x:raise ValueError(message)
def read():
    need(hashlib.sha256(TABLE.read_bytes()).hexdigest()==KEY,'Catálogo')
    with TABLE.open(encoding='UTF8')as f:rows=list(csv.DictReader(f,delimiter='\t'))
    need(len(rows)==55 and len(set(k['sha256'] for k in rows))==55,'Repeticiones')
    return rows
def sha(p):
    with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def get(folder,row,offline=False):
    key=row['archivo']
    need(re.fullmatch(r'(?:Dynamic_hidden_states_exp[12]_[0-9]{1,2}\.mat|Fig_[A-Z_0-9]+\.m)',key),'Archivo desconocido')
    p=folder/(key if row['grupo']=='data'else key+'.txt')
    n=int(row['bytes'])
    if p.exists():
        need(p.stat().st_size==n and sha(p)==row['sha256'],'Caché '+key)
        return p
    if offline:raise FileNotFoundError(p)
    u=row['src']
    need(re.fullmatch('https://osf.io/download/[a-z0-9]+/',u),'Origen')
    tmp=p.with_suffix(p.suffix+'.parte')
    start=time.monotonic()
    for attempt in range(6):
        size=tmp.stat().st_size if tmp.exists()else 0
        if size==n:break
        need(size<n and shutil.disk_usage(folder).free>n+4*1024**3,'Tamaño o espacio insuficiente')
        headers={'Accept-Encoding':'identity'}
        if size:headers['Range']=f'bytes={size}-'
        try:
            with requests.get(u,headers=headers,stream=True,timeout=(22,73)) as r:
                if r.status_code in (401,403,404):raise ValueError(f'No está disponible públicamente {r.status_code}')
                if r.status_code==429:
                    time.sleep(max(15,min(float(r.headers.get('Retry-After',20)),120)))
                    continue
                r.raise_for_status()
                if r.status_code==200:size=0
                else:need(r.status_code==206 and r.headers['Content-Range'].startswith(f'bytes {size}-'),'Rango inesperado')
                with tmp.open('ab' if size else 'wb')as f:
                    for part in r.iter_content(1024**2):
                        need(f.tell()+len(part)<=n,'Tamaño excesivo')
                        f.write(part)
            if tmp.stat().st_size==n:break
        except (requests.RequestException,ConnectionError,TimeoutError) as e:
            print(key,'reintento',attempt+1,type(e).__name__,flush=True)
            time.sleep(2**attempt)
    need(tmp.is_file()and tmp.stat().st_size==n and sha(tmp)==row['sha256'],'Descarga incompleta '+key)
    os.replace(tmp,p)
    print(key,n,round(time.monotonic()-start,1),'s',flush=True)
    return p
def run(folder,mode='datos'):
    folder.mkdir(exist_ok=True,parents=True)
    rows=read()
    if mode=='solo1':rows=[k for k in rows if k['archivo'].endswith('_1.mat')]
    if mode=='datos':rows=[k for k in rows if k['grupo']=='data']
    if mode=='scripts':rows=[k for k in rows if k['grupo']=='scripts']
    for k in rows:get(folder,k,mode=='offline')
    print('Verificados',len(rows),sum(int(k['bytes'])for k in rows),flush=True)
if __name__=='__main__':run(Path(sys.argv[1]),*sys.argv[2:])
