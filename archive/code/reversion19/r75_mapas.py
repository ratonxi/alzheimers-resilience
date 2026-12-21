"""Lee intervalos públicos de SEA-AD con comprobación de objeto y de tramos HTTP."""
from pathlib import Path
import csv,hashlib,os,sys,io,requests,time,json,threading,operator
import pybigtools
from concurrent.futures import ThreadPoolExecutor
BASE='https://sea-ad-single-cell-profiling.s3.amazonaws.com/'
PIN='a7c2f445f8ae837d0bbd2b1f5311a8586aec0301df5506d976ce4781142af7d8'
def need(x,name):
    if not x:raise ValueError(name)
def sha(b):return hashlib.sha256(b).hexdigest()
def get(folder,key):
    p=folder/f'r75_{key}.tsv'
    if key=='publicos':need(sha(p.read_bytes())==PIN,'Listado de mapas distinto')
    with p.open(encoding='utf-8-sig',newline='')as f:return list(csv.DictReader(f,delimiter='\t'))
def put(path,rows):
    path.parent.mkdir(exist_ok=True,parents=True)
    b=io.StringIO()
    w=csv.DictWriter(b,fieldnames=rows[0],delimiter='\t',lineterminator='\n')
    w.writeheader();w.writerows(rows);data=b.getvalue().encode()
    if path.exists():need(path.read_bytes()==data,'Tabla anterior distinta '+path.name)
    else:
        suffix=path.with_suffix('.tmp')
        suffix.write_bytes(data);os.replace(suffix,path)
class Public(io.RawIOBase):
    def __init__(self,row,root,offline=False):
        self.row=row;self.offline=offline;self.session=requests.Session()
        self.id=row['zona']+'_'+row['clase']+'_'+row['etiqueta']
        self.length=int(row['bytes']);self.url=BASE+row['ruta'];self.etag='"'+row['etag']+'"'
        self.root=root/self.id;self.root.mkdir(exist_ok=True,parents=True)
        self.pos=0;self.block=128*1024;self.cache={};self.used={}
    def tell(self):return self.pos
    def readable(self):return True
    def seekable(self):return True
    def seek(self,offset,whence=0):
        pos=[0,self.pos,self.length][int(whence)]+operator.index(offset)
        need(pos>=0,'Desplazamiento negativo')
        self.pos=pos;return pos
    def blockdata(self,i):
        if i in self.cache:return self.cache[i]
        start=i*self.block;end=min(start+self.block,self.length)-1;size=end-start+1
        need(size>0,'Desplazamiento')
        p=self.root/f'{start}-{end}.bin';q=p.with_suffix('.sha256')
        if not (p.exists()and q.exists()):
            need(not self.offline,'No hay copia local del tramo')
            h={'Range':f'bytes={start}-{end}','Accept-Encoding':'identity','If-Match':self.etag}
            for repeat in range(5):
                try:
                    with self.session.get(self.url,headers=h,timeout=(12,35),stream=True)as r:
                        r.raise_for_status()
                        need(r.status_code==206 and r.headers['ETag']==self.etag,'Respuesta del depósito')
                        need(r.headers['Content-Range']==f'bytes {start}-{end}/{self.length}','Tramo')
                        data=r.content
                        need(len(data)==size,'Corte inesperado')
                    break
                except requests.RequestException:
                    if repeat==4:raise
                    time.sleep(2**repeat)
            tmp=p.with_suffix('.tmp');tmp.write_bytes(data);os.replace(tmp,p)
            tmp.write_text(sha(data),encoding='ascii');os.replace(tmp,q)
        else:data=p.read_bytes()
        v=sha(data);need(len(data)==size and q.read_text(encoding='ascii')==v,'Caché modificada')
        self.used[i]=dict(ruta=self.row['ruta'],inicio=start,fin=end+1,sha256=v)
        self.cache[i]=data;return data
    def read(self,n=-1):
        need(n>=0 and n<=5_000_000,'Petición de longitud no acotada')
        stop=min(self.pos+n,self.length);data=[]
        while self.pos<stop:
            i,j=divmod(self.pos,self.block)
            r=self.blockdata(i)[j:j+stop-self.pos]
            need(len(r)>0,'Fallo de lectura')
            data.append(r);self.pos+=len(r)
        return b''.join(data)
    def readinto(self,b):
        data=self.read(len(b));b[:len(data)]=data;return len(data)
    def close(self):
        self.session.close();super().close()
def ranges(g):
    t=int(g['tss']);start=min(t-6000,int(g['a']));end=max(t+6001,int(g['b']))
    need(end-start<50000,'Longitud anómala')
    return g['chrom'],start,end
def target(row):
    return row['clase']in ('Sst','Astro','Astrocyte','L23-IT','L2-3IT','Pvalb')

def which(g,row):
    return row['clase']=='Sst' or g['gen']in ('VGF','SST')
def extract(folder,root,row,offline=False):
    import numpy as np
    sig=[];parts=[]
    with Public(row,root/'trozos',offline=offline)as f:
        with pybigtools.open(f)as b:
            need(b.chroms('chr7')==159345973,'Ensamblaje')
            for g in get(folder,'genes_bw'):
                if not which(g,row):continue
                chrom,l,r=ranges(g)
                rec=list(b.records(chrom,l,r))
                last=l;y=np.full(r-l,np.nan,dtype=float)
                for low,high,v in rec:
                    need(l<=last<=low<high<=r and v>=0 and np.isfinite(v),'Intervalo inconsistente')
                    y[low-l:high-l]=v;last=high
                a=b.values(chrom,l,r,fillna=None)
                need(np.array_equal(a,y,equal_nan=True),'Rangos distintos')
                sig.append(dict(zona=row['zona'],clase=row['clase'],etiqueta=row['etiqueta'],gen=g['gen'],
                  chrom=chrom,inicio=l,fin=r,registros=len(rec),cubiertas=int(np.isfinite(y).sum()),integral=float(np.nansum(y)),
                  sha256=sha(np.ascontiguousarray(y,dtype='<f8').tobytes())))
        parts=[f.used[k] for k in sorted(f.used)]
        name=f.id
    put(root/'validacion'/f'{name}_areas.tsv',sig)
    put(root/'validacion'/f'{name}_bloques.tsv',parts)
    print(name,len(sig),len(parts),flush=True)
    return sig,parts
def download(folder,root,offline=False,n=4):
    selected=[r for r in get(folder,'publicos')if target(r)]
    need(len(selected)==32,'Tablas seleccionadas')
    with ThreadPoolExecutor(max_workers=n)as pool:
        results=list(pool.map(lambda row:extract(folder,root,row,offline),selected))
    put(root/'r75_mapas_areas.tsv',sum((s for s,p in results),[]))
    put(root/'r75_mapas_bloques.tsv',sum((p for s,p in results),[]))
if __name__=='__main__':
    download(Path(sys.argv[1]),Path(sys.argv[2]),'--sin-red'in sys.argv)
