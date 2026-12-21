"""Datos públicos de Catching y cols., publicación 10.1016/j.celrep.2026.117110, Zenodo versión 20834804."""
import hashlib,sys,ssl,urllib.request,urllib.error,time,shutil,csv,os,io,math,concurrent.futures as cf
from pathlib import Path
INDEX={
'TableS1_CohortDemographics.xlsx':(19500,'31d38e50ad600e58ec8327cb2ce8da19'),
'TableS2_NucleusCountandPercentagebyCohort.xlsx':(5283,'6708d1153c6fa545d3b507b562186d50'),
'TableS3.Significant_genes_and_peaks_age.xlsx':(186265,'5b6b49d4783e12a389b7b8e34b8ff334'),
'neuron_subtype.csv':(59761114,'7cd50e9413e4b675fc66fa012cdea8c6'),
'final_rna_data.h5ad':(18439154935,'f628b17aab355f80b912e3c715543cbd'),
'final_atac_data.h5ad':(14508702462,'b71589e0033e391e2fe97c1ae3928a7f')}
BASE='https://zenodo.org/api/records/20834804/files/'
CTX=ssl.create_default_context()
def require(z,why):
    if not z:raise ValueError(why)
def hashes(path):
    name=path.name.split('.descarga')[0]
    n,md=INDEX[name]
    require(path.stat().st_size==n,'Tamaño '+name)
    a=hashlib.sha256();b=hashlib.md5(usedforsecurity=False)
    with path.open('rb') as f:
        while part:=f.read(4<<20):
            a.update(part);b.update(part)
    require(b.hexdigest()==md,'Revisar descarga de '+name)
    return dict(archivo=name,bytes=n,md5=md,sha256=a.hexdigest(),origen=BASE+name+'/content')
def fetch(root,key,offline=False):
    p=root/key
    if p.exists():return hashes(p)
    if offline:raise FileNotFoundError(p)
    n,md=INDEX[key];src=BASE+key+'/content'
    aux=p.with_suffix(p.suffix+'.descarga')
    at=aux.stat().st_size if aux.exists()else 0
    require(at<=n,'Tamaño parcial inesperado')
    tic=time.monotonic();start=at;faults=0;stamp=tic
    while at<n:
        require(shutil.disk_usage(root).free>(n-at)+(9<<30),'Espacio libre insuficiente')
        last=min(n,at+(256<<20))-1
        req=urllib.request.Request(src,headers={'Range':f'bytes={at}-{last}','Accept-Encoding':'identity',
             'User-Agent':'Python urllib / independent research replication of published human PFC aggregates'})
        try:
            with urllib.request.urlopen(req,timeout=105,context=CTX)as r:
                if r.status==206:
                    require(r.headers['Content-Range']==f'bytes {at}-{last}/{n}','Rango incorrecto '+key)
                else:
                    require(r.status==200 and at==0,'No se puede continuar')
                    last=n-1
                require(r.headers.get('Content-Encoding','identity')=='identity','Codificación no prevista')
                with aux.open('ab') as out:
                    require(out.tell()==at,'Escritura externa')
                    while at<last+1:
                        v=r.read(min(1<<20,last+1-at))
                        if not v:raise IOError('Corte de red')
                        out.write(v);at+=len(v)
                        now=time.monotonic()
                        if now-stamp>55 or at==n:
                            print(key,f'{at/n:.2%}',round((at-start)/(now-tic)/(1<<20),2),'MiB/s',flush=True)
                            stamp=now
            faults=0
        except urllib.error.HTTPError as ex:
            if ex.code not in (408,429,500,502,503,504):raise
            faults+=1
            if faults>8:raise
            print('Estado',ex.code,key,flush=True)
            wait=ex.headers.get('Retry-After','60')
            time.sleep(max(int(wait)if wait.isdigit()else 60,10*faults))
        except (OSError,TimeoutError)as ex:
            faults+=1
            if faults>6:raise
            print('Interrupción',type(ex).__name__,key,at,flush=True)
            time.sleep(3*faults)
        at=aux.stat().st_size if aux.exists()else 0
    obj=hashes(aux)
    require(not p.exists(),'Ya existe el definitivo')
    aux.rename(p)
    print('Verificado',key,obj['sha256'],flush=True)
    return obj
def run(root,offline=False):
    root.mkdir(exist_ok=True,parents=True)
    require(shutil.disk_usage(root).free>sum(n for k,(n,m)in INDEX.items()if not (root/k).exists())+(10<<30),'Espacio insuficiente')
    with cf.ThreadPoolExecutor(2)as pool:
        rows=list(pool.map(lambda k:fetch(root,k,offline),INDEX))
    b=io.StringIO()
    w=csv.DictWriter(b,fieldnames=list(rows[0]),delimiter='\t',lineterminator='\n')
    w.writeheader();w.writerows(rows)
    dest=root/'r84_origen.tsv';value=b.getvalue().encode()
    if dest.exists():require(dest.read_bytes()==value,'Origen previo')
    else:dest.write_bytes(value)
    print('Verificación total',len(rows),sum(r['bytes']for r in rows),flush=True)
if __name__=='__main__':run(Path(sys.argv[1]),'--sin-red'in sys.argv)
