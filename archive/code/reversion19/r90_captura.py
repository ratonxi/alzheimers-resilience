"""Lectura acotada de archivos TAR.GZ de GEO. Solo objetos de cuentas y fragmentos de cromatina."""
from r90_inventario import *
import io
def cohort():
    recs=[v for n in SERIES for v in libraries(n)]
    assert len({r['url']for r in recs})==len(recs)==len(set((r['grupo'],r['dia'])for r in recs))==60
    return sorted(recs,key=lambda r:(SERIES.index(r['gse']),r['grupo'],r['dia']))
def prefix(row):
    return ROOT90/'multi'/('m%03d_t%d'%(row['grupo'],row['dia']))
def delivery(row):
    d=prefix(row);d.mkdir(exist_ok=True,parents=True)
    f=d/'fuente.tar.gz'
    log=d/'recepcion.json'
    if log.exists():
        r=json.loads(log.read_bytes())
        assert r['url']==row['url'] and r['fichero']==row['fichero']
        if f.exists():assert r['bytes']==f.stat().st_size and r['sha256']==hexdig(f)
        return r
    p=d/'transporte.partial'
    error=0;now=time.monotonic();last=now;ans=None
    a0=a=p.stat().st_size if p.exists()else 0
    zfile=d/'progreso.json'
    if a:
        assert zfile.is_file()
        src=json.loads(zfile.read_bytes())
        assert src['url']==row['url']
        ans=src['bytes']
    print('Entrada',d.name,row['gse'],a,flush=True)
    with requests.Session()as client:
        while ans is None or a<ans:
            if shutil.disk_usage(d).free<15<<30:raise RuntimeError('No quedan 15 GiB de reserva.')
            b=a+(248<<20)-1
            if ans is not None:b=min(b,ans-1)
            try:
                with client.get(row['url'],headers={'Range':f'bytes={a}-{b}','Accept-Encoding':'identity'},stream=True,timeout=(36,94))as r:
                    r.raise_for_status()
                    assert r.status_code==206,r.status_code
                    hdr=r.headers['Content-Range']
                    total=int(hdr.split('/')[-1]);b=min(b,total-1)
                    assert 0<total<23<<30 and hdr==f'bytes {a}-{b}/{total}'
                    if ans is None:
                        ans=total
                        zfile.write_text(json.dumps({'url':row['url'],'bytes':total,'etag':r.headers.get('ETag'),'last':r.headers.get('Last-Modified')}))
                    else:
                        src=json.loads(zfile.read_bytes())
                        assert total==ans and src['etag']==r.headers.get('ETag')and src['last']==r.headers.get('Last-Modified')
                    with p.open('ab')as out:
                        assert out.tell()==a
                        for blk in r.iter_content(2<<20):
                            out.write(blk);a+=len(blk)
                            s=time.monotonic()
                            if s-last>50 or a==ans:
                                print('Recibido',d.name,a,ans,round((a-a0)/(s-now)/1e6,2),'MB/s',flush=True)
                                last=s
                if a!=b+1:raise IOError('Corte de red')
                error=0
            except (requests.RequestException,IOError)as e:
                if isinstance(e,requests.HTTPError)and e.response.status_code not in (408,429,500,502,503,504):raise
                error+=1
                if error>6:raise
                print('Demora',d.name,error,type(e).__name__,flush=True)
                time.sleep(10+error*10)
                a=p.stat().st_size if p.exists()else 0
    assert a==ans and p.stat().st_size==ans
    r={**row,'bytes':ans,'sha256':hexdig(p),'hora':datetime.datetime.now(datetime.timezone.utc).isoformat()}
    p.rename(f);log.write_text(json.dumps(r))
    print('Verificado tamaño',d.name,r['sha256'],flush=True)
    return r
def choose(n):
    k=n.split('/')[-1]
    if k=='atac_fragments.tsv.gz':return 'frags.tsv.gz'
    if k=='atac_fragments.tsv.gz.tbi':return 'frags.tsv.gz.tbi'
    if k=='filtered_feature_bc_matrix.h5':return 'conteos.h5'
    if k=='per_barcode_metrics.csv':return 'metricas.csv'
    if k=='atac_peaks.bed':return 'picos.bed'
    if k=='summary.csv':return 'resumen.csv'
def inspect1(row):
    d=prefix(row)
    src=delivery(row)
    f=d/'fuente.tar.gz'
    assert f.exists()
    members=[]
    if (d/'tar.json').exists():return json.loads((d/'tar.json').read_text())
    with gzip.open(f,'rb')as pipe:
        with tarfile.open(fileobj=pipe,mode='r|',bufsize=2<<20)as t:
            for m in t:
                if m.isdir():continue
                assert m.isfile()
                k=choose(m.name)
                r=dict(nombre=m.name.split('/')[-1],bytes=m.size,destino=k)
                print('Archivo',d.name,r['nombre'][:70],m.size,k,flush=True)
                if k:
                    assert k not in [w['destino']for w in members]
                    path=d/k
                    tmp=path.with_suffix(path.suffix+'.nuevo')
                    h=hashlib.sha256()
                    with t.extractfile(m)as part,tmp.open('wb')as out:
                        for chunk in iter(lambda:part.read(2<<20),b''):
                            h.update(chunk);out.write(chunk)
                    assert tmp.stat().st_size==m.size
                    r['sha256']=h.hexdigest()
                    if path.exists():assert hexdig(path)==r['sha256']
                    tmp.replace(path)
                members.append(r)
        while pipe.read(2<<20):pass
    (d/'tar.json').write_text(json.dumps(members))
    return members
if __name__=='__main__':
    data=cohort()
    print('total',len(data))
    for arg in sys.argv[1:]:
        r=data[int(arg)]
        z=inspect1(r)
        print('Leído',prefix(r).name,[k['destino']for k in z if k['destino']],flush=True)
