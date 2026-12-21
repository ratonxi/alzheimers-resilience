"""Copia temporal en Colab de dos matrices procesadas, listadas por los autores como públicas en el MIT.
Se comprueban identidad HTTP, intervalos y longitud, se calcula SHA-256 y solo se exporta el manifiesto.
"""
from r84_liu_fuentes import *
import os,shutil,json,numpy as np
SIZE={'01':19652181617,'02':17798635367}
DB=LOC/'local'
def details(tag):
    f=next(LOC.glob(tag+'*.html'))
    d=DirURL();d.feed(f.read_text())
    assert len(d.links)==1 and d.links[0].endswith('.h5ad')
    url=base+f.stem+'/'+d.links[0]
    assert url.startswith(base+tag+'_')
    r=s.head(url,timeout=(15,35));r.raise_for_status()
    size=SIZE[tag]
    assert r.headers.get('Accept-Ranges')=='bytes'and int(r.headers['Content-Length'])==size
    elt=r.headers.get('ETag','')
    changed=r.headers.get('Last-Modified','')
    assert elt or changed
    return dict(tabla=tag,url=url,bytes=size,etag=elt,modificado=changed)
def fetch(tag):
    info=details(tag)
    DB.mkdir(parents=True,exist_ok=True)
    path=DB/(tag+'.h5ad')
    tmp=DB/(tag+'.h5ad.parte')
    spec=DB/(tag+'.json')
    if not spec.exists():
        assert not path.exists()and not tmp.exists()
        spec.write_text(json.dumps(info,sort_keys=True))
    assert json.loads(spec.read_text())==info
    n=SIZE[tag];tic=time.monotonic()
    if not path.exists():
        start=tmp.stat().st_size if tmp.exists()else 0
        assert start<=n and shutil.disk_usage(DB).free>n-start+(16<<30)
        step=128<<20
        print(tag,info,start,flush=True)
        for turn in range(600):
            at=tmp.stat().st_size if tmp.exists()else 0
            if at==n:break
            stop=min(at+step,n)
            headers={'Range':f'bytes={at}-{stop-1}','Accept-Encoding':'identity'}
            for j in range(5):
                try:
                    with s.get(info['url'],headers=headers,stream=True,timeout=(20,125))as r:
                        r.raise_for_status()
                        assert r.status_code==206 and r.headers['Content-Range']==f'bytes {at}-{stop-1}/{n}'
                        assert r.headers.get('ETag','')==info['etag'] and r.headers.get('Last-Modified','')==info['modificado']
                        with tmp.open('ab')as out:
                            assert out.tell()==at
                            for b in r.iter_content(2<<20):
                                assert out.tell()+len(b)<=stop
                                out.write(b)
                            assert out.tell()==stop
                    break
                except requests.RequestException as e:
                    print('Corte',type(e).__name__,j,str(e)[:165],flush=True)
                    if j>=4:raise
                    if isinstance(e,requests.HTTPError)and e.response.status_code==429:
                        time.sleep(max(60,int(e.response.headers.get('Retry-After','60'))))
                    elif isinstance(e,requests.HTTPError)and 400<=e.response.status_code<500:raise
                    else:time.sleep(3*(j+1))
                    if tmp.exists()and tmp.stat().st_size>at:break
            if turn%4==0 or stop==n:
                v=tmp.stat().st_size
                print(tag,turn,round(100*v/n,2),round((v-start)/(1<<20)/(time.monotonic()-tic),2),'MiB/s',flush=True)
        assert tmp.stat().st_size==n and details(tag)==info
        assert not path.exists()
        tmp.rename(path)
    assert path.stat().st_size==n
    import h5py
    with h5py.File(path,'r')as h:
        x=h['X'];shape=x.attrs['shape']
        assert np.array_equal(shape,[1217165,1010153]if tag=='01'else[2263395,36601])
        assert x.attrs['encoding-type']=='csr_matrix'and x['indptr'].shape[0]==shape[0]+1
        assert x['indptr'][0]==0 and x['indptr'][-1]==x['indices'].shape[0]==x['data'].shape[0]
        print('CSR',tag,shape,x['data'].dtype,x['data'].chunks,x['data'].shape,flush=True)
    info['sha256']=sha(path)
    print(tag,info['sha256'],flush=True)
    return info
if __name__=='__main__':
    import numpy as np
    for tag in sys.argv[1:]:
        assert tag in SIZE
        data=fetch(tag)
        out=Path('d84/res/r84_liu_matriz_'+tag+'.tsv')
        if not out.exists():
            with out.open('x',encoding='utf-8',newline='')as f:
                w=csv.DictWriter(f,fieldnames=list(data),delimiter='\t',lineterminator='\n');w.writeheader();w.writerow(data)
        with out.open()as f:assert list(csv.DictReader(f,delimiter='\t'))==[{k:str(v)for k,v in data.items()}]
