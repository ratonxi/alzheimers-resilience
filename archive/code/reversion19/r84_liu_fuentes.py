"""Solo ficheros procesados y públicos del MIT. No se piden datos individuales de Synapse."""
from colab88_atlas_liu import *
from pathlib import Path
from urllib.parse import unquote
import sys,time,csv,hashlib
LOC=Path('genetica88/atlas_liu')
def catalog():
    for mask in ['03_*','06_*__*','08_*__*','09_*__*']:
        for f in sorted(LOC.glob(mask+'.html')):
            d=DirURL();d.feed(f.read_text())
            prefix='/'.join(f.stem.split('__'))+'/'
            assert prefix.startswith(('03_','06_','08_','09_'))
            for tag in d.links:
                k=unquote(tag)
                if k.startswith('All.')or 'All_cCRE' in k:continue
                if not k.endswith(('.tsv','.bed')):
                    print('Fuera de tabla',prefix,k,flush=True)
                    continue
                assert re.fullmatch('[a-zA-Z0-9._() +-]+',k) and '..'not in k
                yield prefix,k,base+prefix+tag
def sha(f):
    with f.open('rb') as h:return hashlib.file_digest(h,'sha256').hexdigest()
def get_one(url,path):
    path.parent.mkdir(exist_ok=True,parents=True)
    if path.exists():return
    tmp=path.with_suffix(path.suffix+'.bajando')
    for j in range(4):
        try:
            with s.get(url,timeout=(20,90),stream=True)as r:
                r.raise_for_status()
                assert r.url.startswith(base)
                n=int(r.headers.get('Content-Length',0))
                assert n<160<<20,(path,n)
                with tmp.open('wb')as f:
                    for part in r.iter_content(262144):
                        assert f.tell()+len(part)<160<<20
                        f.write(part)
                assert tmp.stat().st_size>0 and (not n or r.headers.get('Content-Encoding') or n==tmp.stat().st_size)
                with tmp.open('rb')as f:assert b'<'not in f.read(70)
                assert not path.exists()
                tmp.rename(path)
                return
        except Exception as e:
            print('Reintento',path.name,j,type(e).__name__,str(e)[:114],flush=True)
            if j==3:raise
            if isinstance(e,requests.HTTPError)and e.response.status_code==429:
                time.sleep(max(60,int(e.response.headers.get('Retry-After','60'))))
            else:time.sleep(5+10*j)
def all0():
    selected=list(catalog())
    assert len(set(t[2]for t in selected))==len(selected)
    print('Universo',len(selected),[k for p,k,u in selected if p.startswith('03')and not k.startswith(('Inh','Exc','Ast','Mic','OPC','Oli'))],flush=True)
    results=[]
    for i,(p,k,url) in enumerate(selected):
        path=LOC/p/k
        get_one(url,path)
        results.append(dict(carpeta=p,archivo=k,url=url,bytes=path.stat().st_size,sha256=sha(path)))
        if i%20==0:print(i,p,k,flush=True)
    out=Path('d84/res/r84_liu_fuentes.tsv')
    if not out.exists():
        with out.open('x',encoding='utf-8',newline='')as f:
            w=csv.DictWriter(f,fieldnames=list(results[0]),delimiter='\t',lineterminator='\n')
            w.writeheader();w.writerows(results)
    with out.open()as f:
        assert list(csv.DictReader(f,delimiter='\t'))==[{k:str(v)for k,v in x.items()}for x in results]
    print('Fuentes verificadas',len(results),sum(x['bytes']for x in results),flush=True)
if __name__=='__main__':all0()
