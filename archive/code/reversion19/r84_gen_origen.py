"""Recuperar estadísticas agregadas y referencias genómicas públicas, verificando los archivos."""
from pathlib import Path
import numpy as np,pandas as pd,sys,hashlib,gzip,os,shutil,time,requests
from concurrent.futures import ThreadPoolExecutor,as_completed
from urllib.parse import quote
from r84_diseno import emit
G=Path('genetica88')
SRC=G/'materia'
def hash0(p,algo):
    with p.open('rb') as f:return hashlib.file_digest(f,algo).hexdigest()
def getfile(data):
    loc,url,size,md5,sha=data
    p=SRC/loc
    assert p.resolve().is_relative_to(SRC.resolve())and md5 and len(md5)==32
    p.parent.mkdir(parents=True,exist_ok=True)
    for i in range(5):
        try:
            if not p.exists():
                tmp=p.with_suffix(p.suffix+'.tmp')
                with requests.get(url,timeout=(35,180),stream=True)as r:
                    r.raise_for_status()
                    assert r.url.startswith('https://')
                    with tmp.open('wb')as f:
                        for b in r.iter_content(2**19):
                            f.write(b)
                            if size:assert f.tell()<=size,'Más bytes de los indicados'
                if size:assert tmp.stat().st_size==size,'Tamaño distinto'
                assert hash0(tmp,'md5')==md5,'MD5'
                if sha:assert hash0(tmp,'sha256')==sha,'SHA256'
                tmp.replace(p)
            h=hash0(p,'sha256')
            assert (not size or p.stat().st_size==size)and hash0(p,'md5')==md5 and(not sha or h==sha)
            return dict(ruta=loc,url=url,bytes=p.stat().st_size,md5=md5,sha256=h)
        except Exception as e:
            print('Reintento',loc,i,type(e).__name__,str(e).split(' for url')[0][:115],flush=True)
            if i>=4:raise
            time.sleep(3*(i+1))
def tasks(which):
    if which=='gwas':
        data=pd.read_csv(G/'origen_gwas.tsv',sep='\t')
        return [('gwas/'+r.archivo,r.url,r.bytes,r.MD5_NIAGADS,r.SHA256)for r in data.itertuples()]
    if which=='mapas':
        out=[]
        for a,b in [('hg38','Hg19'),('hg19','Hg38')]:
            prefix='https://hgdownload.soe.ucsc.edu/goldenPath/'+a+'/liftOver/'
            req=requests.get(prefix+'md5sum.txt',timeout=50)
            if req.status_code==404:req=requests.get(prefix+'md5sum.txt.gz',timeout=50)
            req.raise_for_status()
            name=a+'To'+b+'.over.chain.gz'
            words=gzip.decompress(req.content).decode() if req.content[:2]==b'\x1f\x8b'else req.text
            digest=next(row.split()[0]for row in words.splitlines()if row.split() and row.split()[-1].endswith(name))
            out.append(('mapas/'+name,prefix+name,0,digest,None))
        return out
    idx=dict(cis=14908182,estratos=16051904)[which]
    url='https://zenodo.org/api/records/'+str(idx)+'/files/'
    s=pd.read_csv(G/('fuente_'+str(idx)+'.tsv'),sep='\t')
    q=[(which+'/'+r.fichero,url+quote(r.fichero)+'/content',int(r.bytes),r.checksum.split(':')[-1],None)for r in s.itertuples()if '_top_assoc.'in r.fichero]
    assert len(q)==(36 if which=='cis'else 24)
    return q
def group(label):
    files=tasks(label)
    print(label,len(files),flush=True)
    done=[];fail=[]
    with ThreadPoolExecutor(max_workers=2)as pool:
        for fut in as_completed({pool.submit(getfile,t)for t in files}):
            try:
                notice=fut.result()
                done.append(notice)
                print(label,len(done),notice['ruta'],notice['bytes'],flush=True)
            except Exception as e:
                fail.append([type(e).__name__,str(e)[:85]])
    if fail:
        print('Fallos',label,len(fail),fail[:3],flush=True)
        return False
    done=sorted(done,key=lambda r:r['ruta'])
    emit(Path('d84/res'),'gen_fuentes_'+label,done)
    if label in ['cis','estratos']:
        with gzip.open(SRC/done[0]['ruta'],'rt')as f:print('Campos',f.readline().strip()[:742],flush=True)
    return True
if __name__=='__main__':
    ok=[]
    for label in sys.argv[1:]:
        try:ok.append(group(label))
        except Exception as e:
            print('Fallo en',label,type(e).__name__,str(e)[:120],flush=True);ok.append(False)
    if not all(ok):sys.exit(1)
