"""Capturar únicamente los datos públicos procesados usados en el análisis de activación."""
from r90_catalogo import *
import zipfile,shutil,csv
def grab(url,p,num=0,sha='',md5=''):
    p.parent.mkdir(exist_ok=True,parents=True)
    tag=p.with_suffix(p.suffix+'.origen.json')
    if not p.exists():
        tmp=p.with_suffix(p.suffix+'.partial')
        for it in range(3):
            try:
                with requests.get(url,timeout=(25,110),stream=True)as r:
                    print('GET',p.name,r.status_code,r.headers.get('Content-Length'),flush=True)
                    r.raise_for_status()
                    if r.headers.get('Content-Type','').startswith('text/html'):raise ValueError('HTML')
                    with tmp.open('wb')as f:
                        for chunk in r.iter_content(2<<20):f.write(chunk)
                assert tmp.stat().st_size>0
                if num:assert tmp.stat().st_size==num
                if sha:assert hexdig(tmp)==sha
                if md5:assert hexdig(tmp,'md5')==md5
                if p.suffix=='.gz':
                    with gzip.open(tmp)as f:
                        while f.read(2<<20):pass
                if p.suffix=='.xlsx':
                    with zipfile.ZipFile(tmp)as z:assert z.testzip()is None
                rec=dict(url=url,captura=datetime.datetime.now(datetime.timezone.utc).isoformat(),bytes=tmp.stat().st_size,sha256=hexdig(tmp),md5=md5)
                tmp.rename(p)
                tag.write_text(json.dumps(rec))
                break
            except requests.HTTPError as e:
                if e.response.status_code<500 or it==2:raise
                time.sleep(8+it*6)
            except requests.RequestException:
                if it==2:raise
                time.sleep(8+it*6)
        time.sleep(1.05)
    data=json.loads(tag.read_bytes())
    assert data['url']==url and hexdig(p)==data['sha256']
    if num:assert p.stat().st_size==num
    if sha:assert sha==data['sha256']
    return p
def dryfiles():
    v=json.loads((ROOT90/'catalogos'/'dryad_v16.json').read_bytes())
    out={}
    for row in v['_embedded']['stash:files']:
        name=row['path']
        n=re.match('Table_S([0-9]+)',name)
        key='s'+n[1] if n else 'doc'if name=='README.md'else 'otros'
        assert key not in out
        href=row['_links']['stash:download']['href']
        assert re.fullmatch('/api/v2/files/[0-9]+/download',href)
        assert row['digestType']=='sha-256'
        link='/downloads/file_stream/'+href.split('/')[-2]
        site=getmeta('https://datadryad.org/dataset/doi%3A10.5061/dryad.0zpc8677w','dryad_landing.html').decode()
        assert ('href="'+link+'"')in site
        out[key]=('https://datadryad.org'+link,ROOT90/'dry16'/(key+Path(name).suffix),row['size'],row['digest'])
    return out
def fetchdry():
    files=dryfiles()
    for k in ['doc','s4','s6','s9','s20','s25','s12','s14','s19','s23','s24','s13','otros']:
        p=grab(*files[k]);print('Verificado',k,hexdig(p)[:12],flush=True)
def geofiles(n):
    b=geourl(n)
    data=getmeta(b+'suppl/',str(n)+'_suppl.html').decode()
    files=[t for t in re.findall(r'href="([^"]+)"',data)if t.startswith('GSE')]
    return [(b+'suppl/'+f,ROOT90/str(n)/urllib.parse.unquote(f))for f in files]
def fetchgeo(n):
    files=geofiles(n)
    for url,p in files:
        if p.name.endswith(('DifflExpr.tsv.gz','.fpkm.txt.gz','.bed.gz')):
            p=grab(url,p)
            with gzip.open(p,'rt')as f:h=f.readline().strip()
            print(n,p.name,len(h.split('\t')),h[:175],flush=True)
def inventory(n):
    b=geourl(n)
    u=geofiles(n)
    print(n,len(u),flush=True)
    for url,p in u:
        if p.name.endswith('_RAW.tar'):
            with requests.get(url,headers={'Range':'bytes=0-2047'},stream=True,timeout=60)as r:
                print(n,p.name,r.status_code,r.headers.get('Content-Range'),r.headers.get('Content-Length'),flush=True)
                if r.status_code==206:
                    c=r.raw.read(2048)
                    print(c[:90].strip(b'\x00'),c[124:136],flush=True)
    for suff in ['matrix/','soft/','miniml/']:
        s=getmeta(b+suff,str(n)+'_'+suff[:-1]+'.html').decode()
        print(n,suff,re.findall(r'href="(GSE[^"]+)"',s)[:7],flush=True)
if __name__=='__main__':
    for action in sys.argv[1:]:
        try:
            if action=='dryad':fetchdry()
            elif action.startswith('i'):inventory(int(action[1:]))
            else:fetchgeo(int(action))
        except Exception as e:
            print('ERROR',action,type(e).__name__,str(e).split('?')[0][:165],flush=True)
            if len(sys.argv)==2:raise
