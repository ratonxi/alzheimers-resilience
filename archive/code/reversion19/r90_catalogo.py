"""Catálogo de suplementos públicos. Revisar versiones antes de traer tablas."""
from pathlib import Path
import json,re,hashlib,time,requests,os,urllib.parse,datetime,gzip,sys
ROOT90=Path('activacion90')
OUT90=Path('res')
GEOBASE='https://ftp.ncbi.nlm.nih.gov/geo/series/'
DRYBASE='https://datadryad.org/api/v2'
DRYID='doi:10.5061/dryad.0zpc8677w'
def hexdig(p,alg='sha256'):
    with open(p,'rb')as f:return hashlib.file_digest(f,alg).hexdigest()
def getmeta(url,name,limit=9<<20):
    assert re.fullmatch('[A-Za-z0-9._-]+',name)
    p=ROOT90/'catalogos'/name
    p.parent.mkdir(parents=True,exist_ok=True)
    tag=p.with_suffix(p.suffix+'.origen.json')
    if not p.exists():
        r=requests.get(url,timeout=(20,60),headers={'Accept':'application/json' if name.endswith('.json')else '*/*'})
        print('HTTP',name,r.status_code,len(r.content),flush=True)
        r.raise_for_status()
        assert 0<len(r.content)<=limit
        if name.endswith('.json'):json.loads(r.content)
        p.write_bytes(r.content)
        rec=dict(url=url,captura=datetime.datetime.now(datetime.timezone.utc).isoformat(),bytes=len(r.content),sha256=hexdig(p))
        tag.write_text(json.dumps(rec))
        time.sleep(.55)
    data=json.loads(tag.read_bytes())
    assert data['url']==url and hexdig(p)==data['sha256']
    return p.read_bytes()
def dryset():
    url=DRYBASE+'/datasets/'+urllib.parse.quote(DRYID,safe='')
    meta=json.loads(getmeta(url,'dryad.json'))
    assert meta['identifier']==DRYID
    print('Dryad',meta.get('title'),meta.get('license'),meta.get('versionNumber'),meta.get('publicationDate'),list(meta.get('_links',{})),flush=True)
    h=meta['_links']['stash:versions']['href']
    assert h.startswith('/api/v2/')
    v=json.loads(getmeta('https://datadryad.org'+h,'dryad_versions.json'))
    print('Versiones',v['total'],list(v['_embedded']),flush=True)
    for z in v['_embedded']['stash:versions']:
        print('Versión',z['versionNumber'],z.get('versionStatus'),z.get('publicationDate'),list(z['_links']),flush=True)
        link=z['_links']['stash:files']['href']
        assert link.startswith('/api/v2/')
        data=json.loads(getmeta('https://datadryad.org'+link,'dryad_v'+str(z['versionNumber'])+'.json'))
        arr=data['_embedded']['stash:files']
        print('Documentos',data['total'],len(arr),list(arr[0].keys()),flush=True)
        print([(a['path'][:38],a['size'])for a in arr][:21],flush=True)
def geourl(n):
    code='GSE'+str(int(n))
    return GEOBASE+code[:-3]+'nnn/'+code+'/'
def geodir(n):
    b=geourl(n)
    data=getmeta(b+'suppl/',str(n)+'_suppl.html').decode()
    files=[t for t in re.findall(r'href="([^"]+)"',data)if t.startswith('GSE')]
    print(n,len(files),[urllib.parse.unquote(f)for f in files][:16],flush=True)
if __name__=='__main__':
    for action in sys.argv[1:]:
        try:
            if action=='dryad':dryset()
            else:geodir(int(action))
        except Exception as e:
            print(action,type(e).__name__,str(e)[:213],flush=True)
