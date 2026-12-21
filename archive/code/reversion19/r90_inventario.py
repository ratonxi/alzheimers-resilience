"""Series GEO de Science 2026 con bibliotecas aportadas. Inventario antes de examinar los resultados."""
from r90_muestras import *
import tarfile,re,hashlib
SERIES=[286488,289515,289518,289522,289956]
def libraries(n):
    m=meta(n)
    assert ['42348686']in m['Series_pubmed_id']
    titles=m['Sample_title'][0];codes=m['Sample_geo_accession'][0]
    group={}
    for key,arr in m.items():
        if not key.startswith('Sample_supplementary_file'):continue
        for seq in arr:
            for t,c,k in zip(titles,codes,seq,strict=True):
                if k=='NONE':continue
                one=re.match(r'scARC library, group\s+(\d+),\s*([016])\s*hr(_ATAC|_GEX)?$',t,flags=re.I)
                assert one is not None,t
                grp=int(one[1]);hour=int(one[2])
                fname=k.split('/')[-1]
                assert k.startswith('ftp://ftp.ncbi.nlm.nih.gov/geo/samples/')and fname.endswith('.tar.gz')
                link=k.replace('ftp://','https://',1)
                row=dict(gse=n,dia=hour,grupo=grp,fichero=fname,url=link)
                if (grp,hour)in group:assert group[grp,hour]['url']==link
                else:group[grp,hour]=row
    assert group
    for g,h in group:assert all((g,i)in group for i in [0,1,6])
    return list(group.values())
def glimpse(u):
    r=requests.get(u,stream=True,headers={'Range':'bytes=0-524287'},timeout=(25,70))
    with r:
        r.raise_for_status()
        print('Estado',r.status_code,r.headers.get('Content-Range'),r.headers.get('Content-Length'))
        if r.status_code==206:
            import io
            b=r.content
            try:
                with tarfile.open(fileobj=io.BytesIO(b),mode='r|gz')as t:
                    for m in t:
                        print('Objeto',m.name.split('/')[-1],m.size,flush=True)
                        if m.size>1<<20:break
            except (tarfile.ReadError,EOFError)as e:print(type(e).__name__)
def census():
    for n in SERIES:
        try:
            seq=libraries(n)
            print(n,len(seq),'grupos',sorted(set(row['grupo']for row in seq)),flush=True)
            glimpse(seq[0]['url'])
        except Exception as e:print('CORREGIR',n,type(e).__name__,str(e).split('?')[0][:188],flush=True)
        time.sleep(2.)
def extra():
    terms=['neuron activation Duan','42348686[PMID]','Duan[Author] AND scARC','neuron activation context','neuron activation polygenic multiome']
    for ix,term in enumerate(terms):
        try:
            url='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=gds&retmode=json&retmax=60&term='+urllib.parse.quote('('+term+') AND gse[ETYP]')
            r=json.loads(getmeta(url,'entrez_maq'+str(ix)+'.json'))['esearchresult']
            print(ix,term,r.get('count'),r.get('idlist',[])[:20],r.get('errorlist'),flush=True)
        except Exception as e:print('ERROR',ix,type(e).__name__,flush=True)
if __name__=='__main__':
    census()
    extra()
