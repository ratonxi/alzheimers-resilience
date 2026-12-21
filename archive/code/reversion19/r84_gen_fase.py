"""Referencia de LD europea de fase 3. Extrae una sola región de GRCh37. Salida de correlaciones y frecuencias agregadas."""
from r84_gen_capas import *
from r84_gen_bloques import blocks
from r90_descarga import grab
import struct,gzip,hashlib,requests,time
LDP=G/'referencia18'
VCF='ALL.chr18.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz'
PANEL='integrated_call_samples_v3.20130502.ALL.panel'
BASE=[
    'https://1000genomes.s3.amazonaws.com/release/20130502/',
    'https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/',
    'https://ftp.ncbi.nlm.nih.gov/1000genomes/ftp/release/20130502/']
LOW=55464082-530000;HIGH=55464082+530000
def getsource():
    LDP.mkdir(exist_ok=True)
    tag=LDP/'catalogo.json'
    if tag.exists():return json.loads(tag.read_bytes())
    for i,base in enumerate(BASE):
        try:
            path=LDP/str(i)
            f=grab(base+PANEL,path/PANEL)
            ix=grab(base+VCF+'.tbi',path/(VCF+'.tbi'))
            assert f.stat().st_size>10000 and gzip.decompress(ix.read_bytes())[:4]==b'TBI\x01'
            with requests.get(base+VCF,headers={'Range':'bytes=0-65535','Accept-Encoding':'identity'},stream=True,timeout=70)as r:
                r.raise_for_status()
                if r.status_code!=206:continue
                tot=int(r.headers['Content-Range'].split('/')[-1]);etag=r.headers.get('ETag','')
                assert tot>10000000 and len(r.content)==65536
            src=dict(base=base,loc=i,bytes=tot,etag=etag,vcf=VCF,indice=hash0(ix,'sha256'),panel=hash0(f,'sha256'))
            tag.write_text(json.dumps(src))
            return src
        except (requests.RequestException,AssertionError,ValueError)as e:
            print('Fuente',i,type(e).__name__,flush=True)
    raise RuntimeError('No se pudo leer el panel público')
def region(src):
    f=LDP/str(src['loc'])/(VCF+'.tbi')
    assert hash0(f,'sha256')==src['indice']
    data=gzip.decompress(f.read_bytes())
    assert data[:4]==b'TBI\x01'
    nr,fmt,bgn,end,stop,meta,skip,ln=struct.unpack_from('<8i',data,4)
    chrom=data[36:36+ln].decode().rstrip('\0').split('\0')
    assert nr==len(chrom)and '18'in chrom and (fmt&65535)==2
    pos=36+ln
    linear=None
    for ch in chrom:
        nb=struct.unpack_from('<i',data,pos)[0];pos+=4
        for j in range(nb):
            no,m=struct.unpack_from('<Ii',data,pos)
            pos+=8+16*m
        n=struct.unpack_from('<i',data,pos)[0];pos+=4
        if ch=='18':linear=np.frombuffer(data,dtype='<u8',offset=pos,count=n).copy()
        pos+=8*n
    assert linear is not None
    a=int(linear[(LOW-1)//16384-1])>>16
    b=(int(linear[(HIGH-1)//16384+2])>>16)+65536
    assert 0<a<b<src['bytes'] and b-a<60<<20
    print('Intervalo BGZF',a,b,b-a,flush=True)
    return a,b
def segment(src,a,b):
    f=LDP/str(src['loc'])/(str(a)+'_'+str(b)+'.bgzf')
    if not f.exists():
        for j in range(3):
            try:
                with requests.get(src['base']+VCF,headers={'Range':f'bytes={a}-{b-1}','Accept-Encoding':'identity'},stream=True,timeout=(22,83))as r:
                    r.raise_for_status()
                    assert r.status_code==206 and r.headers['Content-Range']==f"bytes {a}-{b-1}/{src['bytes']}"
                    assert r.headers.get('ETag','')==src['etag']
                    vals=r.content
                    assert len(vals)==b-a
                    tmp=f.with_suffix('.nuevo');tmp.write_bytes(vals);tmp.rename(f)
                break
            except requests.RequestException:
                if j>=2:raise
                time.sleep(5+3*j)
    return body(f)[2]
def panel_data(src):
    p=LDP/str(src['loc'])/PANEL
    assert hash0(p,'sha256')==src['panel']
    t=p.read_text().splitlines()
    data=[s.split()[:3]for s in t if s.strip()]
    assert len(data)==2505
    info=pd.DataFrame(data[1:],columns=['label','pop','zona']).set_index('label')
    assert info.index.is_unique
    head=segment(src,0,131072)
    cols=next(r for r in head.splitlines()if r.startswith(b'#CHROM\t')).decode().split('\t')
    assert len(cols)==2513 and len(set(cols))==len(cols)
    q=info.loc[cols[9:]].reset_index(drop=True)
    assert q.zona.eq('EUR').sum()==503
    return q
def data18():
    src=getsource()
    labels=panel_data(src);a,b=region(src)
    raw=segment(src,a,b)
    lines=raw.split(b'\n')[1:-1]
    assert int(lines[0].split(b'\t',2)[1])<LOW<HIGH<int(lines[-1].split(b'\t',2)[1])
    sites=table('capas_18_sitios')
    leads=set(RS+EXTRA+['rs35925309','rs2663861','rs2850228','rs4530222','rs11661566'])
    priors=[]
    for sd in CH:
        p=G/'capas'/(key_for(sd)+'.parquet')
        d=pd.read_parquet(p,columns=['variant_id','chr37','b37','ref','alt','Allele','gen','recuperado','hebra'])
        y=d[d.gen.isin(GEN)&d.recuperado&d.chr37.eq(18)&d.hebra.eq(1)&d.b37.between(LOW,HIGH)].copy()
        priors.append(y[['variant_id','b37','ref','alt','Allele']])
    nt=pd.concat(priors,ignore_index=True).drop_duplicates()
    assert len(nt)>1000 and not nt.variant_id.duplicated().any()
    nt=nt.set_index('variant_id')
    assert nt.index.is_unique
    print('Elegibles',len(nt),len(lines),flush=True)
    # Phase 3 EBI contains '.' in the ID column. Join only unique exact GRCh37 position/REF/ALT matches.
    t=nt.reset_index().copy()
    unique=t[~t.duplicated(['b37','ref','alt'],keep=False)]
    rkey={(int(x.b37),x.ref,x.alt):x.variant_id for x in unique.itertuples()}
    gts=[];keep=[];summary=[];missing=[]
    for row in lines:
        chrom,pos,sid,ref,alt,qual,flt,info,fmt,vals=row.split(b'\t',9)
        assert chrom==b'18'
        if not LOW<=int(pos)<=HIGH:continue
        name=sid.decode()
        if name=='.':name=rkey.get((int(pos),ref.decode(),alt.decode()),'')
        if name not in nt.index:continue
        it=nt.loc[name]
        r=ref.decode();v=alt.decode()
        eq=int(pos)==int(it.b37)and it.ref==r and it.alt==v and it.Allele in [r,v]
        if name in leads:
            summary.append(dict(variant_id=name,b37=int(pos),referencia37=r,alternativo37=v,par=it.ref+'/'+it.alt,efecto=it.Allele,id_archivo=sid.decode(),coincide=eq))
        if not eq or v.count(',')or fmt!=b'GT'or flt!=b'PASS' or len(r)!=1 or len(v)!=1:
            missing.append(name);continue
        assert len(vals)==4*len(labels)-1
        z=np.frombuffer(vals+b'\t',dtype='uint8').reshape(-1,4)
        assert (z[:,1]==124).all()and(z[:,3]==9).all()
        w=z[:,::2]-48
        assert w.max()<=1
        h=w if it.Allele==v else 1-w
        gts.append(h)
        keep.append(name)
    assert len(set(keep))==len(keep)
    genes=nt.loc[keep].reset_index()
    haps=np.stack(gts,axis=0).astype(np.int8)
    print('Compatibles',len(genes),'de',len(nt),'Interés',sorted(leads&set(keep)),flush=True)
    assert set(RS)<=set(keep)
    assert haps.shape==(len(genes),2504,2)
    if not (LDP/'panel_dos.npz').exists():
        np.savez_compressed(LDP/'panel_dos.npz',hap=haps,rs=genes.variant_id.to_numpy(dtype=str),superp=labels.zona.to_numpy(dtype=str),pop=labels['pop'].to_numpy(dtype=str))
    with np.load(LDP/'panel_dos.npz',allow_pickle=False)as data:
        np.testing.assert_array_equal(data['hap'],haps)
        np.testing.assert_array_equal(data['rs'],genes.variant_id.to_numpy(dtype=str))
    paths=[LDP/str(src['loc'])/(str(x)+'_'+str(y)+'.bgzf')for x,y in [(0,131072),(a,b)]]
    src.update(inicio=a,fin=b,cabecera_sha256=hash0(paths[0],'sha256'),bloque_sha256=hash0(paths[1],'sha256'),
       candidatas=len(nt),compatibles=len(genes),referencia_total=len(labels),referencia_EUR=labels.zona.eq('EUR').sum())
    emit(OUT,'fase_18_fuente',[src])
    emit(OUT,'fase_18_cotejo',summary)
    print(pd.DataFrame(summary).to_string(index=False),flush=True)
if __name__=='__main__':data18()
