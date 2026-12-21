"""Copia local de los objetos públicos del atlas de Seattle. Verificar cada ETag multiparte."""
from r84_origen import CTX,urllib,hashlib,Path,require,shutil,time,os,sys,io,csv
from xml.etree import ElementTree as ET
API='https://sea-ad-single-cell-profiling.s3.amazonaws.com/Multiregion_2026/subclass_objects/'
SIZES={
'Pvalb_RNA':(10820486971,'42437d643d7c9e104c85e18c2774dcbd-1290'),
'Vip_RNA':(9163506033,'afd46728c40a385d814a8ad7d55e3ece-1093'),
'Lamp5_RNA':(3985248897,'239608648249786922ab7607948abd28-476'),
'Pvalb_ATAC':(4073000645,'45588363972aff92cd414a99089d97d8-486'),
'Vip_ATAC':(2861102913,'ba552e8e263748b892e6c3b81ec180a9-342'),
'Lamp5_ATAC':(1221102153,'e0bab30f037e384f6fa0a1194506bcf8-146'),
'Sst_RNA':(5015407942,'7d5fa153544adb5b8f8242b2ce4ceeed-598'),
'Sst_ATAC':(2196469080,'2ca2b4ef5d1fda9215ecd9ca9670f557-262')}
def file_name(k):
    cl,assay=k.split('_')
    txt='HIP_MEC_LEC_ITG_MTG_FI_STG_DFC_AnG_V1C'if assay=='RNA'else 'HIP_LEC_MTG_FI_DFC_AnG_V1C'
    ending='2026-06-22'if assay=='RNA'else'2026-12-08'
    return f'SEAAD_{cl}_{txt}_{assay}seq_final-nuclei.{ending}.h5ad'
def validate(k,path):
    size,tag=SIZES[k]
    require(path.stat().st_size==size,'Tamaño')
    m=hashlib.md5(usedforsecurity=False);h=hashlib.sha256();n=0
    with path.open('rb') as f:
        while b:=f.read(8<<20):
            h.update(b);m.update(hashlib.md5(b,usedforsecurity=False).digest());n+=1
    require(m.hexdigest()+'-'+str(n)==tag,'Verificación por bloques')
    return dict(tabla=k,archivo=file_name(k),bytes=size,etag=tag,sha256=h.hexdigest(),url=API+file_name(k))
def src(root,k):
    return (root.parent.parent/'resistencia_20261219'if k.startswith('Sst_')else root/'sea')/file_name(k)
def fetch(root,k,offline):
    name=file_name(k)
    final=src(root,k)
    if final.exists():return validate(k,final)
    if offline or k.startswith('Sst_'):raise FileNotFoundError(final)
    size,tag=SIZES[k]
    aux=final.with_suffix('.h5ad.descarga')
    url=API+name
    at=aux.stat().st_size if aux.exists()else 0
    require(at<=size,'Archivo parcial')
    mark=start=time.monotonic();base=at;faults=0
    while at<size:
        require(shutil.disk_usage(root).free>(size-at)+(15<<30),'Comprobar espacio libre antes de continuar')
        end=min(at+(128<<20),size)-1
        req=urllib.request.Request(url,headers={'Range':f'bytes={at}-{end}','If-Match':'"'+tag+'"','Accept-Encoding':'identity',
            'User-Agent':'Python urllib / secondary analysis of public SEA-AD nuclei'})
        try:
            with urllib.request.urlopen(req,timeout=85,context=CTX)as f:
                require(f.status==206 and f.headers.get('Content-Range')==f'bytes {at}-{end}/{size}'and
                    f.headers.get('ETag','').strip('"')==tag,'Respuesta o versión')
                require(f.headers.get('Content-Encoding','identity')=='identity','Codificación')
                with aux.open('ab') as t:
                    require(t.tell()==at,'Reanudación')
                    while at<end+1:
                        b=f.read(min(2<<20,end-at+1))
                        if not b:raise IOError('Archivo truncado')
                        t.write(b);at+=len(b)
                        now=time.monotonic()
                        if now-mark>90 or at==size:
                            print(k,f'{at/size:.1%}',round((at-base)/(now-start)/1048576,2),'MiB/s',flush=True)
                            mark=now
            faults=0
        except (urllib.error.HTTPError,OSError)as ex:
            if isinstance(ex,urllib.error.HTTPError)and ex.code not in [408,429,500,502,503,504]:raise
            faults+=1
            if faults>6:raise
            print('Conexión',k,type(ex).__name__,at,flush=True)
            wait=getattr(ex,'headers',None)
            retry=wait.get('Retry-After','')if wait is not None else''
            time.sleep(max(6*faults,int(retry)if retry.isdigit()else 0))
        at=aux.stat().st_size if aux.exists()else 0
    info=validate(k,aux)
    require(not final.exists(),'Se ha creado una segunda copia')
    aux.rename(final)
    return info
def main(root,offline):
    path=root/'sea'
    path.mkdir(exist_ok=True,parents=True)
    total=0
    for k in SIZES:
        p=src(root,k);a=p.with_suffix('.h5ad.descarga')
        if not p.exists():total+=SIZES[k][0]-(a.stat().st_size if a.exists()else 0)
    extra=sum(max(0,size-sum(p.stat().st_size for p in root.glob(name+'*')))for name,size in [
          ('final_rna_data.h5ad',18439154935),('final_atac_data.h5ad',14508702462)])
    require(shutil.disk_usage(root).free>total+extra+(15<<30),'Capacidad de almacenamiento')
    print('Pendiente',total,'reserva Zenodo',extra,flush=True)
    rows=[]
    for k in SIZES:
        print('Validando'if src(root,k).exists()else'Leyendo',k,flush=True)
        o=fetch(root,k,offline)
        rows.append(o)
        print(k,o['sha256'],flush=True)
    b=io.StringIO();w=csv.DictWriter(b,fieldnames=rows[0],delimiter='\t',lineterminator='\n')
    w.writeheader();w.writerows(rows)
    file=root/'res/r84_sea_fuentes.tsv'
    file.parent.mkdir(exist_ok=True,parents=True)
    if file.exists():require(file.read_bytes()==b.getvalue().encode(),'Huella distinta')
    else:file.write_bytes(b.getvalue().encode())
if __name__=='__main__':main(Path(sys.argv[1]),'--sin-red'in sys.argv)
