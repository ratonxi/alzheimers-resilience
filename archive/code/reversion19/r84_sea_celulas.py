"""Lectura local por núcleo. Solo la tabla de verificación es comunicable."""
from r84_sea_origen import src,validate,require
from r84_seattle import SUB,GENES,load_all,clin,emit
from plataforma75.vcell.multioma import matrix,meta
from pathlib import Path
import numpy as np,pandas as pd,h5py,sys,hashlib,time,os
ACT='SST VGF RUNX2 RAB3B NRXN3 NRN1 SCG2 SCG3 FOS EGR1 FOSB JUNB ARC BDNF NPAS4 CREB1 BACH1 BAG3 HSPA1A HSPA1B MALAT1 GAPDH RBFOX3 PVALB VIP LAMP5 CCK TTR HES4 RPH3A SYT1 SYP NPTX2 GAD1 GAD2 SLC32A1 SLC17A7 IGF1R NR4A3'.split()
COLS=dict(key='sample_id',person='Donor ID',r='Brain Region',cl='Subclass',assay='method',
          sub='Supertype',load='load_name',batch='batch_vendor_name',u='Number of UMIs',
          g='Genes detected',failure='experiment_component_failed',mt='Fraction mitochondrial UMIs',
          dbl='Doublet score',ad='Overall AD neuropathological Change')
def sha(p):
    with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def chart(root):
    p=root/'res/r84_sea_control_seleccion.tsv'
    t=pd.read_csv(p,sep='\t',low_memory=False)
    require(len(t)==10000 and t.gen.notna().all(),'Panel de controles')
    return t.loc[t.posicion<=100]
def controls(root,cl):
    t=chart(root)
    return t[t.tipo.eq(cl)]
def subset(root,cl):
    return ACT+sorted(set(controls(root,cl).gen)-set(ACT))
def filename(root,cl):return root/'local'/(cl+'_UMI.parquet')
def retrieve(root,cl,columns=None):
    f=filename(root,cl)
    t=pd.read_csv(root/f'res/r84_sea_umi_{cl}.tsv',sep='\t')
    require(sha(f)==t.local_sha256.iat[0],'Cambio de tabla interna')
    return pd.read_parquet(f,columns=columns)
def metadata(f,cl):
    t=pd.DataFrame({k:meta(f,j)for k,j in COLS.items()})
    require(t.key.is_unique and t.key.notna().all(),'Clave de núcleo')
    require(t.cl.eq(cl).all() and t[['person','r','sub','assay','load','failure']].notna().all().all(),'Clase o metadatos')
    require(t.groupby('load',observed=True).person.nunique().max()==1 and t.groupby('load',observed=True).r.nunique().max()==1,'Identidad de biblioteca')
    people=clin()['Donor ID']
    require(people.is_unique and people.size==84,'Etiquetas de persona')
    t['id']=t.person.astype(str).map(pd.Series(people.index.to_numpy(),index=people))
    require(t.id.notna().all(),'Persona ausente de metadatos')
    t['pid']=pd.Index(sorted(people)).get_indexer(t.person)
    require(t.pid.min()>=0,'Cruce de participantes')
    for k in ['u','g']:
        v=t[k].to_numpy()
        require(np.array_equal(v,v.astype(np.int32)) and min(v)>=1,'Conteos válidos')
        t[k]=v.astype(np.int32)
    return t
def balance(t,cl,genes):
    sub=load_all(cl)
    results=[]
    for (r,tech),(q,d)in sub.items():
        w=t.loc[~t.failure&t.r.eq(r)&t.assay.eq(tech)]
        by=w.groupby('id',observed=True)
        a=by.size()
        require(set(a[a>=50].index)==set(q.index),'Soporte de origen '+cl+r)
        np.testing.assert_array_equal(a.loc[q.index],q.n)
        np.testing.assert_array_equal(by.u.sum().loc[q.index],q.suma_X)
        sums=w[['id']+genes].groupby('id',observed=True).sum().loc[q.index]
        np.testing.assert_array_equal(sums,d[genes])
        results.append(dict(tipo=cl,region=r,tecnica=tech,participantes=len(q),nucleos=int(q.n.sum()),
           genes=len(genes),comparaciones=sums.size,diferencias=0,umi=int(q.suma_X.sum())))
    return results
def extract(root,cl):
    require(cl in SUB,'Clase')
    k=cl+'_RNA'
    p=src(root,k)
    print('Verificando',p.name,flush=True)
    identity=validate(k,p)
    genes=subset(root,cl)
    require(len(genes)==len(set(genes)) and set(GENES).issubset(genes),'Lista')
    with h5py.File(p,'r',rdcc_nbytes=6<<20)as f:
        labels=pd.Index(f['var/index'].asstr()[:])
        keep=labels.get_indexer(genes)
        require(len(labels)==36601 and labels.is_unique and keep.min()>=0,'Catálogo de genes')
        t=metadata(f,cl)
        n=len(t)
        require(tuple(f['layers/UMIs'].attrs['shape'])==(n,len(labels)),'Dimensiones')
        require(np.array_equal(np.diff(f['layers/UMIs/indptr'][:]),t.g),'Genes detectados')
        print(cl,n,len(keep),'genes',flush=True)
        result=np.empty((n,len(keep)),dtype=np.uint16)
        start=time.monotonic();stamp=start
        for i in range(0,n,1600):
            j=min(n,i+1600)
            x=matrix(f,'layers/UMIs',i,j)
            require(x.has_canonical_format and np.all(x.data>0) and np.all(x.data==np.floor(x.data)),'Soporte CSR')
            np.testing.assert_array_equal(np.add.reduceat(x.data,x.indptr[:-1]),t.u.to_numpy()[i:j])
            y=x[:,keep].toarray()
            require(y.max()<=65535,'Ampliar enteros')
            result[i:j]=y
            now=time.monotonic()
            if now-stamp>80 or j==n:
                print(cl,j,'de',n,'en',round(now-start,1),flush=True);stamp=now
    t=pd.concat([t,pd.DataFrame(result,columns=genes)],axis=1)
    del result
    checks=balance(t,cl,genes)
    dest=filename(root,cl)
    dest.parent.mkdir(exist_ok=True,parents=True)
    t=t.drop(columns=['id','person'])
    if dest.exists():
        pd.testing.assert_frame_equal(pd.read_parquet(dest),t,check_exact=True,check_dtype=False,check_categorical=False)
    else:
        tmp=dest.with_suffix('.nuevo.parquet')
        t.to_parquet(tmp,index=False,compression='zstd')
        tmp.replace(dest)
    row=dict(tipo=cl,origen=identity['sha256'],local_sha256=sha(dest),nucleos=n,donantes=t.pid.nunique(),subtipos=t['sub'].nunique(),
              bibliotecas=t.load.nunique(),zonas=t.r.nunique(),con_fallo=t.failure.sum(),umi=t.u.sum(),genes=len(genes),
              con_runx2=t.RUNX2.gt(0).sum(),con_vgf=t.VGF.gt(0).sum(),juntos=(t.RUNX2.gt(0)&t.VGF.gt(0)).sum(),
              cruces=sum(i['comparaciones']for i in checks),problemas=0)
    emit(root/'res','sea_umi_'+cl,[row])
    emit(root/'res','sea_verifica_'+cl,checks)
    print(cl,n,row['con_vgf'],row['con_runx2'],row['juntos'],row['cruces'],flush=True)
if __name__=='__main__':
    for cl in sys.argv[2:]:extract(Path(sys.argv[1]),cl)
