"""Reanálisis desde matrices públicas de GEO, independiente de la clasificación de neuronas.
Python 3.11+, NumPy 1.26+, pandas 2+, h5py 3.10+, SciPy 1.12+. Véase LEEME.md.
Solo imprime y guarda resúmenes entre personas. Los recuentos públicos se leen localmente.
"""
from pathlib import Path
import argparse, csv, gzip, hashlib, io, itertools, math, os, re, tarfile, urllib.request
import numpy as np
import pandas as pd
import h5py
from scipy import sparse
import signos_exactos as se
HERE=Path(__file__).resolve().parent
FTP='https://ftp.ncbi.nlm.nih.gov/geo/'
FILES=[
 ('series/GSE129nnn/GSE129308/suppl/GSE129308_RAW.tar','dcd8ffee06d71c50f30e04b1aa7a6658dfc9a359e3a53b4e59f0f8afeabe9e0a'),
 ('series/GSE129nnn/GSE129308/matrix/GSE129308_series_matrix.txt.gz','1674049534ccbfd183de55d0631fb5804176f200dc6240695f880702a5fa8dca'),
 ('series/GSE4nnn/GSE4757/matrix/GSE4757_series_matrix.txt.gz','80c61f909d4be17ca367938caf218c705c7f52931629426a400d8d043066899a'),
 ('platforms/GPLnnn/GPL570/annot/GPL570.annot.gz','d7cd44352127b1e34f3a720ebea86093ef255a38f1612a85a2962b71bde8f394'),
 ('series/GSE226nnn/GSE226901/matrix/GSE226901_series_matrix.txt.gz','3d685fe6049ea220b5c48970c432455cfb6993927930b6ce3bedbf07a40b8fa6'),
 ('series/GSE226nnn/GSE226901/suppl/GSE226901_counts.txt.gz','ab87d60832184dadf41ae349d2f84e58770bfbd3b0f745d1766f496d688a937f')]
MAP_HASH='79cf285412e285d0f6512b8d7b75a28049cbe24676de3ffb755df94cfb05b8e3'
def check(f,h):
    with open(f,'rb')as a:b=hashlib.file_digest(a,'sha256').hexdigest()
    if b!=h:raise ValueError(f'Ha cambiado {f.name}. SHA256 {b}. Revisar la fuente antes de seguir.')
    return f
def obtain(src,h,roots,online):
    name=src.split('/')[-1]
    for root in roots:
        p=root/name
        if p.is_file():return check(p,h)
    if not online:raise FileNotFoundError(name+'. Para descargar, indicar --descargar.')
    p=roots[0]/name;p.parent.mkdir(parents=True,exist_ok=True)
    t=p.with_name(name+'.parcial')
    print('Descarga',name,flush=True)
    with urllib.request.urlopen(FTP+src,timeout=180)as r,t.open('xb')as w:
        while part:=r.read(1048576):
            w.write(part)
            if w.tell()>375_000_000:raise ValueError('Tamaño inesperado')
    check(t,h);t.replace(p)
    return p
def meta(f):
    ans={}
    with gzip.open(f,'rt',encoding='utf-8')as ar:
        for line in ar:
            if line.startswith('!series_matrix_table_begin'):break
            if line.startswith('!Sample_'):
                k,*v=next(csv.reader([line],delimiter='\t'))
                ans.setdefault(k[8:],[]).append(v)
    return ans
def read_ba(tar,mat,idx):
    # Reconstrucción de la matriz a partir de las 16 bibliotecas de casos con dos marcas.
    q=meta(mat)
    taken=[];out={};totals={}
    with tarfile.open(tar,'r:')as a:
        refs={m.name.split('_')[0]:m for m in a.getmembers()if m.isfile()and m.name.endswith('.h5')}
        for c,title in zip(q['geo_accession'][0],q['title'][0]):
            tag=re.fullmatch(r'(\d+)-(MAP2|AT8)',title)
            if not tag:continue
            who,lab=tag.groups()
            assert title in refs[c].name
            with h5py.File(io.BytesIO(a.extractfile(refs[c]).read()),'r')as h:
                root=h[next(iter(h))]
                nm=root['gene_names'if'gene_names'in root else 'features/name'].asstr()[:]
                count=sparse.csc_matrix((root['data'][:].astype(np.int64),root['indices'][:],root['indptr'][:]),shape=tuple(root['shape'][:]))
                count.sum_duplicates();count.eliminate_zeros()
                assert np.all(count.data>0)and count.shape[0]==len(nm)
                ref=pd.Series(np.arange(len(nm)),index=nm)
                rows=ref.loc[~ref.index.duplicated(keep=False)].loc[idx].values
                total=np.asarray(count.sum(axis=0)).ravel()
                mt=np.asarray(count[np.char.startswith(nm.astype(str),'MT-')].sum(axis=0)).ravel()
                good=(total>=1000)&(count.getnnz(axis=0)>=500)&(mt*20<total)
                assert good.sum()>=5
                ag=np.asarray(count[:,good].sum(axis=1)).ravel()
                assert ag.sum()==total[good].sum()
                key=(int(who),lab)
                assert key not in out
                out[key]=ag[rows];totals[key]=ag.sum();taken.append((lab,int(good.sum())))
    ids=sorted({x for x,l in out})
    assert len(out)==16 and len(ids)==8
    print('BA9 · ocho pares. Somas retenidos',dict(pd.DataFrame(taken).groupby(0)[1].sum().astype(int).items()),flush=True)
    def rates(lab):
        a=np.array([out[k,lab]for k in ids])
        s=np.array([totals[k,lab]for k in ids])[:,None]
        return a,np.log2((a+.5)/(s+1))
    a,x=rates('AT8');b,y=rates('MAP2')
    return np.where((a+b)>0,x-y,0.),a+b>0,(a*b)>0
def read_ec(mat,ann,idx):
    q=meta(mat)
    t=q['title'][0]
    assert len(t)==20
    key=lambda z:re.sub('[^0-9]','',z.split('_')[0])
    assert len(set(map(key,t)))==10
    for p,r in zip(t[::2],t[1::2]):
        assert 'normal'in p.lower()and 'tangle'in r.lower()and key(p)==key(r)
    def block(f,typ):
        with gzip.open(f,'rt',encoding='utf-8')as a:
            for l in a:
                if l.startswith('!'+typ+'_table_begin'):break
            return io.StringIO(a.read())
    x=pd.read_csv(block(mat,'series_matrix'),sep='\t',comment='!',index_col=0)
    assert list(x.columns)==q['geo_accession'][0] and x.shape==(54675,20)
    g=pd.read_csv(block(ann,'platform'),sep='\t',comment='!',quoting=3,index_col=0,usecols=['ID','Gene symbol'],dtype=str,keep_default_na=False).reindex(x.index)
    ok=g['Gene symbol'].str.fullmatch(r'[A-Za-z0-9][A-Za-z0-9.\-]*',na=False)
    y=np.log2(x.to_numpy())
    ref=np.sort(y,axis=0).mean(axis=1)
    # Normalizar cuantiles. Promedio de las posiciones empatadas.
    values=np.zeros_like(y)
    for k in range(y.shape[1]):
        order=y[:,k].argsort(kind='stable')
        z=y[order,k]
        starts=np.r_[0,np.flatnonzero(np.diff(z))+1]
        sizes=np.diff(np.r_[starts,len(z)])
        means=np.add.reduceat(ref,starts)/sizes
        values[order,k]=np.repeat(means,sizes)
    a=pd.DataFrame(values,index=x.index)[ok].groupby(g['Gene symbol'][ok]).median().loc[idx].to_numpy().T
    assert a.shape==(20,len(idx))
    d=a[1::2]-a[::2]
    print('Entorrinal · diez pares de neuronas capturadas por láser',flush=True)
    return d,np.ones_like(d,bool),np.ones_like(d,bool)
def read_stg(mat,cts,gm):
    q=meta(mat)
    ct=pd.read_csv(cts,sep='\t',index_col=0)
    assert ct.shape==(26998,58)and ct.index.is_unique
    labels=q['title'][0]
    kind=next(a for a in q['characteristics_ch1']if a[0].startswith('sample type: '))
    tag=pd.Series([v.split(': ',1)[1]for v in kind],index=labels).loc[ct.columns]
    dm=ct.loc[:,tag!='reference']
    assert dm.shape[1]==48
    use=dm.min(axis=1)>0
    base=np.log(dm.loc[use]).mean(axis=1).to_numpy()[:,None]
    denom=np.median(dm.loc[use].to_numpy()/np.exp(base),axis=0)
    z=pd.DataFrame(np.log2((dm.loc[gm.ensembl_stg].to_numpy()+.5)/denom),columns=dm.columns)
    cn=dm.loc[gm.ensembl_stg]
    def pick(cond):
        ix=tag.loc[tag=='GM_'+cond].index
        d={h.split('_')[0]:h for h in ix}
        assert len(d)==len(ix)==10
        keys=sorted(d);j=[d[t]for t in keys]
        return keys,z[j].values.T,cn[j].values.T
    i,x,a=pick('tangle');j,y,b=pick('far')
    assert i==j
    print('Temporal superior · diez pares, ovillo y entorno frente a zona distante',flush=True)
    return np.where(a+b>0,x-y,0.),a+b>0,(a*b)>0
def export(f,gross):
    f.to_csv(gross,sep='\t',index=False,lineterminator='\n',float_format='%.12g')
def summarize(tables,idx,root):
    wide=pd.DataFrame(index=idx)
    summary=[]
    for site,(x,seen,full)in zip(['BA9','EC','STG'],tables):
        n=x.shape[0]
        assert np.isfinite(x).all()
        wide[site+'_pares_informativos']=seen.sum(axis=0)
        wide[site+'_pares_completos']=full.sum(axis=0)
        wide[site+'_menos']=(x< -1.e-10).sum(axis=0)
        wide[site+'_mas']=(x>1.e-10).sum(axis=0)
        # Evitar atribuir a los pares vacíos una contribución al promedio de magnitudes.
        good=seen.sum(axis=0)>0
        y=np.divide(x.sum(axis=0),seen.sum(axis=0),where=good,out=np.full(len(idx),np.nan))
        wide[site+'_pct']=100*np.expm1(y*np.log(2))
    for k in ['empate','ambos','centro']:
        def select(w):
            z,have,both=w
            if k=='ambos':return np.where(both,z,0.)
            if k=='centro':
                med=np.nanmedian(np.where(have,z,np.nan),axis=1)
                return np.where(have,z-med[:,None],0.)
            return z
        d=np.vstack([select(t)for t in tables])
        assert d.shape==(28,17181)
        s,m=se.encode(d.T)
        exact=se.score(s,m,28)
        a=(d>1.e-10).sum(axis=0);b=(d< -1.e-10).sum(axis=0)
        # Comprobación separada del valor de cada prueba binomial con coeficientes enteros.
        expected=[min(2**28,sum(math.comb(int(l+r),i)for i in range(int(min(l,r))+1))<<(29-int(l+r)))for l,r in zip(a,b)]
        assert np.array_equal(exact,np.array(expected))
        wide[k+'_n']=a+b
        wide[k+'_mas']=a
        wide[k+'_menos']=b
        wide[k+'_p']=exact/(1<<28)
        j=idx.get_loc('RSRP1')
        limit=int(exact[j])
        key,perm=se.collect(s,m,28,limit)
        assert np.all(se.score(s[key],m[key],28,perm)<=limit)
        tail=len(np.unique(perm))*2
        on=idx[exact<=limit]
        print(k,'RSRP1',int(b[j]),'bajadas de',int(a[j]+b[j]),'tan extremos',len(on),'intercambios',tail,'de',1<<28,flush=True)
        summary.append(dict(analisis=k,genes=len(idx),umbral=limit,total=1<<28,extremos=len(on),genes_extremos='|'.join(on),intercambios=tail,p_global=tail/(1<<28)))
        assert b[j]==27 and a[j]==1 and limit==58
    out=wide.reset_index(names='gen').sort_values(['empate_p','gen'])
    print(wide.loc[['RSRP1','NRXN3','TYROBP','LONP1'],['BA9_pct','EC_pct','STG_pct','empate_menos','empate_mas']].round(4).to_string())
    root.mkdir(exist_ok=True,parents=True)
    export(out,root/'ovillos_sin_modelo.tsv')
    export(pd.DataFrame(summary),root/'ovillos_resumen.tsv')
    return out,summary
def audit(roots,online,output):
    if not __debug__:raise SystemExit('Ejecute Python sin la opcion -O para verificar las comprobaciones')
    gm=pd.read_csv(check(HERE/'r6_17181.tsv',MAP_HASH),sep='\t',keep_default_na=False)
    idx=pd.Index(gm.simbolo)
    assert len(idx)==17181 and idx.is_unique and gm.ensembl_stg.is_unique
    lib=[obtain(src,h,roots,online)for src,h in FILES]
    data=[read_ba(*lib[:2],idx),read_ec(*lib[2:4],idx),read_stg(*lib[4:],gm)]
    return summarize(data,idx,output)
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--entradas',nargs='+',type=Path,default=[HERE/'datos'])
    p.add_argument('--descargar',action='store_true',help='Obtener solo archivos que falten de NCBI GEO (unas 352 MB)')
    p.add_argument('--salida',type=Path,default=HERE/'recalculo')
    a=p.parse_args()
    se.tests()
    audit(a.entradas,a.descargar,a.salida)
