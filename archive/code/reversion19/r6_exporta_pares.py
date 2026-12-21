from origenes import *
import numpy as np,pandas as pd,shutil,re,sys
BASE=D/'kit_pares';BASE.mkdir(exist_ok=True)
def write(file,s): (BASE/file).write_text(s.strip()+'\n',encoding='utf-8',newline='\n')
def lit(f):return (D/(f+'.py')).read_text(encoding='utf-8-sig')
def cut(f,a,b=None):
 src=lit(f);i=src.index(a)
 return src[i:src.index(b,i)if b else None]
def files():
 for p in (D/'signos_exactos.py',D/'pares_exactos.py',D/'esfera_pares.py',D/'auditar_ovillos.py',R/'r6_17181.tsv'):shutil.copyfile(p,BASE/p.name)
 ann=pd.read_csv(A/'res'/'panel.tsv',sep='\t')[['simbolo','Ensembl']]
 assert len(ann)==1490 and ann.simbolo.is_unique and ann.Ensembl.is_unique
 ann.to_csv(BASE/'panel.tsv',sep='\t',index=False,lineterminator='\n')
 model=[]
 for j in range(7):
  p=OLD/f'modelo_rna_{j}.npz'
  data={k:v for k,v in np.load(p,allow_pickle=False).items()if k in ['sel','mean','sd','W','b','U','d','cal']}
  assert len(data)==8 and all(v.dtype.kind in 'iuf'for v in data.values())
  assert data['U'].shape==(96,24) and data['W'].shape==(len(data['sel']),96)
  t=BASE/f'pesos_{j}.npz';np.savez_compressed(t,**data)
  model.append((j,digest(t)))
 d=lit('auditar_ovillos')
 s='''"""Lectura local de matrices y clasificación en memoria. Vea LEEME.md."""
from auditar_ovillos import *
HERE=Path(__file__).resolve().parent
from scipy.special import softmax,log_ndtr
from scipy.ndimage import gaussian_filter1d
from scipy import stats
from functools import lru_cache
import struct
import rdata
EXTRA=[
 ('series/GSE4nnn/GSE4757/suppl/GSE4757_RAW.tar','4138c02f2ae7fc57ffbe58c9e735281b3f8ae95cf7ab325b1ca6ba9456c0c600'),
 ('series/GSE4nnn/GSE4757/suppl/GSE4757_CelFilesTextFormat.tar.gz','ad9f8824710255371ed704a2999196957b775e889eae3a191093c9f2a6568232')]
BIO='https://bioconductor.org/packages/3.24/data/annotation/src/contrib/hgu133plus2probe_2.18.0.tar.gz'
BIOH='ac69f81034177b08b14d192ed1bc214968bc7f318c5047db06b1a71d4d37aff5'
def paths(roots,online,txt):
    # NCBI y el paquete de anotaciones de Bioconductor.
    base=[obtain(src,h,roots,online)for src,h in FILES+EXTRA[:1+int(txt)]]
    name=BIO.split('/')[-1]
    for root in roots:
        p=root/name
        if p.is_file():return base,check(p,BIOH)
    if not online:raise FileNotFoundError(name+'. Para descargar, indicar --descargar.')
    p=roots[0]/name;p.parent.mkdir(parents=True,exist_ok=True)
    t=p.with_name(name+'.parcial')
    with urllib.request.urlopen(BIO,timeout=180)as r,t.open('xb')as w:
        while part:=r.read(1048576):
            w.write(part)
            if w.tell()>15_000_000:raise ValueError('Tamaño inesperado')
    check(t,BIOH);t.replace(p)
    return base,p
@lru_cache(None)
def models():
 return [dict(np.load(check(HERE/f'pesos_{j}.npz',h),allow_pickle=False))for j,h in '''+repr(model)+''']
@lru_cache(None)
def panel():
 return pd.read_csv(check(HERE/'panel.tsv','''+repr(digest(BASE/'panel.tsv'))+'''),sep='\\t')
'''
 s+=cut('r6_nuevas_lee','def mapper','def tag')
 s+=cut('auditar_ovillos','def read_ba','                ag=np.asarray(').replace('def read_ba(','def graba_ba(').replace('taken=[];out={};totals={}',"taken=[];out={};totals={};filt=None;changed=0")+'''                ens=root['genes'if'genes'in root else 'features/id'].asstr()[:]
                g=pd.DataFrame(dict(simbolo=nm,Ensembl=ens))
                mp=mapper(g)
                seeds='CAP2 FBXW7 DDIT3 RSRP1 LONP1'.split()
                hide=mp.copy().tolil(); hide[np.flatnonzero(g.simbolo.isin(seeds)),:]=0
                hide=hide.tocsr();hide.eliminate_zeros()
                sel=np.unique(np.concatenate([w['sel']for w in models()]))
                pred=panel().iloc[sel]
                mark=mp[:,sel].getnnz(axis=1)>0
                mark|=g.simbolo.isin(pred.simbolo).to_numpy()|g.Ensembl.str.split('.').str[0].isin(pred.Ensembl).to_numpy()
                keep=~mark[rows]
                if filt is None:filt=keep.copy()
                assert np.array_equal(filt,keep)
                x=count.T.tocsr().astype('int32')
                cl,pr,hit=predict(x,mp,good)
                new,pr1,hit1=predict(x,hide,good)
                changed+=int(np.sum((cl!=new)&good))
                for label,flag in [('qc',good),('l23',good&hit&(cl==9)),('oculta',good&hit1&(new==9))]:
                    assert flag.sum()>=5
                    agg=np.asarray(count[:,flag].sum(axis=1)).ravel()
                    assert agg.sum()==total[flag].sum()
                    key=(int(who),lab,label)
                    assert key not in out
                    out[key]=agg[rows];totals[key]=agg.sum()
                    taken.append((lab,label,int(flag.sum())))
    ids=sorted({x for x,l,m in out})
    assert len(out)==48 and len(ids)==8
    stats=pd.DataFrame(taken,columns=['marca','clase','somas']).groupby(['marca','clase']).somas.sum()
    print('BA9 · ocho pares. QC y clasificación',stats.to_string(),flush=True)
    print('Cambian de clase en los casos',changed,'y quedan',int(filt.sum()),'genes ajenos al clasificador',flush=True)
    observed=stats.to_dict()
    assert observed['AT8','qc']==14756 and observed['MAP2','qc']==20148
    assert observed['AT8','l23']==874 and observed['MAP2','l23']==523
    def pairs(m):
        a,b=[np.stack([out[k,lab,m]for k in ids])for lab in ['AT8','MAP2']]
        la,lb=[np.array([totals[k,lab,m]for k in ids])for lab in ['AT8','MAP2']]
        return a,b,la,lb
    qc=stats.reset_index().assign(etiquetas_distintas=changed,genes_sin_clasificador=int(filt.sum()))
    return {m:pairs(m)for m in ['qc','l23','oculta']},filt,qc
'''
 s+=cut('auditar_ovillos','def read_stg','    print(\'Temporal superior').replace('def read_stg','def datos_stg').replace('return keys,z[j].values.T,cn[j].values.T','return keys,denom[dm.columns.get_indexer(j)],cn[j].values.T')+'''    return a,b,x,y
'''
 s+=cut('r6_cel','def cel','def source')+cut('r6_cel_pm','def mode','def calculation')
 s+=cut('r6_cel','def text_proof',' save(pd.DataFrame([dict(bibliotecas').replace(cut('r6_cel','def text_proof',' rows=[]'),"def coteja_texto(p,q):\n")+''' assert m.n.sum()==0 and len(m)==20
'''
 s+=cut('auditar_ovillos','def read_ec','    y=np.log2(x.').replace('def read_ec(mat,ann,idx):','def ec(mat,ann,idx,tarfile_path,biop):')+'''    with tarfile.open(biop,'r:gz')as a:
        raw=a.extractfile('hgu133plus2probe/data/hgu133plus2probe.rda').read()
    df=rdata.read_rda(io.BytesIO(raw))['hgu133plus2probe']
    assert df.shape==(604258,6)
    v=df.iloc[df['Probe.Set.Name'].astype('str').to_numpy().argsort(kind='stable')].reset_index(drop=True)
    assert not v[['x','y']].duplicated().any()
    yy=v.y.to_numpy(int);xx=v.x.to_numpy(int)
    z=np.zeros((len(v),len(x.columns)),float)
    with tarfile.open(tarfile_path)as tar:
        for j,c in enumerate(x.columns):
            z[:,j]=cel(gzip.decompress(tar.extractfile(c+'.cel.gz').read()))[yy,xx]
    base=pd.DataFrame(z).groupby(v['Probe.Set.Name'].astype(str)).median().reindex(x.index)
    assert base.shape==x.shape==(54675,20)and np.isfinite(base).all().all()
    c1=base.rank().to_numpy();c2=x.rank().to_numpy()
    r=np.corrcoef((c1-c1.mean(axis=1)[:,None]).T,(c2-c2.mean(axis=1)[:,None]).T)[:20,20:]
    assert np.array_equal(r.argmax(axis=0),np.arange(20))and np.array_equal(r.argmax(axis=1),np.arange(20))
    print('Entorrinal · 20 chips comprobados frente a la matriz publicada',flush=True)
    out={}
    for method in ['deposito','pm','pm_fondo','pm_sin_cuantiles']:
        if method=='deposito':
            w=pd.DataFrame(qnorm(np.log2(x.to_numpy())),index=x.index)
        else:
            a=z if method!='pm_fondo'else np.column_stack([approx_bg(x0)for x0 in z.T])
            y=np.log2(qnorm(a)if method!='pm_sin_cuantiles'else a)
            w=summarize(v,y).reindex(x.index)
            assert np.isfinite(w).all().all()
            if method=='pm_sin_cuantiles':w=w-w.median()
        a=w.loc[ok].groupby(g['Gene symbol'][ok]).median().loc[idx].values.T
        out[method]=a[1::2]-a[::2]
        assert out[method].shape==(10,len(idx))
        print('Entorrinal',method,flush=True)
    base=read_ec(mat,ann,idx)[0]
    assert np.allclose(out['deposito'],base,atol=1.e-10)
    return out
def prepare(roots,online=False,txt=False):
    gm=pd.read_csv(check(HERE/'r6_17181.tsv',MAP_HASH),sep='\\t')
    idx=pd.Index(gm.simbolo)
    assert idx.is_unique and len(idx)==17181
    b,bio=paths(roots,online,txt)
    if txt:coteja_texto(b[6],b[7])
    raw,filt,qc=graba_ba(b[0],b[1],idx)
    raw['stg']=datos_stg(b[4],b[5],gm)
    ss=ec(b[2],b[3],idx,b[6],bio)
    return idx,raw,ss,filt,qc
'''
 write('materias_pares.py',s)
if __name__=='__main__':files()
