"""Asociaciones principales de SingleBrain y cuatro GWAS de resiliencia NG00156.
No extrapola efectos causales, especificidad celular ni signos de la resiliencia.
"""
from r84_gen_mapa import *
from r84_gen_origen import tasks
from python_calamine import CalamineWorkbook
import re
INH=['IN']+['IN'+str(i)for i in range(1,8)]
def holm(p,m=None):
    v=np.asarray(p,float)
    if m is None:m=len(v)
    assert m>=len(v) and np.all((v>=0)&(v<=1))
    o=np.argsort(v,kind='stable')
    result=np.empty(len(v),float)
    result[o]=np.minimum(1,np.maximum.accumulate(v[o]*(m-np.arange(len(v)))))
    return result
def load_file(kind):
    res=[];files=[];summary=[]
    for args in sorted(tasks(kind)):
        fn=args[0].split('/')[-1];tag=fn.split('_eqtl_')[0]
        dat=getfile(args)
        files.append(dat)
        keys=['feature','variant_id','chr','pos','ref','alt','Allele','Random_Z','Random_P','qval']
        df=pd.read_csv(SRC/args[0],sep='\t',low_memory=False,usecols=lambda nm:nm in keys)
        assert not set(keys)-set(df), (fn,df.columns)
        df['ENSG']=df.feature.str.split('.',regex=False).str[0]
        df['serie']=tag
        df['clase']=tag.split('_')[0]
        df['origen']=kind
        assert df.pos.notna().all()and df.chr.notna().all()
        df['pos']=df.pos.astype(np.int64)
        assert df.pos.min()>=1 and df.pos.max()<NA
        assert df.qval.dropna().between(0,1).all()
        assert df.Random_P.dropna().between(0,1).all()
        dup=df.duplicated('ENSG',keep=False)
        df['duplicado']=dup
        summary.append(dict(origen=kind,serie=tag,filas=len(df),genes=df.ENSG.nunique(),repetidos=dup.sum(),q05=(df.qval<.05).sum(),q01=(df.qval<.01).sum(),q_incompleto=df.qval.isna().sum()))
        res.append(df)
    assert len(files)==(36 if kind=='cis'else 24)
    emit(OUT,'gen_fuentes_'+kind,files)
    emit(OUT,'gen_conteo_'+kind,summary)
    return pd.concat(res,ignore_index=True),pd.DataFrame(summary)
def inspect():
    for k in ['cis','estratos']:
        if not (SRC/k).exists():continue
        for path in sorted((SRC/k).glob('*.gz')):
            with gzip.open(path,'rt')as f:
                columns=f.readline().split()
            if set(['feature','variant_id','chr','pos','ref','alt','Allele','Random_Z','Random_P','qval'])-set(columns):print(path.name,columns)
        d,s=load_file(k)
        print(k,d.shape,d.duplicado.sum(),d.chr.value_counts().index.tolist()[:30],d.pos.dtype,d.qval.isna().sum(),d.Allele.isna().sum())
        print(s[s.serie.str.startswith('IN')].to_string(index=False))
