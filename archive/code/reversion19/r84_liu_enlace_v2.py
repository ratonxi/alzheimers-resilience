"""Versión 2. Reconocer la inversión de orden bibliográfico Xiong et al. 2023 de la misma entrega, solo en PFC Multiome. Asociar modalidades dentro de la misma entrega, con correspondencia exacta y sin exportar claves."""
from r84_liu_lectura import *
from collections import Counter
import re
P='ROSMAP_IndividualID'
K=['Sample','_index']
META=[P,'BrainRegion','Sex','Pathology','Study','age_death','pmi']
TAGS={'a':('01','ATAC'),'r':('02','RNA')}
def read_meta(kind):
    tag,mode=TAGS[kind]
    with h5py.File(DB/(tag+'.h5ad'),'r')as h:
        ob=h['obs']
        q=pd.DataFrame({p:obs(ob,p)for p in K+META+['LibType']+[mode+'.'+n for n in ('Class','Subclass','Subtype')]})
    q=q.rename(columns={mode+'.'+key:key for key in ['Class','Subclass','Subtype']})
    q['fila']=np.arange(len(q),dtype=np.int32)
    q['multi']=q.LibType.astype(str).str.lower().str.contains('multiome')
    assert not q[K+[P,'LibType']].isna().any().any()
    assert q.multi.any()
    print(mode,len(q),int(q.multi.sum()),q.loc[q.multi,'BrainRegion'].value_counts().to_dict(),flush=True)
    print('Etiquetas',q['Class'].value_counts().to_dict(),flush=True)
    for f in META:
        if f in ['pmi','age_death']:print(f,q[f].dtype,q[f].isna().sum(),flush=True)
        if q[f].isna().any():print(mode,f,'NA',q[f].isna().sum(),flush=True)
    return q
def exact(s,t):
    l=s.reset_index(drop=True);r=t.reset_index(drop=True)
    return l.notna()&r.notna()&l.astype(str).eq(r.astype(str))
def link(a,r):
    duo={k:g.loc[g.multi].copy()for k,g in [('a',a),('r',r)]}
    da=duo['a'];dr=duo['r']
    print('muestras comunes',da.Sample.nunique(),dr.Sample.nunique(),len(set(da.Sample)&set(dr.Sample)),flush=True)
    print('Códigos comunes',len(set(da._index)&set(dr._index)),flush=True)
    for k,g in duo.items():
        g['ambiguo']=g.duplicated(K,keep=False)|g._index.isna()|g.Sample.isna()
        code=g._index.str.extract(r'^([^#]+)#([ACGT]{16}-[0-9]+)$')
        print(k,'ambiguos',g.ambiguo.sum(),'prefijo idéntico a la muestra',exact(code[0],g.Sample).sum(),flush=True)
    p=da.loc[~da.ambiguo,K+['fila']].merge(dr.loc[~dr.ambiguo,K+['fila']],on=K,how='inner',validate='one_to_one',suffixes=['_a','_r'])
    print('Pares sin modificaciones',len(p),flush=True)
    assert len(p)>0
    check=[]
    ok=np.ones(len(p),bool)
    aa=a.iloc[p.fila_a.to_numpy()].reset_index(drop=True)
    rr=r.iloc[p.fila_r.to_numpy()].reset_index(drop=True)
    for x in K+META+['Class','Subclass','Subtype']:
        if x in ['pmi','age_death']:
            good=np.isclose(aa[x].to_numpy(float),rr[x].to_numpy(float),rtol=0.,atol=1.e-4)
        else:
            good=exact(aa[x],rr[x]).to_numpy(bool)
        if x=='Study':
            check.append(dict(campo='Study_literal',n=len(p),acuerdo=int(good.sum()),faltan_a=0,faltan_r=0))
            alias=(aa.Study.astype(str).eq('Xiong et al., 2023, Cell')&rr.Study.astype(str).eq('Xiong et al., Cell, 2023.')&
                   aa.BrainRegion.eq('PFC')&rr.BrainRegion.eq('PFC')).to_numpy(bool)
            assert alias.sum()==97071 and (~good).sum()==97071 and np.array_equal(~good,alias)
            good=good|alias
        if x in K+META:ok&=good
        check.append(dict(campo={'_index':'codigo','Sample':'biblioteca',P:'individuo'}.get(x,x),n=len(p),
                        acuerdo=int(good.sum()),faltan_a=int(aa[x].isna().sum()),faltan_r=int(rr[x].isna().sum())))
    print('Coincidencias',pd.DataFrame(check).set_index('campo').acuerdo.to_dict(),flush=True)
    print('Pares validados',ok.sum(),'referencia publicada',288480,flush=True)
    assert ok.sum()==len(p)==288480
    p=p.loc[ok,['fila_a','fila_r']].copy().reset_index(drop=True)
    assert p.fila_r.is_unique and p.fila_a.is_unique
    z=pd.DataFrame(check)
    return p,z
def enc(a,r):
    def generate(col,new):
        unique=pd.Index(pd.concat([a[col].astype(str),r[col].astype(str)],ignore_index=True).unique())
        for d in [a,r]:
            q=unique.get_indexer(d[col].astype(str))
            assert q.min()>=0 and q.max()<=32000
            d[new]=q.astype(np.int16)
        print(new,len(unique),flush=True)
    generate(P,'pid')
    generate('Sample','sid')
    # Codificar además la biblioteca dentro de su modalidad. Las muestras que no pertenecen a Multiome
    # no se identifican a través de modalidades aunque coincida el rótulo.
    for prefix,d in [('a',a),('r',r)]:
        keys=['sid','pid','Study','BrainRegion','LibType']
        d['lid']=d.groupby(keys,observed=True,sort=True).ngroup().astype(np.int32)
        assert not d.lid.isna().any()
        print('Bibliotecas por misma clave',prefix,d.lid.nunique(),int(d.groupby('lid',observed=True)[META[1:]].nunique().gt(1).sum().sum()),flush=True)
    dd=pd.concat([g[['pid','Pathology','Sex','age_death']].drop_duplicates()for g in (a,r)]).drop_duplicates()
    print('personas',dd.pid.nunique(),'discrepancias',dd.groupby('pid',observed=True)[['Pathology','Sex','age_death']].nunique().gt(1).sum().to_dict(),flush=True)
def coverage(d,p,k):
    paired=np.zeros(len(d),bool);paired[p['fila_'+k].to_numpy()]=True
    d['par']=paired
    lab=TAGS[k][1]
    chunks=[]
    for group in [[],['BrainRegion'],['Class'],['Subclass'],['Subtype'],['BrainRegion','Class'],['BrainRegion','Subclass'],['Pathology','Class']]:
        by=['multi']+group
        def tab(s):
            return s.groupby(by,observed=True,dropna=False).agg(nucleos=('fila','size'),personas=('pid','nunique'),muestras=('lid','nunique')).reset_index()
        aa=tab(d);bb=tab(d[d.par])
        t=aa.merge(bb,on=by,how='left',validate='1:1',suffixes=['','_enlace'])
        for col in ['nucleos','personas','muestras']:t[col+'_enlace']=t[col+'_enlace'].fillna(0).astype(np.int64)
        t['porcentaje']=100*t.nucleos_enlace/t.nucleos
        t.insert(0,'eje','+'.join(group)or 'todos')
        t.insert(0,'modalidad',lab)
        chunks.append(t)
    return pd.concat(chunks,ignore_index=True)
def go():
    a=read_meta('a');r=read_meta('r')
    p,z=link(a,r)
    enc(a,r)
    cv=pd.concat([coverage(a,p,'a'),coverage(r,p,'r')],ignore_index=True)
    print(cv[cv.eje.eq('todos')][['modalidad','multi','nucleos','nucleos_enlace','personas_enlace']].to_string(index=False),flush=True)
    aa=a.iloc[p.fila_a.to_numpy()].reset_index(drop=True)
    rr=r.iloc[p.fila_r.to_numpy()].reset_index(drop=True)
    for f in ('sid','pid'):np.testing.assert_array_equal(aa[f],rr[f])
    codes=['sid','pid','lid','fila','multi','par']
    combos=[]
    for cat in ['Class','Subclass','Subtype']:
        v=pd.DataFrame(dict(ATAC=aa[cat],ARN=rr[cat],pid=rr.pid))
        y=v.groupby(['ATAC','ARN'],observed=True,dropna=False).agg(nucleos=('pid','size'),personas=('pid','nunique')).reset_index()
        y.insert(0,'nivel',cat)
        combos.append(y)
    vals=pd.concat(combos,ignore_index=True)
    for key in ('Class','Subclass'):
        s=vals[vals.nivel.eq(key)]
        print(key,'similares',s.loc[s.ATAC.astype(str)==s.ARN.astype(str),'nucleos'].sum(),len(p),flush=True)
    assert len(p)==len(aa)==len(rr)and a.par.sum()==r.par.sum()==len(p)
    safe_parquet(DB/'clave_a2.parquet',a[codes])
    safe_parquet(DB/'clave_r2.parquet',r[codes])
    safe_parquet(DB/'pares2.parquet',p)
    emit(OUT,'liu2_filtros',z)
    emit(OUT,'liu2_asignaciones',vals)
    emit(OUT,'liu2_recuperacion',cv)
if __name__=='__main__':go()
