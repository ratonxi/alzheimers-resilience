"""Composición de cada preparación por origen. Los índices de persona permanecen dentro del recurso."""
from r84_liu_regiondatos import *
def sources(side):
    if side=='rna':
        d=pull('r90_filas',KEY+['cl','multi','lib','etapa'])
        ref=pull('rna',['fila','Study','BrainRegion','Pathology','RNA.Class'])
        assert len(ref)==len(d)and ref.fila.is_unique
        ref=ref.sort_values('fila')
        np.testing.assert_array_equal(ref.fila,np.arange(len(d)))
        for x,y in [('zona','BrainRegion'),('etapa','Pathology'),('cl','RNA.Class')]:
            np.testing.assert_array_equal(np.asarray(d[x],str),np.asarray(ref[y],str))
        d['study']=np.asarray(ref.Study,str)
        assert d.study.nunique()==4
    else:
        v=dataset('atac',refs=False)
        d=small(v)
        d['cl']=v.Acl.astype(str)
        d['tipo']=v.G_A
        d['multi']=v.multi.astype(bool)
        d['lib']=v.lib
        refer=pull('atac',['fila','Study','BrainRegion','Pathology','ATAC.Class']).set_index('fila')
        assert refer.index.is_unique
        ref=refer.loc[v.fila]
        for x,y in [('zona','BrainRegion'),('etapa','Pathology'),('cl','ATAC.Class')]:
            np.testing.assert_array_equal(np.asarray(d[x],str),np.asarray(ref[y],str))
        d['study']=np.asarray(ref.Study,str)
        assert d.study.nunique()==2
    assert (d.groupby('lib').study.nunique()==1).all()
    return d
def compose(side):
    d=sources(side)
    cols=sorted(d.study.unique())
    key='R'if side=='rna'else'A'
    name=['orig'+key+str(j) for j in range(len(cols))]
    m=pull('reg_'+side)
    m=m[m.procedencia.isin(['total','separadas'])&m.profundidad.eq(0)].copy()
    out=[]
    for group in SUBG:
        w=d.loc[d.cl.eq(group)if group in ['Inh','Exc']else d.tipo.eq(group)].copy()
        n=w.groupby(['pid','zona','study'],observed=True).size().unstack('study',fill_value=0).reindex(columns=cols,fill_value=0)
        for tag in ['total','separadas']:
            if tag=='separadas':
                n=w.loc[~w.multi].groupby(['pid','zona','study'],observed=True).size().unstack('study',fill_value=0).reindex(columns=cols,fill_value=0)
            n.columns=name
            u=n.reset_index()
            u['tipo']=group;u['procedencia']=tag
            out.append(u)
    xx=pd.concat(out,ignore_index=True)
    sel=KEY+['procedencia']
    a=m[sel+['n'+key]].merge(xx,on=sel,how='outer',validate='one_to_one')
    assert len(a)==len(xx)==len(m)
    np.testing.assert_array_equal(a['n'+key],a[name].sum(axis=1))
    for k in name:a[k]=a[k]/a['n'+key]
    np.testing.assert_allclose(a[name].sum(axis=1),1.)
    print(side,a.shape,dict(zip(name,cols)),flush=True)
    safe_parquet(DB/'actividad'/('procedencia_'+side+'.parquet'),a[sel+name])
    rows=[]
    for (study,region),x in d.groupby(['study','zona'],observed=True):
        rows.append(dict(modalidad=side,codigo=name[cols.index(study)],origen=study,zona=region,nucleos=len(x),personas=x.pid.nunique(),preparaciones=x.lib.nunique(),multi=x.multi.sum()))
    return rows
if __name__=='__main__':
    from r90_programa import emit90
    emit90('vip_procedencia',compose('rna')+compose('atac'))
