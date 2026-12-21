"""Comprobaciones de especificidad dentro de las 12.466 bases de VGF en el atlas prefrontal."""
from r84_pfc_principal import *
from r84_pfc_edad import regress,fields,study_design
def marker(d,tag,model):
    look=['RUNX2','VGF','SST']
    r=d[look].to_numpy(float)
    cols={'base':['VGF','SST'],'doble':['RUNX2','VGF'],'runx':['RUNX2'],'triple':['RUNX2','VGF','SST'],'sin_picos':['RUNX2','VGF','SST']}[model]
    skip=[1,2]if model=='base'else ([0,1]if model in ('doble','runx')else [0,1,2])
    u=d.U.to_numpy(float)-r[:,skip].sum(axis=1)
    g=d.G.to_numpy(float)-(r[:,skip]>0).sum(axis=1)
    p=d.picos.to_numpy(float)
    if model=='sin_picos':
        p=p-d[tag].gt(0).sum(axis=1).to_numpy(float)
    frag='fr' if d.fr.gt(0).all()else 'cis'
    quality=np.column_stack([u,g,p,d[frag].to_numpy(float)])
    require(np.isfinite(quality).all()and(quality>0).all(),'Profundidad')
    b=np.log10(quality)
    return np.column_stack([d[cols].to_numpy()>0,b-b.mean(axis=0)]),cols
def tests(y,tag):
    w=y[tag].to_numpy(float)>0
    z=w[:,:1].astype(float)
    return np.column_stack([w,z-w[:,1:],z[:,0]-w[:,1:].mean(axis=1)])
def same_pairs(d,tag):
    # Residuar VGF y la ventana respecto de SST y de la calidad, en cada muestra elegible.
    # El denominador de Frisch-Waugh-Lovell se conserva al permutar residuos.
    s=d[d['sub'].eq(INN[0])].reset_index(drop=True)
    x,cols=marker(s,tag,'base')
    obs=[]
    rng=np.random.default_rng(8645537)
    perm=np.zeros(9999,float)
    kept=0
    for pid,ids in s.groupby('pid').indices.items():
        local=x[ids];a=s.objetivo_local.to_numpy(float)[ids]
        ans,why,_=individual(np.zeros(len(ids),int),local,a[:,None],2)
        if ans is None:continue
        adj=np.column_stack([np.ones(len(ids)),local[:,1:]])
        orig=np.column_stack([local[:,0],a])
        r=orig-adj@np.linalg.lstsq(adj,orig,rcond=None)[0]
        u,v=r.T
        den=u@u
        val=100.*u@v/den
        np.testing.assert_allclose(val,ans[0,0],atol=1.e-7,rtol=1.e-8)
        obs.append(val)
        kept+=len(ids)
        for i in range(0,len(perm),500):
            k=min(500,len(perm)-i)
            a=rng.permuted(np.broadcast_to(u,(k,len(u))),axis=1)
            perm[i:i+k]+=100.*(a@v)/den
    if not obs:return dict(personas=0,nucleos=0)
    perm/=len(obs)
    point=np.mean(obs)
    return dict(personas=len(obs),nucleos=kept,estimacion=point,permutaciones=len(perm),
           nula_media=perm.mean(),nula_li=np.quantile(perm,.025),nula_ls=np.quantile(perm,.975),
           p=(1.+np.sum(abs(perm)>=abs(point)-1.e-10))/(1.+len(perm)),suficiente=len(obs)>=10)
def quality(d):
    rows=[]
    for typ in [*INN,'InN']:
        u=d[d['sub'].eq(typ)if typ in INN else d.ct.eq(typ)].copy()
        groups=pd.factorize(pd.MultiIndex.from_frame(u[['pid','sub']]),sort=False)[0]
        for c1 in ['U','G']:
            for c2 in ['fr','cis','picos','cuenta']:
                a=u[[c1,c2]].to_numpy(float)
                ok=(np.isfinite(a)&(a>0)).all(axis=1)
                z=pd.factorize(groups[ok])[0]
                v=np.log10(a[ok])
                w=pd.DataFrame(v)
                w['grupo']=z
                same=w.groupby('grupo').size()
                order=w.sort_values('grupo',kind='stable')
                prev=order.groupby('grupo')[1].shift(1)
                prev=prev.fillna(order.groupby('grupo')[1].transform('last'))
                c=np.column_stack([v,prev.sort_index().to_numpy()])
                centered,m=demean(c,z)
                corr=np.corrcoef(centered.T)
                k=np.bincount(z)[z]>1
                require(np.isfinite(corr).all(),'Correlación técnica')
                rows.append(dict(tipo=typ,gen=c1,cromatina=c2,disponibles=len(c),pares=int(k.sum()),estratos=m,
                       r=corr[0,1],r_desplazada=corr[0,2],diferencia=corr[0,1]-corr[0,2],solo_un_nucleo=int((same==1).sum())))
    return rows
def overall(d,typ,ycols):
    agg=d.groupby('pid')
    table=pd.DataFrame({'n':agg.size(),'edad':agg.Age.first(),'pmi':agg.PMI.first(),'Sex':agg.Sex.first(),
         'BrainBank':agg.BrainBank.first(),'PMI':agg.PMI.first(),'U':agg.U.sum(),'fr':agg.fr.mean()})
    for k in ('RUNX2','VGF','SST'):table[k]=np.log2(.5+agg[k].sum()*1.e6/table.U)
    for k in ycols:table[k]=d[k].gt(0).groupby(d.pid).mean()*100
    if typ=='InN':
        for k in INN[1:]:table[k]=d['sub'].eq(k).groupby(d.pid).mean()
    z=table[table.n.ge(50)]
    if not len(z)>=30:return []
    q=np.column_stack([study_design(z),z.edad,np.log(z.n),np.log(z.U/z.n),np.log(z.fr)])
    if typ=='InN':q=np.column_stack([q,z[INN[1:]].to_numpy(float)])
    rows=[]
    for predictor,other in [('RUNX2','VGF'),('VGF','RUNX2')]:
        for tag,adj in [('solo',q),('mutuo',np.column_stack([q,z[other]]))]:
            r=regress(z[predictor],z[ycols],adj)
            if r is not None:
                rows.extend(dict(tipo=typ,modelo=tag,predictor=predictor,ventana=k,**fields(r,i))for i,k in enumerate(ycols))
    return rows

def local(root,d,f,compare=True):
    idx=f.loc[f.amplia.gt(0)].sort_values('lo')
    tar=idx.loc[idx.objetivo,'columna'].to_list()
    cols=tar+idx.loc[~idx.objetivo,'columna'].to_list()
    require(len(cols)==5 and len(tar)==1 and idx.bp.eq(500).all()and idx.amplia.eq(500).all(),'Cinco ventanas')
    d=d.copy()
    d['objetivo_local']=d[tar[0]].gt(0)
    out=root/'res'
    views=cols+['dif_'+k for k in cols[1:]]+['dif_media']
    emit(out,'pfc_desplazar',quality(d))
    rows=[];grouped=[];between=[]
    for typ in [*INN,'InN']:
        u=d[d['sub'].eq(typ)if typ in INN else d.ct.eq(typ)].reset_index(drop=True)
        y=tests(u,cols)
        between.extend(overall(u,typ,cols))
        for mode in ['base','doble','runx','triple','sin_picos']:
            x,names=marker(u,cols,mode)
            v,ok,meta=people(u,x,y,len(names))
            for j,name in enumerate(names):
                if name=='SST':continue
                key=dict(tipo=typ,modelo=mode,predictor=name)
                if len(ok)>=2:
                    info=contrast(v[:,j,:],seed=84211)
                    for tag,z in zip(views,info,strict=True):
                        z.pop('ajustada')
                        rows.append(dict(**key,ventana=tag,nucleos=int(ok.n.sum()),suficiente=len(ok)>=10,**z))
                order=[j]+[k for k in range(x.shape[1])if j!=k]
                stats0=pooled(u,x[:,order],y,len(names))
                if stats0 is not None:
                    for tag,z in zip(views,stats0,strict=True):
                        grouped.append(dict(**key,ventana=tag,**z))
        print(typ,'Resultados por ventanas completados',flush=True)
    ref=same_pairs(d,cols)
    for name,lst in [('muestras',rows),('agrupada',grouped),('entre',between)]:
        if not len(lst):continue
        t=pd.DataFrame(lst)
        t['holm_total']=holm(t.p.fillna(1.))
        if name!='entre':
            orig=t.tipo.eq(INN[0])&t.modelo.eq('base')&t.predictor.eq('VGF')
            flag=orig&t.ventana.str.startswith('dif_')
            t['holm_cinco']=np.nan
            if flag.any():
                require(flag.sum()==5,'Cinco diferencias')
                t.loc[flag,'holm_cinco']=holm(t.loc[flag,'p'].fillna(1.))
                source=t.loc[orig&t.ventana.eq(cols[0])].iloc[0]
                if compare:
                    old=dfres(root,'pfc_por_muestra'if name=='muestras'else'pfc_agrupada')
                    m=old.tipo.eq(INN[0])&old.modelo.eq('lineal')&old.grupo.eq('todas')&old.ventana.eq('objetivo')&old.efecto.eq('nivel')
                    q=old.loc[m].iloc[0]
                    np.testing.assert_allclose([source.media,source.nucleos,source.personas],[q.media,q.nucleos,q.personas],atol=1.e-7)
                if name=='muestras':np.testing.assert_allclose(ref['estimacion'],source.media,atol=1.e-7)
                print(name,t.loc[orig,['ventana','personas','media','li','ls','p','holm_cinco']].round(5).to_string(index=False),flush=True)
        emit(out,'pfc_local_'+name,t)
    emit(out,'pfc_permutacion',[ref])
    print(ref,flush=True)
def unit_local():
    import r84_pfc_prueba as synthetic
    from tempfile import TemporaryDirectory
    d,f,ids,z=synthetic.toy()
    f['amplia']=np.where(f.control,0,500);f['bp']=500
    f['lo']=np.arange(len(f))*2000+10000000
    with TemporaryDirectory(prefix='r84_picos_')as sample:
        root=Path(sample)
        local(root,d,f,False)
        obs=dfres(root,'pfc_permutacion')
        require(27<obs.estimacion.iat[0]<45 and obs.p.iat[0]<=.001,'Estimación simulada')
        a=dfres(root,'pfc_local_muestras')
        v=a[(a.tipo==INN[0])&a.modelo.eq('base')&a.ventana.str.startswith('dif_')]
        require(len(v)==5 and v.media.between(20,50).all()and v.holm_cinco.max()<=.001,'Diferencias simuladas')
    print('La prueba artificial recupera la región elegida y el efecto impuesto',flush=True)
if __name__=='__main__':
    if len(sys.argv)==1:unit_local()
    else:
        root=Path(sys.argv[1])
        d,f,_=inputs(root)
        local(root,d,f)
