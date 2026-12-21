"""Asociación regional con error por persona mediante eliminación de una persona completa."""
from r84_liu_regiondatos import *
from scipy.stats import t as tdist
def encode_region(r):
    return pd.get_dummies(r.astype(str),drop_first=True,dtype=float).to_numpy()
def centered(x,g):
    m=np.bincount(g)
    return x-np.column_stack([np.bincount(g,weights=u)/m for u in x.T])[g]
def analysis(x,ys,adj,pid,regions,how='zona',weights=None):
    """OLS, ignorando columnas redundantes solo en el espacio de ajuste."""
    y=np.asarray(ys,float).reshape(len(x),-1)
    x=np.asarray(x,float);p=np.asarray(pid)
    z=np.asarray(adj,float).reshape(len(x),-1)
    if how!='zona':z=np.column_stack([z,encode_region(pd.Series(regions))])
    _,group=np.unique(p,return_inverse=True)
    multi=np.bincount(group)>1
    mask=multi[group]if how=='dentro'else np.ones(len(group),dtype=bool)
    ids,g=np.unique(p[mask],return_inverse=True)
    m=len(ids);n=int(mask.sum());a=y.shape[1];r0=a+1
    basic=dict(n=n,personas=m,repetidas=multi.sum(),estimable=False,principal=False)
    if m<15 or n<15:return [basic.copy()for _ in range(a)]
    assert np.isfinite(np.column_stack([x,y,z])).all()
    if how=='zona':assert n==m
    v=np.column_stack([x,y,z])[mask]
    if how=='dentro':
        v=centered(v,g)
        intercept=m
    else:
        v=np.column_stack([v,np.ones(n)])
        intercept=0
    scales=np.linalg.norm(v,axis=0)
    v/=np.where(scales>1.e-10,scales,1.)
    if weights is not None:v=v*(np.sqrt(np.asarray(weights)[mask]))[:,None]
    order=np.argsort(g,kind='stable')
    ii=np.cumsum(np.bincount(g))[:-1]
    chunks=np.stack([m1.T@m1 for m1 in np.split(v[order],ii)])
    allc=chunks.sum(axis=0)
    full=np.concatenate([allc[None],allc[None]-chunks],axis=0)
    sz=full.shape[1]-r0
    bit=full[:,:r0,:r0].copy()
    if sz:
        proj=full[:,r0:,r0:]
        b=full[:,r0:,:r0]
        eig,vec=np.linalg.eigh(proj)
        ok=eig>np.maximum(eig[:,-1:],1.e-4)*1.e-10
        rank=ok.sum(axis=1)
        tmp=vec.swapaxes(1,2)@b
        ld=np.divide(1.,eig,out=np.zeros_like(eig),where=ok)
        bit-=tmp.swapaxes(1,2)@(tmp*ld[:,:,None])
    else:rank=np.zeros(len(full),int)
    df=n-intercept-int(rank[0])-1
    basic.update(grados=df,rango=int(rank[0]),rango_estable=bool(np.all(rank==rank[0])))
    if df<10:return [basic.copy()for _ in range(a)]
    out=[]
    sxx=bit[:,0,0]
    for j in range(1,r0):
        sxy=bit[:,0,j];syy=bit[:,j,j]
        w=basic.copy()
        if (min(sxx.min(),syy.min())>1.e-10 and min(scales[j],scales[0])>1.e-10):
            ratio=sxy/sxx*scales[j]/scales[0]
            rho=sxy/np.sqrt(sxx*syy)
            if np.all(np.isfinite(rho)) and np.max(np.abs(rho))<1.00001:
                jk=infer(ratio)
                if jk:
                    bias=jk.pop('p')
                    pcent=jk.pop('p_b')
                    w.update(estimable=True,principal=(m>=30),r=rho[0],r_min=rho[1:].min(),r_max=rho[1:].max(),p_pseudo=bias,p=pcent,**jk)
        out.append(w)
    return out
def repeat_test():
    rng=np.random.default_rng(746321)
    for how in ['zona','conjunto','dentro']:
        n=47 if how=='zona'else 168
        ids=np.arange(n)if how=='zona'else rng.integers(0,42,n)
        regions=rng.integers(0,6,n)
        a,b=rng.normal(size=(2,n));c=rng.normal(size=n)
        z=np.c_[a,b,2*b,np.ones(n)]
        x=.4*a+c
        y=np.column_stack([1.7*x-.75*b+rng.normal(size=n),rng.normal(size=n)])
        if how=='dentro':z=np.column_stack([z,pd.get_dummies(ids,dtype=float).to_numpy()[:,0]])
        out=analysis(x,y,z,ids,regions,how)
        use=pd.Series(ids).map(pd.Series(ids).value_counts()).gt(1).to_numpy()if how=='dentro'else np.ones(n,bool)
        big=np.c_[x,z]
        if how!='zona':big=np.column_stack([big,encode_region(pd.Series(regions))])
        if how=='dentro':big=np.column_stack([big,pd.get_dummies(ids,dtype=float).to_numpy()])
        vals=[]
        for i in [-1,*np.unique(ids[use])]:
            keep=use&(ids!=i)
            vals.append(np.linalg.lstsq(big[keep],y[keep],rcond=1.e-9)[0][0])
        for j,r in enumerate(out):
            assert r['estimable']
            expected=infer(np.array(vals)[:,j])
            for nm in ['b','err','min_sin_una','max_sin_una']:
                np.testing.assert_allclose(r[nm],expected[nm],rtol=1.e-7,atol=1.e-8)
    print('Prueba explícita de eliminación por sujeto superada',flush=True)
def stage(d):
    assert set(d.etapa.astype(str))<=set(['nonAD','earlyAD','lateAD'])
    return np.column_stack([d.etapa.eq(t).to_numpy(float)for t in ['earlyAD','lateAD']])
def covariates(d,kind,side='ambas',path=False):
    a=side in ['ambas','atac'];r=side in ['ambas','rna']
    if kind=='simple':return np.empty((len(d),0))
    basic=[]
    if a:basic.extend([np.log(d.nA),np.log(d.F),d.multiA])
    if r:basic.extend([np.log(d.nR),np.log(d.U),d.multiR])
    if path:
        basic+= [d.edad,d.sexo,d.pmi]
    else:
        if kind in ['clinica','mezcla','calidad']:basic+= [d.edad,d.sexo,d.pmi]
        basic.append(d.etapa.eq('lateAD'))
        if kind=='calidad':basic.append(d.etapa.eq('earlyAD'))
    if kind=='calidad':
        if a:basic+=[np.log(d.K),d.tss,d.doble]
        if r:basic+=[np.log(d.J),d.mt]
    if kind=='mezcla':
        for c in d.columns:
            if ((c.startswith('mixA')and a)or(c.startswith('mixR')and r)) and d[c].notna().all():basic.append(d[c])
    return np.column_stack([np.asarray(h,float)for h in basic])
def family(f,keys,m,col='holm',subset=None,src='p'):
    if src not in f:f[src]=np.nan
    w=f if subset is None else f.loc[subset]
    for _,z in w.groupby(keys,observed=True,dropna=False):
        assert len(z)<=m and not z.index.duplicated().any()
        f.loc[z.index,col]=holm(z[src].fillna(1.),m)
    return f
def base_row(d):
    return dict(referencia=d.loc[d.etapa.eq('nonAD'),'pid'].nunique(),temprana=d.loc[d.etapa.eq('earlyAD'),'pid'].nunique(),
                avanzada=d.loc[d.etapa.eq('lateAD'),'pid'].nunique(),nR=d.nR.sum()if'nR'in d else np.nan,nA=d.nA.sum()if'nA'in d else np.nan)
def zones(group,regional=True):
    if regional:
        for reg,sub in group.groupby('zona',sort=True,observed=True):
            if len(sub)>=15:yield reg,'zona',sub
    if group.zona.nunique()>1:
        yield 'todas','conjunto',group
        yield 'todas','dentro',group
def read_both():
    r=pull('reg_rna');a=pull('reg_atac')
    keys=KEY+['procedencia','profundidad']
    d=r.merge(a.drop(columns=COV),on=keys,validate='one_to_one')
    assert all(d[d.procedencia.eq('pares')].nA==d[d.procedencia.eq('pares')].nR)
    return d
def links():
    z=read_both()
    q=z[z.tipo.isin(NAMES)].copy()
    results=[]
    for (how,depth,cl),x in q.groupby(['procedencia','profundidad','tipo']):
        for th in [30,50,100]:
            if th==100 and how!='total':continue
            u=x.loc[x.nA.ge(th)&x.nR.ge(th)]
            suffix='eq'if depth==4000 else'det'
            for lab,mode,d in zones(u):
                basis=base_row(d)
                for adj in ['base','simple','clinica','mezcla','calidad']:
                    if adj not in ['base','simple']and (th!=50 or how!='total'):continue
                    cv=covariates(d,adj)
                    for g in ['RUNX2','SCG2']:
                        targets=['pico','neto_ext','neto_freq','ext','freq']
                        if g=='SCG2':targets.append(suffix+'VGF')
                        fits=analysis(d[suffix+g],d[targets],cv,d.pid,d.zona,mode)
                        for y,r in zip(targets,fits,strict=True):
                            if y==suffix+'VGF':y='ARN'
                            results.append(dict(tipo=cl,procedencia=how,profundidad=depth,umbral=th,zona=lab,modo=mode,ajuste=adj,
                              gen=g,medida=y,**basis,**r))
    t=pd.DataFrame(results)
    assert t.index.is_unique
    keep=t.medida.isin(['pico','ARN'])
    priority=keep&t.gen.eq('RUNX2')&t.tipo.eq('PVALB')&t.zona.isin(['AG','PFC'])&t.medida.eq('pico')
    keys=['procedencia','profundidad','umbral','modo','ajuste']
    for mode,c in [('zona',6),('conjunto',1),('dentro',1)]:
        family(t,keys,c*12,'holm_plan',keep&t.modo.eq(mode))
        family(t,keys,c*44,'holm_controles',t.modo.eq(mode))
    family(t,keys,2,'holm_dos',priority)
    family(t,['modo'],len(t),'holm_extendido')
    t['holm_tabla']=holm(t.p.fillna(1.))
    emit(OUT,'liu_region_asociacion',t)
    y=t.loc[priority&t.profundidad.eq(4000)&t.umbral.eq(50)&t.procedencia.eq('total')]
    print(y[['zona','ajuste','personas','grados','r','p','holm_dos','holm_plan']].round(5).to_string(index=False),flush=True)
def pathology():
    items=[]
    for side in ['rna','atac']:
        d=pull('reg_'+side)
        t=d[d.tipo.isin(NAMES)&d.procedencia.isin(['total','separadas'])].copy()
        n='nR'if side=='rna'else'nA'
        targets=['propR','coef','logVGF','logSCG2','logRUNX2','detVGF','detSCG2','detRUNX2','eqVGF','eqSCG2','eqRUNX2']if side=='rna'else ['propA','pico','neto_ext','neto_freq','ext','freq']
        for (how,depth,cl),q in t.groupby(['procedencia','profundidad','tipo']):
            if side=='atac'and depth:continue
            for th in [30,50,100]:
                if th!=50 and how=='separadas':continue
                for lab,mode,u in zones(q[q[n]>=th]):
                    if mode=='dentro':continue
                    basis=base_row(u)
                    flags=stage(u)
                    good=min(basis['referencia'],basis['avanzada'])>=6
                    valid=[k for k in targets if u[k].notna().all()]
                    specs=['base','persona','simple','mezcla','calidad']if how=='total'and th==50 else['base']
                    for adj in specs:
                        if adj=='persona'and mode=='zona':continue
                        cv=covariates(u,adj,side,True)
                        y=flags[:,1]
                        ctrl=np.column_stack([cv,flags[:,0]])
                        w=1./u.groupby('pid').pid.transform('size').to_numpy() if adj=='persona'else None
                        fits=analysis(y,u[valid],ctrl,u.pid,u.zona,mode,w)if good else [dict(estimable=False,principal=False,n=len(u),personas=u.pid.nunique())for _ in valid]
                        for item,row in zip(valid,fits,strict=True):
                            items.append(dict(tipo=cl,procedencia=how,profundidad=depth,umbral=th,zona=lab,modo=mode,ajuste=adj,lado=side,
                                medida=item,cobertura=good,**basis,**row))
    f=pd.DataFrame(items)
    keys=['procedencia','profundidad','umbral','modo','ajuste','lado']
    for mode,n in [('zona',6),('conjunto',1)]:
        family(f,keys+['medida'],n*4,'holm_tipos',f.modo.eq(mode))
        for side,cols in [('atac',6),('rna',11)]:
            family(f,keys,n*4*cols,'holm_modalidad',f.modo.eq(mode)&f.lado.eq(side))
    f['holm_tabla']=holm(f.p.fillna(1.))
    emit(OUT,'liu_region_patologia',f)
    x=f[f.modo.eq('conjunto')&f.profundidad.eq(0)&f.umbral.eq(50)&f.procedencia.eq('total')&f.ajuste.eq('base')]
    print(x.nsmallest(6,'p')[['tipo','medida','personas','b','li','ls','p','holm_tipos','holm_modalidad']].round(5).to_string(index=False),flush=True)
if __name__=='__main__':
    repeat_test()
    if 'enlaces'in sys.argv:links()
    if 'patologia'in sys.argv:pathology()
