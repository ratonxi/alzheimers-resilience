"""Comparación con controles de longitud y detección de ARN, y de accesibilidad de cromatina.
Cálculos a nivel de muestra, nunca con el número de núcleos como n estadístico.
"""
from r84_profundidad_atac import *
from r84_secrecion import load_private
def prepare(root,st,cl,ref,k=4000):
    d,c=loadstudy(root,st,cl)
    d=d[d.u.ge(k)].copy()
    f=ref[ref.tipo.eq(cl)&ref.posicion.le(100)]
    if st=='pfc':
        f=f[f.region.eq('DFC')];d['r']='PFC'
    need0=sorted(set(f.gen))
    assert not(set(need0)&{'RUNX2','VGF'})
    if st=='sea':
        a=pd.read_parquet(root/f'local/{cl}_UMI.parquet',columns=['pid','RUNX2','VGF','u']+need0).iloc[d.i.to_numpy()]
        assert d.i.is_unique
    else:
        a=load_private(root,'pfc_arn').set_index('fila').loc[d.fila].rename(columns={'U':'u'})
        assert d.fila.is_unique and np.array_equal(a.index,d.fila)
    for field in ['pid','u','RUNX2','VGF']:np.testing.assert_array_equal(a[field].to_numpy(),d[field].to_numpy())
    t,depth=common_table(d,st,str(k))
    p=gids(d,['r','pid'])
    np.testing.assert_array_equal(d.pid.to_numpy(),t.pid.to_numpy()[p])
    np.testing.assert_array_equal(d.r.astype(str).to_numpy(),t.zona.to_numpy()[p])
    u=d.u.to_numpy(np.int64)
    genes=[v for v in need0 if v in a]
    # Probabilidad exacta de detección. Calcular en trozos por los positivos.
    m=np.empty((len(t),len(genes)))
    for i,g in enumerate(genes):
        x=a[g].to_numpy(np.int64)
        assert np.all((x>=0)&(x<=u))
        sel=x>0
        n=u[sel];b=x[sel]
        z=np.zeros(len(u))
        # P(ninguna)=comb(n-k,b)/comb(n,b). Cero si b>n-k.
        cut=n-b<k
        val=np.ones(len(n))
        n1=n[~cut].astype(float);b1=b[~cut].astype(float)
        val[~cut]=-np.expm1(gammaln(n1-k+1)-gammaln(n1-k-b1+1)+gammaln(n1-b1+1)-gammaln(n1+1))
        z[sel]=val
        assert np.all((z>=0.)&(z<=1.))
        if i%29==0:np.testing.assert_allclose(z,rare(u,x,k),rtol=1.e-7,atol=5.e-10)
        m[:,i]=mean(z,p)
    m=pd.DataFrame(m,columns=genes)
    y=mean(d[c].gt(0).to_numpy(float),p)
    np.testing.assert_allclose(y.mean(1),t.media50.to_numpy(),atol=1.e-12)
    out={}
    for (gen,reg),s in f.groupby(['objetivo','region']):
        chosen=s.sort_values('posicion').gen.to_list()
        assert len(set(chosen))==len(chosen)==100
        use=[g for g in chosen if g in genes]
        out[(gen,reg)]=(m[use],','.join(g for g in chosen if g not in genes))
    return t,y,out,c
def component(a,w):
    z=a-w@a
    ss=np.sqrt(w@(z*z));sel=ss>1.e-9
    assert sel.any()
    z=z[:,sel]/ss[sel]
    lam,vec=np.linalg.eigh((z*w[:,None]).T@z)
    pc=z@vec[:,-1]
    return pc,lam[-1]/lam.sum()
def pairs(xx,yy,w):
    px,fx=component(xx[:,1:],w)
    py,fy=component(yy[:,1:],w)
    z=np.column_stack([px,py])
    x=xx[:,0];y=yy[:,0]
    return [('directo',x,y,None),('diferencia',x-xx[:,1:].mean(1),y-yy[:,1:].mean(1),None),
        ('PC',x,y,z)],(fx,fy)
def describe(mat,genes,ctrl):
    # Primer elemento contra el resto de la fila y el resto de la columna.
    focus=mat[0,0]
    if not np.isfinite(focus):return None
    def brief(arr,labels,tag):
        use=np.flatnonzero(np.isfinite(arr))
        if not len(use):return {}
        b=arr[use];j=use[np.argmax(abs(b))]
        return {tag+'_'+key:v for key,v in dict(n=len(use),mas_neg=(b<=focus).sum(),mas_abs=(np.abs(b)>=abs(focus)).sum(),
            minimo=b.min(),maximo=b.max(),mediana=np.median(b),extremo=labels[j],r_extremo=arr[j]).items()}
    q=mat[1:,1:]
    return dict(r=focus,**brief(mat[1:,0],genes,'genes'),**brief(mat[0,1:],ctrl,'picos'),validos=np.isfinite(q).sum(),
        cruces_abs=(abs(q)>=abs(focus)).sum(),cruces_menores=(q<=focus).sum())
def axes(t,genes,y,gen):
    x=np.column_stack([t['equilibrada_'+gen].to_numpy(),genes.loc[t.index].to_numpy(float)])
    b=np.column_stack([t.pico.to_numpy(),y[t.index]])
    return x,b
def point(x,y,h):
    m,_,_=project(np.column_stack([x,y]),h,np.ones(len(x)))
    return slope(*moments(np.ones(len(x))/len(x),m[:,:x.shape[1]],m[:,x.shape[1]:]))[0]
def jackr(x,y,h):
    # Identidad de Sherman-Morrison en la matriz residual de 2 variables.
    H=np.asarray(h,float)
    H=H-H.mean(axis=0)
    H=H[:,np.std(H,axis=0)>1.e-11]
    H=np.column_stack([np.ones(len(x)),H/H.std(axis=0)])
    u,s,_=np.linalg.svd(H,full_matrices=False)
    q=u[:,s>s[0]*1.e-9]
    a=np.column_stack([x,y]);r=a-q@(q.T@a)
    v=1-(q*q).sum(axis=1)
    if np.min(v)<1.e-9:
        return np.array([point(x[j,None],y[j,None],h[j])[0,0]for j in [np.arange(len(x))!=i for i in range(len(x))]])
    e=r.T@r-(r[:,:,None]*r[:,None,:])/v[:,None,None]
    denom=np.sqrt(np.clip(e[:,0,0]*e[:,1,1],0.,None))
    return np.divide(e[:,0,1],denom,out=np.full_like(denom,np.nan),where=denom>1.e-15)
def validate():
    rng=np.random.default_rng(945321)
    x,y,z=rng.normal(size=(3,33));h=np.column_stack([z,z*2])
    expected=[]
    for j in range(len(z)):
        m=np.arange(len(z))!=j
        expected.append(point(x[m,None],y[m,None],h[m])[0,0])
    np.testing.assert_allclose(jackr(x,y,h),expected,atol=1.e-11)
    print('Comprobación de borrado por persona correcta.',flush=True)
def individuals_one(t,tag,a,b,genes,c,ref,per,rankings,explain):
    n=len(t)
    info={**tag,'region':t.zona.iloc[0],'n':n,'nucleos':t.n.sum()}
    for method in ['natural','rangos']:
        x,y=(a,b)if method=='natural'else(rankdata(a,axis=0),rankdata(b,axis=0))
        pp,frac=pairs(x,y,np.ones(n)/n)
        for mod,h in covars(t,tag['estudio']):
            meta={**info,'modelo':mod,'metodo':method}
            mat=point(x,y,h)
            rr=describe(mat,genes,c)
            if rr is None:continue
            rankings.append({**meta,**rr})
            if tag['tipo']=='Pvalb'and tag['gen']=='RUNX2'and tag['lista']in ['MTG','DFC']and mod in ['sin','todos']:
                for i,g in enumerate(genes):
                    explain.append(dict(**meta,control=g,r=mat[i+1,0],r_indice=mat[0,0]))
            for name,col,resp,pc in pp:
                mat0=h if pc is None else np.column_stack([h,pc])
                z=regress(col,resp,mat0)
                if z is None:continue
                r=fields(z,0)
                if name=='directo':
                    np.testing.assert_allclose(r['parcial'],rr['r'],atol=5.e-10)
                    assertkey=(tag['estudio'],tag['tipo'],info['region'],mod,method,tag['gen'])
                    if assertkey in ref:np.testing.assert_allclose([r['parcial'],r['beta'],r['p']],ref[assertkey],atol=5.e-10)
                # Borrado condicionado a las transformaciones y componentes calculados en la muestra completa.
                v=jackr(col,resp,mat0)
                valid=v[np.isfinite(v)]
                per.append(dict(**{**meta,**r},ajuste=name,fx=frac[0],fy=frac[1],borrados=len(valid),
                    r_min=valid.min()if len(valid)else np.nan,r_max=valid.max()if len(valid)else np.nan))
def combined_one(t,tag,a,b,genes,c,combo,rankings):
    labs=['global','entre','dentro','cruzada','efectos_fijos']
    idx=t.pid.to_numpy()
    keys=np.unique(idx);n=len(keys)
    masks=[np.ones(len(t),bool)]+[idx!=k for k in keys]
    info={**tag,'personas':n,'n':len(t),'nucleos':t.n.sum()}
    reg=pd.get_dummies(t.zona,dtype=float).to_numpy(float)
    for method in ['natural','rangos']:
        x,y=(a,b)if method=='natural'else(rankdata(a,axis=0),rankdata(b,axis=0))
        design=[]
        for use in masks:
            gid=np.unique(idx[use],return_inverse=True)[1]
            sizes=np.bincount(gid)
            ww=1./(len(sizes)*sizes[gid])
            # Para los efectos agrupados recalculamos componentes y varianzas por eliminación, rangos fijos.
            design.append(pairs(x[use],y[use],ww)[0])
        for mod,h in covars(t,'sea'):
            h=np.column_stack([reg,h])
            meta={**info,'modelo':mod,'metodo':method}
            r0=decompose(x,y,h,idx)[0]
            for i,lev in enumerate(labs):
                u=describe(r0[i,0],genes,c)
                if u is not None:rankings.append(dict(**meta,nivel=lev,**u))
            for j in range(len(design[0])):
                calc=[]
                for use,p0 in zip(masks,design,strict=True):
                    name,col,resp,pc=p0[j]
                    mat=h[use] if pc is None else np.column_stack([h[use],pc])
                    calc.append(decompose(col[:,None],resp[:,None],mat,idx[use])[0][:,:,0,0])
                u=np.stack(calc)
                if not j:np.testing.assert_allclose(u[0],r0[:,:,0,0],atol=5.e-9)
                co=jack(u[:,:,1],n,n-1)
                for i,lev in enumerate(labs):
                    v=co[:,i]
                    if not np.isfinite(v).all():continue
                    combo.append(dict(**meta,nivel=lev,ajuste=name,r=u[0,i,0],r_min=u[1:,i,0].min(),r_max=u[1:,i,0].max(),
                       beta=v[0],se=v[1],p=v[2],li=v[3],ls=v[4],min_sin_una=v[5],max_sin_una=v[6]))
def run1(root,st):
    ref=dfres(root,'sea_control_seleccion')
    prev=dfres(root,'prof_atac_region')
    prev=prev[prev.profundidad.astype(str).eq('4000')&prev.minimo.eq(50)&prev.unidad.eq('equilibrada')&prev.Y.eq('pico')]
    ref0={(t.estudio,t.tipo,t.region,t.modelo,t.metodo,t.predictor):(t.parcial,t.beta,t.p)for t in prev.itertuples()}
    assert len(ref0)>100
    per=[];rankings=[];combo=[];rank_combo=[];coverage=[];explain=[]
    for cl in CLASSES:
        t,y,groups,c=prepare(root,st,cl,ref)
        d=t[t.n.ge(50)]
        print(st,cl,len(d),d.n.sum(),len(groups),flush=True)
        for (gen,reg),(values,lost) in groups.items():
            tag=dict(estudio=st,tipo=cl,gen=gen,lista=reg)
            genes=values.columns.to_list()
            coverage.append(dict(**tag,disponibles=len(genes),faltan=lost,usados=len(d),nucleos=d.n.sum()))
            for zone,tab in d.groupby('zona',sort=True):
                if len(tab)<15:continue
                a,b=axes(tab,values,y,gen)
                individuals_one(tab,tag,a,b,genes,c,ref0,per,rankings,explain)
            if st=='sea':
                for name,sub in [('todo',d),('sin_AnG',d[d.zona.ne('AnG')])]:
                    tab,base=denom(sub,name)
                    if base['personas']<12:continue
                    a,b=axes(tab,values,y,gen)
                    combined_one(tab,dict(**tag,conjunto=name),a,b,genes,c,combo,rank_combo)
            print(st,cl,gen,reg,len(per),len(combo),flush=True)
    for k,data in [('region',per),('rango',rankings),('conjunto',combo),('rango_multi',rank_combo),('n',coverage),('genes',explain)]:
        if len(data):emit(root/'res','comp_atac_'+st+'_'+k,pd.DataFrame(data))
def end(root):
    per=pd.concat([dfres(root,'comp_atac_'+st+'_region')for st in ['sea','pfc']],ignore_index=True)
    combo=dfres(root,'comp_atac_sea_conjunto')
    allp=np.r_[per.p.fillna(1.),combo.p.fillna(1.)]
    adj=holm(allp)
    per['holm_total']=np.array(adj)[:len(per)];combo['holm_total']=np.array(adj)[len(per):]
    for k,t in [('region',per),('conjunto',combo)]:
        print(k,len(t),t.holm_total.lt(.05).sum(),flush=True)
        emit(root/'res','comp_atac_'+k,t)
if __name__=='__main__':
    validate()
    path=Path(sys.argv[1])
    for key in sys.argv[2:]:
        if key=='end':end(path)
        else:
            assert key in ('sea','pfc')
            run1(path,key)
