"""RUNX2/cromatina de VGF: muestras, regiones de un mismo cerebro y comparaciones cruzadas.
Requiere solo los extractos ya verificados que se usaron en r84_escalas.py. Nada individual se exporta.
"""
from r84_escalas import *
from itertools import combinations
from functools import partial
from scipy.stats import rankdata
X=['det','logCPM']
Y=['pico','media50','pico_media50','ARN_VGF']
Q=['log_n','log_u','log_f','alto']
Z=['log_n','log_resto','log_f','alto','log_genes','PMI']
def project(mat,h,weights):
    mat=np.array(mat,float)
    h=np.array(h,float).reshape(len(mat),-1)
    w=np.array(weights,float)
    assert w.min()>0 and np.isfinite(np.column_stack([mat,h,w])).all()
    w=w/w.sum();v=np.sqrt(w)
    z=h-w@h
    good=np.std(z,axis=0)>1.e-11
    z=z[:,good]
    if z.shape[1]:z=z/np.std(z,axis=0)
    design=np.column_stack([np.ones(len(w)),z])
    u,s,_=np.linalg.svd(v[:,None]*design,full_matrices=False)
    used=u[:,s>s[0]*1.e-9]
    m=mat-(used@(used.T@(v[:,None]*mat)))/v[:,None]
    return m,used.shape[1],np.max((used**2).sum(axis=1))
def levels(d,ctrl,study):
    # Una sola fila interna por persona y región. Promediamos los núcleos del mismo estrato.
    a,y,nm,yl=measures(d,ctrl)
    if study=='pfc':
        d=d.copy();d['r']='PFC'
    p=gids(d,['r','pid'])
    idx=np.unique(p,return_index=True)[1]
    sub=d.iloc[idx]
    t=pd.DataFrame(dict(pid=sub.pid.to_numpy(),zona=sub.r.astype(str).to_numpy(),n=np.bincount(p)))
    assert t.n.sum()==len(d)and not t.duplicated(['pid','zona']).any()
    assert d.u.min()>0
    z=mean(y,p)
    for i,lab in enumerate(yl):t[lab]=z[:,i]
    t['det']=mean(a[:,0],p)
    assert nm[0]==('RUNX2','det')and nm[3]==('RUNX2','umi')
    t['logCPM']=np.log2(.5+1.e6*sums(a[:,3],p)/sums(d.u.to_numpy(float),p))
    t['log_n']=np.log(t.n)
    for field in ('u','f'):
        t['log_'+field]=np.log(mean(d[field].to_numpy(float),p))
    t['log_genes']=np.log(mean(d.g.to_numpy(float)-(d[['RUNX2','VGF']].to_numpy()>0).sum(axis=1),p))
    t['log_resto']=np.log(mean(d.u.to_numpy(float)-d[['RUNX2','VGF']].to_numpy(float).sum(axis=1),p))
    t['PMI']=mean(d.PMI.to_numpy(float),p)
    if study=='sea':
        t['alto']=mean(d.alto.to_numpy(float),p)
        t['ensayo']=sub.assay.to_numpy()
        assert t.ensayo.nunique()==1
    else:
        t['edad']=mean(d.Age.to_numpy(float),p)
        t['banco']=sub.BrainBank.astype(str).to_numpy()
    b=pd.get_dummies(d.batch.astype(str),prefix='lote',dtype=float)
    bt=pd.DataFrame(mean(b.to_numpy(float),p),columns=b.columns)
    return pd.concat([t,bt],axis=1),list(ctrl)
def rows_qc(d,study,lot):
    if study=='sea':
        for j in range(5):
            for fields0 in combinations(Q,j):
                name={0:'simple',4:'calidad'}.get(j,'_'.join(v.replace('log_','')for v in fields0))
                yield name,d[list(fields0)].to_numpy(float)
        for key,z in [('resto',Z[:4]),('diversidad',Z[:5]),('mas_PMI',Z)]:
            yield key,d[z].to_numpy(float)
        quality=d[Q].to_numpy(float)
    else:
        yield 'simple',np.empty((len(d),0))
        quality=np.column_stack([d[['log_n','log_u','log_f','edad','PMI']].to_numpy(float),pd.get_dummies(d.banco,drop_first=True,dtype=float)])
        yield 'calidad',quality
        yield 'resto',np.column_stack([d[['log_n','log_resto','log_f','edad','PMI','log_genes']].to_numpy(float),pd.get_dummies(d.banco,drop_first=True,dtype=float)])
    if len(lot):
        b=d[lot].to_numpy(float)
        yield 'lote_completo',np.column_stack([quality,b])
        # Primeras tres direcciones del lote como sensibilidad adicional cuando hay pocos por lote.
        u,s,_=np.linalg.svd(b-b.mean(0),full_matrices=False)
        if (s>1.e-8).sum()>=3:yield 'lote_PC3',np.column_stack([quality,u[:,:3]])
def individual(d,study,cl,m,ctrl,ref):
    lot=[v for v in d if v.startswith('lote_')]
    results=[];diag=[]
    for reg,t in d.groupby('zona',sort=True):
        if len(t)<15:continue
        for model,h in rows_qc(t,study,lot):
            zz,rank,hh=project(t[X+Y],h,np.ones(len(t)))
            meta=dict(estudio=study,tipo=cl,minimo=m,region=reg,modelo=model,n=len(t),nucleos=t.n.sum(),rango=rank,max_palanca_ajuste=hh)
            labels=Y+ctrl if model in ['simple','calidad']else Y
            diag.append(dict(**meta,gl=len(t)-rank-1,lotes_activos=int(t[lot].gt(0).any().sum())))
            for method in ['natural','rangos']:
                if method=='rangos'and model not in ('calidad','simple','mas_PMI'):continue
                for unit in X:
                    col=t[unit].to_numpy(float)
                    y=t[labels].to_numpy(float)
                    if method=='rangos':
                        col=rankdata(col);y=rankdata(y,axis=0)
                    z=regress(col,y,h)
                    if z is None:continue
                    for j,label in enumerate(labels):
                        r=fields(z,j)
                        if not np.isfinite(r['p']):continue
                        if model in ('simple','calidad') and method=='natural'and label=='pico':
                            z0=ref[(ref.estudio==study)&(ref.tipo==cl)&(ref.minimo==m)&(ref.region==reg)&(ref.unidad==unit)&(ref.modelo==model)]
                            assert len(z0)==1,(model,study,cl,m,reg,unit)
                            np.testing.assert_allclose([r['parcial'],r['beta'],r['p']],z0.iloc[0][['parcial','beta','p']].to_numpy(float),atol=2.e-8)
                        extra={}
                        if label=='pico' and model in ('simple','calidad') and method=='natural':
                            vals=[]
                            for l in range(len(t)):
                                keep=np.arange(len(t))!=l
                                mat,_,_=project(np.column_stack([col[keep],y[keep,j]]),h[keep],np.ones(keep.sum()))
                                vals.append(np.corrcoef(mat.T)[0,1])
                            extra.update(r_min_sin_una=min(vals),r_max_sin_una=max(vals))
                        results.append({**meta,'unidad':unit,'metodo':method,'Y':label,**r,**extra})
    return results,diag
def moments(w,x,y):
    # Todos los predictores a la vez frente a cada salida, ya centrados.
    return (x*w[:,None]).T@y,w@(x**2),w@(y**2)
def slope(cov,vx,vy):
    den=np.sqrt(np.maximum(vx[:,None]*vy[None,:],0.))
    r=np.divide(cov,den,out=np.full_like(cov,np.nan),where=den>1.e-15)
    b=np.divide(cov,vx[:,None],out=np.full_like(cov,np.nan),where=vx[:,None]>1.e-14)
    return np.stack([r,b])
def center_q(d,typeq):
    z=pd.get_dummies(d.zona,dtype=float).to_numpy(float)
    if typeq in ('calidad','mas_PMI','calidad_region','lote'):
        h=d[Z if typeq=='mas_PMI'else Q].to_numpy(float)
        if typeq=='calidad_region':h=(h[:,:,None]*z[:,None,:]).reshape(len(h),-1)
        z=np.column_stack([z,h])
    if typeq=='lote':z=np.column_stack([z,d[[a for a in d if a.startswith('lote_')]].to_numpy(float)])
    return z
def decompose(xx,yy,z,p):
    group=np.unique(p,return_inverse=True)[1]
    n=np.bincount(group)
    assert n.min()>=2
    count=len(n)
    w=1./(count*n[group]);w0=np.ones(count)/count
    xy=np.column_stack([xx,yy]);dim=xx.shape[1]
    a,rank,hat=project(xy,z,w)
    mu=mean(a,group)
    deviations=a-mu[group]
    total=moments(w,a[:,:dim],a[:,dim:])
    between=moments(w0,mu[:,:dim],mu[:,dim:])
    inside=moments(w,deviations[:,:dim],deviations[:,dim:])
    for v,b,r in zip(total,between,inside,strict=True):np.testing.assert_allclose(v,b+r,atol=2.e-10)
    # Para i con k regiones, (suma x suma y - suma xy)/(k*(k-1)).
    cross=between[0]-moments(w/(n[group]-1),deviations[:,:dim],deviations[:,dim:])[0]
    # Modelo alternativo con eliminación separada de efectos de persona y de región.
    raw=xy-mean(xy,group)[group]
    withinz=z-mean(z,group)[group]
    dz,r2,m2=project(raw,withinz,w)
    fe=moments(w,dz[:,:dim],dz[:,dim:])
    est=np.stack([slope(*total),slope(*between),slope(*inside),slope(cross,*total[1:]),slope(*fe)])
    return est,(rank,hat,r2,m2)
def jack(a,n,df):
    full=a[0];leave=a[1:]
    se=np.sqrt((n-1.)/n*np.sum((leave-leave.mean(axis=0))**2,axis=0))
    p=2*stats.t.sf(np.abs(np.divide(full,se,out=np.full_like(se,np.nan),where=se>1.e-12)),df)
    delta=stats.t.ppf(.975,df)*se
    return np.stack([full,se,p,full-delta,full+delta,leave.min(axis=0),leave.max(axis=0)])
def denom(d,name):
    v=d.groupby('pid').size()
    mask=d.pid.isin(v[v>=2].index)
    t=d[mask].copy()
    report=dict(conjunto=name,n_total=len(d),sujetos_totales=len(v),n=len(t),personas=t.pid.nunique(),con_3=int((v>=3).sum()),regiones=t.zona.nunique(),inferior=t.zona.eq('ITG').sum(),pares_dir=int((v*(v-1)).sum()))
    return t,report
def grouped(d,cl,m,ctrl):
    participants=set(d.loc[d.zona.eq('AnG'),'pid'])
    result=[];supp=[]
    for name,q in [('todo',d),('sin_AnG',d[d.zona.ne('AnG')]),('otras_personas',d[~d.pid.isin(participants)])]:
        t,base=denom(q,name)
        base.update(tipo=cl,minimo=m)
        supp.append(base)
        n=base['personas']
        if n<12:continue
        x=t[X].to_numpy(float)
        idx=t.pid.to_numpy();leaves=[np.ones(len(t),bool)]+[idx!=k for k in np.unique(idx)]
        for model in ['region','calidad','mas_PMI','calidad_region','lote']:
            z=center_q(t,model)
            labels=Y+ctrl if model in ['region','calidad']else Y
            y=t[labels].to_numpy(float)
            allv=[decompose(x[use],y[use],z[use],idx[use])for use in leaves]
            params=np.stack([v for v,_ in allv])
            rank,hat,r2,m2=allv[0][1]
            summary=dict(rango=rank,gl=len(t)-rank-1,max_hat=hat,rango_interno=r2,gl_interno=len(t)-n-r2,max_hat_interno=m2,
                       rango_varia=len(set(v[1][0]for v in allv[1:]))>1,metodo=model)
            b=jack(params[:,:,1],n,n-1)
            for i,h in enumerate(['global','entre','dentro','cruzada','efectos_fijos']):
                for j,unit in enumerate(X):
                    for k,g in enumerate(labels):
                        v=b[:,i,j,k]
                        cor=params[:,i,0,j,k]
                        if not np.isfinite(v).all()or not np.isfinite(cor).all():continue
                        result.append(dict(**base,**summary,nivel=h,unidad=unit,Y=g,r=cor[0],r_min=cor[1:].min(),r_max=cor[1:].max(),b=v[0],se=v[1],p=v[2],li=v[3],ls=v[4],b_min=v[5],b_max=v[6]))
    return result,supp
def common(series,m):
    allres=[]
    for cl in CLASSES[1:]:
        a=series['Pvalb'];b=series[cl]
        left=a[a.n.ge(m)];right=b[b.n.ge(m)].set_index(['pid','zona'])
        shared=left.set_index(['pid','zona']).index.intersection(right.index)
        u=left.set_index(['pid','zona']).loc[shared].reset_index()
        v=right.loc[shared].reset_index()
        for name,mask in [('todo',u.n.ge(m)),('sin_AnG',~u.zona.eq('AnG'))]:
            p,base=denom(u[mask],name)
            q=v.loc[p.index]
            cnt=base['personas']
            if cnt<12:continue
            assert np.array_equal(p.pid,q.pid)and np.array_equal(p.zona,q.zona)
            x=np.column_stack([p.det,q.det,p.det-q.det,p.logCPM-q.logCPM])
            y=np.column_stack([p.pico,q.pico,p.pico-q.pico,p.ARN_VGF-q.ARN_VGF])
            labels=['Pvalb','otra','diferencia','dif_ARN']
            ii=p.pid.to_numpy()
            for model in ['region','calidad']:
                z=np.column_stack([center_q(p,model),center_q(q,model)])
                arr=[decompose(x[k],y[k],z[k],ii[k])[0]for k in [np.ones(len(ii),bool)]+[ii!=i for i in np.unique(ii)]]
                arr=np.stack(arr);b0=jack(arr[:,:,1],cnt,cnt-1)
                for k,tag in enumerate(['global','entre','dentro','cruzada','efectos_fijos']):
                    for i,j in [(0,0),(0,1),(1,0),(1,1),(2,2),(3,2),(2,3)]:
                        vals=b0[:,k,i,j]
                        if np.isfinite(vals).all():
                            allres.append(dict(**base,otra=cl,minimo=m,modelo=model,nivel=tag,X=['Pvalb','otra','diferencia','dif_logCPM'][i],
                                Y=labels[j],r=arr[0,k,0,i,j],b=vals[0],se=vals[1],p=vals[2],li=vals[3],ls=vals[4]))
    return allres
def test():
    # Contrastar fórmula de pares cruzados por enumeración y efectos fijos por regresión completa con indicadores.
    rng=np.random.default_rng(349283)
    p=np.repeat(np.arange(20),rng.integers(2,7,size=20));n=np.bincount(p)
    x=rng.normal(size=(len(p),2));z=rng.normal(size=(len(p),3))
    y=np.column_stack([.5*x[:,0]+z[:,1]+rng.normal(size=len(p)),rng.normal(size=len(p))])
    out,diag=decompose(x,y,z,p)
    w=1/(len(n)*n[p])
    assert np.isclose(w.sum(),1)
    a=project(np.column_stack([x,y]),z,w)[0]
    xp=[];yp=[];mass=[]
    for j in np.unique(p):
        for k in np.flatnonzero(p==j):
            for l in np.flatnonzero(p==j):
                if k!=l:
                    xp.append(a[k,:2]);yp.append(a[l,2:]);mass.append(1/len(n)/n[j]/(n[j]-1))
    v=slope(*moments(np.array(mass),np.array(xp),np.array(yp)))
    np.testing.assert_allclose(v,out[3],atol=2.e-11)
    fe=np.column_stack([z,np.eye(len(n))[p]])
    for j in range(2):
        X0=np.column_stack([x[:,j],fe])*np.sqrt(w)[:,None]
        b=np.linalg.lstsq(X0,y*np.sqrt(w)[:,None],rcond=1.e-10)[0]
        np.testing.assert_allclose(b[0],out[4,1,j],atol=2.e-11)
    print('Pruebas cruzadas y ponderación correctas',flush=True)
def finalize(out,key,rows,full=True):
    df=pd.DataFrame(rows)
    if 'p'in df:
        df['holm_total']=holm(df.p.fillna(1.))
        if key=='conjunto':
            mark=df.tipo.eq('Pvalb')&df.minimo.eq(50)&df.Y.eq('pico')&df.unidad.eq('det')&df.metodo.eq('calidad')&df.conjunto.isin(['todo','sin_AnG'])
            df.loc[mark,'holm10']=holm(df.loc[mark,'p'].fillna(1.))
            assert mark.sum()==10
            axes=['tipo','minimo','unidad','metodo','conjunto','nivel']
            rec=[]
            for tag,t in df[df.metodo.isin(['calidad','region'])].groupby(axes):
                v0=t[t.Y.eq('pico')];w=t[~t.Y.isin(Y)]
                if len(v0)!=1 or not len(w):continue
                r=v0.r.iat[0];pc=v0.p.iat[0]
                rec.append(dict(zip(axes,tag,strict=True),r=r,p=pc,n=len(w),min_r=w.r.min(),max_r=w.r.max(),mediana=w.r.median(),
                    menores=(w.r<=r).sum(),mayor_abs=(w.r.abs()>=abs(r)).sum(),p_menor=(w.p<=pc).sum()))
            emit(out,'geo_controles',rec)
    emit(out,'geo_'+key,df)
def run(root):
    test()
    ref=dfres(root,'escalas_personas')
    ref=ref[ref.Y.eq('pico')&ref.predictor.eq('RUNX2')]
    res=[];diag=[];group=[];support=[];between0=[];allsets={}
    for st in ['sea','pfc']:
        for cl in CLASSES:
            d,ctrl=loadstudy(root,st,cl)
            data,ctrl=levels(d,ctrl,st)
            print(st,cl,len(data),flush=True)
            if st=='sea':allsets[cl]=data
            for m in [50,30]:
                t=data[data.n.ge(m)].copy()
                rr,qc=individual(t,st,cl,m,ctrl,ref)
                res.extend(rr);diag.extend(qc)
                if st=='sea':
                    rr,qc=grouped(t,cl,m,ctrl)
                    group.extend(rr);support.extend(qc)
    for m in [50,30]:between0.extend(common(allsets,m))
    out=root/'res'
    for k,data in [('ajustes',res),('rango',diag),('conjunto',group),('censo',support),('clases',between0)]:finalize(out,k,data)
if __name__=='__main__':run(Path(sys.argv[1]))
