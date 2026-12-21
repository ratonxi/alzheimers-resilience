"""Diferencias entre pendientes en la misma escala. No estima puntos de corte ni mediación."""
from r84_sea_atlas import *
IST='Isthmus Cingulate Cortex'
def design(d,c,reg,y,rule='principal',group='adnc'):
    g=d[group].to_numpy(dtype=float)
    if group=='adnc'and rule!='gradiente':g=(g>=2).astype(float)
    cols=list(CORT)
    if rule=='resto':cols=LATERAL+['fuera_ITG']
    elif rule=='sin_lesiones':cols=DEM+['derecho','cortical']
    elif rule=='otras':cols=CORT+COP
    elif rule=='tejido':cols=CORT+['ph','pmi','rin']
    if isinstance(y,str):y=d[y].to_numpy(dtype=float)
    else:y=np.asarray(y,dtype=float)
    x=c[reg].to_numpy(dtype=float)
    a=d[cols].to_numpy(dtype=float)
    ok=np.isfinite(x)&np.isfinite(y)&np.isfinite(a).all(1)&np.isfinite(g)
    x=x[ok];y=y[ok];a=a[ok];g=g[ok]
    spread=np.subtract(*np.quantile(x,[.75,.25]))
    ctr=x.mean()
    limits=None
    if rule=='soporte':
        lo=max(x[g==v].min()for v in [0,1]);hi=min(x[g==v].max()for v in [0,1])
        valid=(x>=lo)&(x<=hi)
        x=x[valid];y=y[valid];a=a[valid];g=g[valid]
        limits=(lo,hi)
    x=(x-ctr)/spread
    a=(a-a.mean(0))/a.std(0)
    if rule=='separado':a=np.c_[a,a*g[:,None]]
    full=np.c_[np.ones(len(g)),a,g,x,x*g]
    return full,y,g,spread,limits
def measure(h,y,g,spread,limits):
    n,k=h.shape
    pinv=np.linalg.pinv(h,rcond=1.e-10)
    avail=np.linalg.matrix_rank(h)
    lev=(h*pinv.T).sum(1)
    info=dict(n=n,bajo=int((g==0).sum()),alto=int((g==1).sum()),rango=avail,parametros=k,iqr=spread,apalancamiento=lev.max())
    if limits:info.update(log_min=limits[0],log_max=limits[1])
    if avail<k or lev.max()>=1-1.e-9 or n<=k+7:
        return dict(**info,p=np.nan)
    beta=pinv@y
    u=y-h@beta
    for name,p in [('bajo',np.eye(k)[-2]),('alto',np.eye(k)[-2]+np.eye(k)[-1]),('interaccion',np.eye(k)[-1])]:
        v=p@beta;adj=(p@pinv)*(u/(1.-lev));se=np.linalg.norm(adj)
        gap=stats.t.ppf(.975,n-k)*se
        info['b_'+name]=v;info['li_'+name]=v-gap;info['ls_'+name]=v+gap
        if name=='interaccion':
            info.update(p=2*stats.t.sf(abs(v/se),n-k),se=se,min_excl=v-adj.max(),max_excl=v-adj.min())
    return info
def uncertainty(h,y,g,spread,limits):
    s=measure(h,y,g,spread,limits);n,k=h.shape
    t=np.linalg.pinv(h,rcond=1.e-10)
    lev=np.sum(t.T*h,1)
    test=s['b_interaccion']/s['se']
    b=h[:,:-1];z=regressors(b);hat=z@(z.T@y);e=(y-hat)/np.sqrt(1.-(z*z).sum(1))
    rng=np.random.default_rng(855721)
    draw=hat+e*rng.choice([-1.,1.],size=(19999,n))
    coef=draw@t.T
    se=np.linalg.norm((draw-coef@h.T)*(t[-1]/(1.-lev)),axis=1)
    wild=(1+np.sum(np.abs(coef[:,-1]/se)>=abs(test)-1.e-11))/20000
    w=np.zeros((19999,n))
    for group in (0,1):
        m=g==group
        w[:,m]=rng.multinomial(m.sum(),np.full(m.sum(),1./m.sum()),len(w))
    alt=[]
    for i in range(0,len(w),500):
        v=w[i:i+500]
        A=(v@((h[:,None,:]*h[:,:,None]).reshape(n,-1))).reshape(len(v),k,k)
        ok=np.linalg.eigvalsh(A)[:,0]>1.e-8
        rhs=v[ok]@(h*y[:,None])
        alt.append(np.linalg.solve(A[ok],rhs[...,None])[:,-1,0])
    scores=np.concatenate(alt)
    demand(len(scores)>16000,'Soporte de remuestreo')
    br=np.quantile(scores,[.025,.975])
    loo=np.array([np.linalg.lstsq(h[np.arange(n)!=i],y[np.arange(n)!=i],rcond=1.e-10)[0][-1]for i in range(n)])
    np.testing.assert_allclose([s['min_excl'],s['max_excl']],[loo.min(),loo.max()],atol=1.e-12)
    return dict(validas=len(scores),p_multiplicadores=wild,bootstrap_li=br[0],bootstrap_ls=br[1],**s)
def process(root):
    d,c,_=dataset('positivos')
    rows=[]
    for y in Y:
        for reg in c:
            v=measure(*design(d,c,reg,y))
            rows.append(dict(resultado=y,region=reg,**v))
    results=pd.DataFrame(rows)
    results['holm74']=results.groupby('resultado').p.transform(lambda q:p_adjust(q,m=74))
    results['holm370']=p_adjust(results.p,m=370)
    mask=results.region.eq(IT)&results.resultado.eq('memoria')
    demand(mask.sum()==1 and int(results.loc[mask,'alto'].iloc[0])==45,'Estimación')
    core=[dict(tipo='principal',**uncertainty(*design(d,c,IT,'memoria')))]
    np.testing.assert_allclose(results.loc[mask,'p'].iloc[0],core[0]['p'],rtol=1.e-10)
    for rule in ['resto','sin_lesiones','separado','soporte','gradiente','otras','tejido','clasificacion_inicial']:
        group='estudio' if rule=='clasificacion_inicial' else'adnc'
        core.append(dict(tipo=rule,**measure(*design(d,c,IT,'memoria',rule,group))))
    compare=[]
    for var in Y[1:]:
        y=stats.zscore(d.memoria.to_numpy())-stats.zscore(d[var].to_numpy())
        compare.append(dict(contraste='memoria_menos_'+var,**measure(*design(d,c,IT,y))))
    z=zscores(c[[IT,IST]].to_numpy())
    c['media']=(z[:,0]+z[:,1])*.5;c['diferencia']=z[:,0]-z[:,1]
    for reg in ['media','diferencia']:
        compare.append(dict(contraste=reg,**measure(*design(d,c,reg,'memoria'))))
    more=pd.DataFrame(compare)
    more['holm6']=p_adjust(more.p,m=6)
    for name,t in [('interaccion',results),('diferencia',core),('especificidad',more)]:
        emit(root/'res','sea_atlas_'+name,t)
    print(pd.DataFrame(core)[['tipo','n','alto','b_bajo','b_alto','b_interaccion','li_interaccion','ls_interaccion','p','p_multiplicadores','bootstrap_li','bootstrap_ls']].round(5).to_string(index=False))
    print(results.nsmallest(3,'p')[['region','resultado','p','holm74','holm370']].round(6).to_string(index=False))
if __name__=='__main__':process(Path(sys.argv[1]))
