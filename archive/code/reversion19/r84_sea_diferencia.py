"""Diferencias entre clases en la comparación de un núcleo con otro. Extensión exploratoria."""
from r84_sea_4k import *
from itertools import combinations
def metrics(a,weights=None,name='diferencia'):
    if weights is None:w=a.sum(0)
    else:w=weights@a
    if name=='diferencia':
        return (w[...,2]-w[...,4])/w[...,1]
    if name in ['log_razon','log_tasa']:
        with np.errstate(divide='ignore',invalid='ignore'):
            v=np.log(w[...,2]/w[...,4])
        return np.where(np.isfinite(v),v,np.nan)
    raise ValueError(name)
def contrast2(a,b,method,weighta,weightb):
    use=(weighta[:,1]>0)&(weightb[:,1]>0)
    x=a[use];y=b[use]
    n=len(x);m=weighta[use,1].sum();s=weightb[use,1].sum()
    rec=dict(n=n,medida=method,cobertura_A=m,cobertura_B=s,nucleos_A=x[:,0].sum(),nucleos_B=y[:,0].sum(),suficiente=(n>=15 and min(m,s)>=50))
    if n<3:return dict(**rec,p=np.nan)
    w=np.ones((n,n))-np.eye(n)
    v=metrics(x,None,method);u=metrics(y,None,method)
    delta=v-u
    lo=metrics(x,w,method)-metrics(y,w,method)
    sample=np.random.default_rng(8642212).multinomial(n,np.full(n,1./n),size=19999)
    simulated=metrics(x,sample,method)-metrics(y,sample,method)
    ok=np.isfinite(simulated).sum()
    rec.update(valor_A=v,valor_B=u,diferencia=delta,validas=ok)
    if not np.all(np.isfinite(lo))or not np.isfinite(delta)or ok<19000:return dict(**rec,p=np.nan)
    ps=n*delta-(n-1)*lo
    se=ps.std(ddof=1)/np.sqrt(n)
    p=2*stats.t.sf(abs(ps.mean()/se),n-1)if se>1.e-14 else np.nan
    ci=np.nanquantile(simulated,[.025,.975])
    return dict(**rec,p=p,media_jack=ps.mean(),se_jack=se,li=ci[0],ls=ci[1],sin_una_min=lo.min(),sin_una_max=lo.max())
def rates(t,x,y):
    return x/t,y/t,(x*y)/(t*(t-1.))
def features(d):
    t=d.u.to_numpy(np.int64)
    g=d.g.to_numpy(np.int64)
    x=d.RUNX2.to_numpy(np.int64);y=d.VGF.to_numpy(np.int64)
    pid=d.pid.to_numpy(int)
    z=[pid,pd.factorize(d.load,sort=True)[0],pd.factorize(d['sub'],sort=True)[0]]
    dep=t-x-y;gd=g-(x>0)-(y>0)
    require(min(dep)>0 and min(gd)>0,'Profundidad')
    return pid,t,x,y,z,dep,gd
def depth(d,ref):
    pid,t,x,y,z,dep,gd=features(d)
    fixed=coarsen(z)
    a,b,c=joint(t,x,y,4000)
    raw=decomposed(pid,fixed,a,b,c)
    rate=decomposed(pid,fixed,*rates(t,x,y))
    for vals,method,k in [(raw,'deteccion',1.),(rate,'tasa',1.e4)]:
        row=calculations(vals,k,False)
        target=ref.loc[ref.medida.eq(method)].iloc[0]
        for j in ('nucleos','peso','misma','otra','diferencia','competencia','entre_tasas','media_persona'):
            np.testing.assert_allclose(row[j],target[j],rtol=1.e-10,atol=1.e-11,err_msg=j)
    rows=[]
    for rule in ('umi','genes','ambas'):
        for m in (5,10):
            extra=[]
            if rule!='genes':extra.append(np.floor(m*np.log(dep)).astype(int))
            if rule!='umi':extra.append(np.floor(m*np.log(gd)).astype(int))
            new=coarsen(z+extra)
            ok=np.bincount(new)[new]>=2
            val=decomposed(pid,new,a,b,c)
            sel=decomposed(pid[ok],fixed[ok],a[ok],b[ok],c[ok])
            np.testing.assert_allclose(sel[:,:4],val[:,:4],atol=1.e-11,rtol=1.e-11)
            q=calculations(val,1.,True)
            r=metrics(raw);s=metrics(sel);h=metrics(val)
            np.testing.assert_allclose(h,q['diferencia'],atol=2.e-12)
            rows.append(dict(ajuste=rule,m=m,original=r,mismo_soporte=s,seleccion=s-r,ajuste_adicional=h-s,cambio=h-r,**q))
    return raw,rate,rows
def series(d):
    pid,t,x,y,z,dep,gd=features(d)
    bins=coarsen(z)
    rows=[];values={};constant=None
    for level in [2000,4000,8000]:
        obs=decomposed(pid,bins,*joint(t,x,y,level))
        r=decomposed(pid,bins,*rates(t,x,y))
        if constant is not None:np.testing.assert_array_equal(r,constant)
        constant=r
        values[level]=obs
        rows.append(dict(umbral=level,tasa_igual=calculations(r,1.e4,False)['diferencia'],**calculations(obs,1.,True)))
    contrast=contrast2(values[8000],values[2000],'diferencia',values[8000],values[2000])
    return rows,contrast
def adjust_all(t,key=None,m=None):
    x=pd.DataFrame(t)
    if m is None:m=len(x)
    x['holm_total']=p_adjust(x.p.fillna(1.),m=m)
    if key is not None:x['holm_grupo']=x.groupby(key).p.transform(lambda q:p_adjust(q.fillna(1.)))
    return x
def run_diff(root):
    pairs=[];deep=[];summary=[];checks=[]
    matrices={}
    for cl in SUB:
        ref=pd.read_csv(root/f'res/r84_sea_igualada_{cl}.tsv',sep='\t')
        dat=retrieve(root,cl,COLS0)
        for reg,method in Z:
            key=dict(region=reg,metodo=method,tipo=cl)
            data=dat[(~dat.failure)&dat.r.eq(reg)&dat.assay.eq(method)&dat.u.ge(4000)].reset_index(drop=True)
            index=ref[(ref.region==reg)&(ref.metodo==method)&ref.modelo.eq('principal')&ref.umbral.eq(4000)]
            a,b,rows=depth(data,index)
            matrices[reg,cl]=(a,b)
            deep.extend(dict(**key,**row)for row in rows)
            portion,test=series(data[data.u.ge(8000)].reset_index(drop=True))
            summary.extend(dict(**key,**row)for row in portion)
            checks.append(dict(**key,**test))
            print(reg,cl,'OK',flush=True)
    for reg,method in Z:
        for i,j in combinations(SUB,2):
            x,r=matrices[reg,i];y,s=matrices[reg,j]
            for label,a,b in [('diferencia',x,y),('log_razon',x,y),('log_tasa',r,s)]:
                pairs.append(dict(region=reg,metodo=method,primera=i,segunda=j,**contrast2(a,b,label,x,y)))
    require([len(t)for t in (pairs,deep,checks,summary)]==[72,96,16,48],'Contrastes')
    for key,v in [('pares',adjust_all(pairs,'medida')),('profundidad',adjust_all(deep,['ajuste','m'])),('escala',adjust_all(summary,'umbral')),('saturacion',adjust_all(checks))]:
        emit(root/'res','sea_diferencia_'+key,v)
if __name__=='__main__':run_diff(Path(sys.argv[1]))
