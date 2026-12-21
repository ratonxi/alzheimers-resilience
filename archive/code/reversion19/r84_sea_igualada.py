"""Comparación de la misma célula frente a otra del mismo grupo tras muestreo sin reemplazo."""
from r84_sea_nucleos import *
from itertools import combinations
def missing(total,amount,k):
    total=np.asarray(total,dtype=np.int64)
    amount=np.asarray(amount,np.int64)
    require(np.min(total)>=k and np.min(amount)>=0 and np.min(total-amount)>=0,'Tamaño')
    ans=np.ones(len(amount))
    for j in range(amount.max()):
        where=np.flatnonzero(amount>j)
        den=total[where]-j
        ans[where]*=np.maximum(den-k,0)/den
    return ans
def joint(total,x,y,k):
    a=1.-missing(total,x,k);b=1.-missing(total,y,k)
    xy=a+b-1.+missing(total,x+y,k)
    require(np.all(xy>=np.maximum(0.,a+b-1.)-1.e-12)and np.all(xy<=np.minimum(a,b)+1.e-12),'Cotas')
    require(np.all(xy<=a*b+1.e-12),'Competencia')
    return a,b,np.minimum(np.minimum(a,b),np.maximum(0.,xy))
def test():
    # Enumeración por posiciones físicas de cada molécula y comprobación con scipy.
    for n in range(2,10):
        for k in range(2,n+1):
            pairs=[(i,j)for i in range(n+1)for j in range(n+1-i)]
            x,y=np.array(pairs).T
            xx=np.full_like(x,n)
            a,b,c=joint(xx,x,y,k)
            for i,(l,r)in enumerate(pairs):
                cases=list(combinations(range(n),k))
                aa=np.array([any(v<l for v in obs)for obs in cases])
                bb=np.array([any(l<=v<l+r for v in obs)for obs in cases])
                np.testing.assert_allclose([aa.mean(),bb.mean(),(aa&bb).mean()],[a[i],b[i],c[i]],atol=2.e-14)
    rng=np.random.default_rng(216548)
    n=rng.integers(4000,135001,size=500)
    x=rng.integers(0,200,size=len(n))
    np.testing.assert_allclose(missing(n,x,4000),stats.hypergeom.pmf(0,n,x,4000),atol=3.e-9,rtol=3.e-9)
    xx=np.array([.01,.03,.04,.05,.06]);yy=np.array([.6,.7,.8,.9,.98])
    b=np.array([0,0,1,1,1]);pid=np.array([1,1,3,3,3])
    t=decomposed(pid,b,xx,yy,.8*xx*yy)
    manual=np.sum([yy[i]*np.mean(xx[(b==b[i])&(np.arange(5)!=i)])for i in range(5)])
    np.testing.assert_allclose(t.sum(0),[5,yy.sum(),.8*(xx@yy),xx@yy,manual],rtol=1.e-14)
def decomposed(pid,bins,x,y,jointxy):
    n=np.bincount(bins)[bins]
    ok=n>1
    totx=np.bincount(bins,weights=x)[bins]
    between=y*(totx-x)/np.maximum(n-1,1)
    def agg(v):return np.bincount(pid[ok],weights=v[ok],minlength=84)
    t=np.stack([agg(f)for f in (np.ones(len(n)),y,jointxy,x*y,between)],1)
    require(len(t)==84,'Ejes')
    return t
def calculations(v,scale,full):
    z=v[v[:,1]>0];n=len(z)
    if n<2:return dict(personas=n,p=np.nan)
    total=v.sum(0)
    N,s,a,b,c=total
    j=z[:,2]-z[:,4];j0=z[:,3]-z[:,4]
    loo=scale*(j.sum()-j)/(s-z[:,1])
    summary=dict(personas=n,nucleos=N,peso=s,misma=scale*a/s,otra=scale*c/s,
             diferencia=scale*(a-c)/s,competencia=scale*(a-b)/s,entre_tasas=scale*(b-c)/s,
             media_persona=scale*np.mean(j/z[:,1]),min_sin_una=loo.min(),max_sin_una=loo.max())
    np.testing.assert_allclose(summary['diferencia'],summary['competencia']+summary['entre_tasas'],atol=1.e-12)
    if full:
        w=np.random.default_rng(894195).multinomial(n,np.full(n,1./n),size=19999)
        draw=scale*(w@j)/(w@z[:,1])
        crit=np.quantile(draw,[.025,.975])
        summary.update(li=crit[0],ls=crit[1],p=sign(j))
    return summary
def measures(d,level):
    y=d.VGF.to_numpy(np.int64);x=d.RUNX2.to_numpy(np.int64)
    t=d.u.to_numpy(np.int64);pid=d.pid.to_numpy(int)
    a,b,c=joint(t,x,y,level)
    g=codes(d)
    terms=[('deteccion',a,b,c,1.),('tasa',x/t,y/t,(x*y)/(t*(t-1.)),10000.)]
    for label,fields in [('principal',['pid','load','sub']),('sin_subtipo',['pid','load']),('sin_lote',['pid','sub']),('persona',['pid'])]:
        if level!=4000 and label!='principal':continue
        bins=coarsen([g[k]for k in fields])
        for scale,r,v,rv,den in terms:
            z=decomposed(pid,bins,r,v,rv)
            row=calculations(z,den,label=='principal')
            yield dict(modelo=label,medida=scale,**row)
def reweight(d):
    x=d.RUNX2.to_numpy(np.int64);y=d.VGF.to_numpy(np.int64)
    t=d.u.to_numpy(np.int64);pid=d.pid.to_numpy(int)
    g=d.g.to_numpy(np.int64)
    cs=codes(d)
    out={}
    for rule in ['principal','ancho','estrecho','desplazado']:
        q=strata(cs,pid,x,y,g,t,rule)
        b=strata(cs,pid,x,y,g,t,'subtipo_biblioteca')
        ok=np.bincount(q,weights=y==0)[q]>0
        z=counting(pid,q,x,y).sum(0)
        all0=counting(pid,b,x,y).sum(0)
        fixed=counting(pid[ok],coarsen([b[ok]]),x[ok],y[ok]).sum(0)
        require(z[0]==fixed[0] and z[1]==fixed[1],'Mismos positivos')
        if not min(all0[0],fixed[0],z[0]):continue
        vals=[(u[1]-u[2])/u[0]for u in [all0,fixed,z]]
        yield dict(modelo=rule,todos_amplios=all0[0],mismos_positivos=fixed[0],antes=vals[0],mismos_con_amplios=vals[1],
                      ajustado=vals[2],seleccion=vals[1]-vals[0],ajuste=vals[2]-vals[1])
def run(root,cl):
    rows=[];sens=[]
    data=retrieve(root,cl,COLS0)
    for (r,assay),q in data[~data.failure].groupby(['r','assay'],observed=True):
        if not len(q):continue
        k=dict(region=r,metodo=assay,tipo=cl)
        print(cl,r,assay,len(q),flush=True)
        for t in reweight(q):sens.append(dict(**k,**t))
        for k0 in [2000,4000,8000]:
            use=q[q.u>=k0]
            if len(use)<50:continue
            for z in measures(use,k0):
                rows.append(dict(**k,umbral=k0,disponibles=len(use),**z))
    s=pd.DataFrame(rows)
    emit(root/'res','sea_igualada_'+cl,s)
    emit(root/'res','sea_estratos_'+cl,sens)
    print(s[(s.umbral==4000)&s.modelo.eq('principal')&s.region.isin(['MTG','DFC','STG','ITG'])&s.metodo.ne('10xMulti')][
        ['region','tipo','medida','personas','nucleos','misma','otra','diferencia','competencia','li','ls','p']].round(6).to_string(index=False),flush=True)
def finalize(root):
    q=pd.concat([pd.read_csv(root/f'res/r84_sea_igualada_{cl}.tsv',sep='\t',low_memory=False)for cl in SUB],ignore_index=True)
    a=q[q.modelo.eq('principal')&q.umbral.eq(4000)].copy()
    f=a[a.region.isin(['MTG','DFC'])&a.metodo.eq('10Xv3.1')].copy()
    require(len(f)==16,'Panel')
    f['holm8']=f.groupby('medida').p.transform(lambda x:p_adjust(x,m=8))
    emit(root/'res','sea_igualada_principal',f)
    a['holm_todo']=p_adjust(a.p)
    emit(root/'res','sea_igualada_zonas',a)
if __name__=='__main__':
    test()
    root=Path(sys.argv[1])
    for cl in sys.argv[2:]:
        if cl=='--cerrar':finalize(root)
        else:run(root,cl)
