"""Mismo núcleo frente a otro de la misma muestra y subtipo. Mantiene el censo ordenado de 357 muestras."""
from r84_pfc_principal import *
import r84_sea_igualada as sea
N=357
def collect(pid,z,x,y,xy,match=False):
    if not len(pid):return np.zeros((N,5))
    def agg(v,ok):return np.bincount(pid[ok],weights=np.asarray(v)[ok],minlength=N)
    n=np.bincount(z)[z]
    if match:
        ny=np.bincount(z,weights=y)[z]
        nx=np.bincount(z,weights=x*(y==0))[z]
        ok=(ny>0)&(n>ny)
        comp=y*nx/np.maximum(n-ny,1)
        prod=xy
    else:
        nx=np.bincount(z,weights=x)[z]
        ok=n>=2
        comp=y*(nx-x)/np.maximum(n-1,1)
        prod=x*y
    result=np.stack([agg(v,ok)for v in [np.ones(len(n)),y,xy,prod,comp]],1)
    require(result.shape==(N,5),'Eje de muestras')
    return result
def by_type(d,level,batch):
    pid=d.pid.to_numpy(int)
    u=d.U.to_numpy(np.int64)
    x=d.RUNX2.to_numpy(np.int64)
    y=d.VGF.to_numpy(np.int64)
    groups=[pid]
    if batch:groups.append(d.batch.to_numpy(int))
    if level<0:
        g=d.G.to_numpy(int)-(x>0)-(y>0)
        dep=u-x-y
        for arr in [dep,g]:
            require(np.all(arr>0),'Calidad')
            groups.append(np.floor(10*np.log(arr)).astype(int))
        z=sea.coarsen(groups)
        a=(x>0).astype(float);b=(y>0).astype(float)
        return {'igualada':collect(pid,z,a,b,a*b,True)}
    if not len(d):return {'deteccion':np.zeros((N,5)),'tasa':np.zeros((N,5))}
    z=sea.coarsen(groups)
    a,b,c=sea.joint(u,x,y,level)
    ans={'deteccion':collect(pid,z,a,b,c),'tasa':collect(pid,z,x/u,y/u,x*y/(u*(u-1.)))}
    return ans
def paired(a,b,scale):
    ok=(a[:,1]>0)&(b[:,1]>0)
    n=ok.sum()
    w=min(a[ok,1].sum(),b[ok,1].sum())
    base=dict(personas=n,peso=w,suficiente=bool(n>=30 and (w>=50 or scale!=1.)))
    if n<3:return dict(**base,p=np.nan)
    u=a[ok];v=b[ok]
    def delta(m,t):return scale*(m@(t[:,2]-t[:,4]))/(m@t[:,1])
    def values(m):return delta(m,u)-delta(m,v)
    one=np.ones(n);est=values(one)
    lo=values(np.ones((n,n))-np.eye(n))
    pseudo=n*est-(n-1)*lo
    se=pseudo.std(ddof=1)/np.sqrt(n)
    p=2*stats.t.sf(abs(pseudo.mean()/se),n-1)if se>1.e-14 else np.nan
    boot=np.random.default_rng(8643448).multinomial(n,np.full(n,1./n),size=19999)
    li,ls=np.quantile(values(boot),[.025,.975])
    return dict(**base,p=p,li=li,ls=ls,diferencia=est,componente_pv=delta(one,u),componente_vip=delta(one,v),se_jack=se,
            media_pseudo=pseudo.mean(),min_sin_una=lo.min(),max_sin_una=lo.max())
def one_group(a,scale):
    j=sea.calculations(a,scale,True)
    j['suficiente']=bool(j['personas']>=30 and (j.get('peso',0.)>=50 or scale!=1.))
    return j
def types(root):
    d=load_private(root,'pfc_arn')
    t=demographics(root)
    require(set(d['sub'])==set(INN)and t.index.equals(pd.RangeIndex(N)),'Etiquetas')
    groups={'todas':np.ones(N,bool),'desde_65':t.Age.ge(65).to_numpy(),'antes_65':t.Age.lt(65).to_numpy(),
        'HBCC':t.cohort.eq('HBCC').to_numpy(),'NABEC':t.cohort.eq('NABEC').to_numpy()}
    rows=[];coverage=[]
    variable=d.groupby('pid').batch.nunique().gt(1).any()
    for batch in ([False,True]if variable else[False]):
        for level in [4000,2000,8000,-1]:
            data={}
            for typ in INN:
                q=d[d['sub'].eq(typ)&d.U.ge(level)]
                q=q.reset_index(drop=True)
                info=by_type(q,level,batch)
                for key,arr in info.items():data.setdefault(key,{})[typ]=arr
                coverage.append(dict(tipo=typ,umbral=level,lote=batch,nucleos=len(q),muestras=q.pid.nunique(),con_vgf=q.VGF.gt(0).sum(),
                     con_runx2=q.RUNX2.gt(0).sum(),ambos=(q.VGF.gt(0)&q.RUNX2.gt(0)).sum(),varios_lotes=q.groupby('pid').batch.nunique().gt(1).sum()))
            for method,arms in data.items():
                scale=10000. if method=='tasa'else 1.
                for label,idx in groups.items():
                    if level!=4000 and label!='todas':continue
                    k=dict(umbral=level,lote=batch,grupo=label,medida=method)
                    for typ in INN:rows.append(dict(**k,tipo=typ,**one_group(arms[typ][idx],scale)))
                    test=paired(arms[INN[1]][idx],arms[INN[3]][idx],scale)
                    rows.append(dict(**k,tipo='PVALB_menos_VIP',**test))
            print(level,batch,'OK',flush=True)
    t=revise(rows,['umbral','lote','grupo','medida'],5)
    t['holm_total']=holm(t.p.fillna(1.))
    # El número de detecciones se sigue evaluando en la escala de 4.000 aunque la medida de respuesta sea la tasa.
    sizes=t[t.medida.eq('deteccion')].set_index(['umbral','lote','grupo','tipo']).peso
    for i,r in t[t.medida.eq('tasa')].iterrows():
        if not sizes.loc[(r.umbral,r.lote,r.grupo,r.tipo)]>=50:t.at[i,'suficiente']=False
    out=root/'res'
    emit(out,'pfc_tamano',coverage);emit(out,'pfc_interna',t)
    print(t[t.umbral.eq(4000)&t.grupo.eq('todas')&~t.lote][['tipo','medida','personas','peso','misma','otra','diferencia','li','ls','holm','suficiente']].round(5).to_string(index=False),flush=True)

def testing2():
    rng=np.random.default_rng(864)
    pid=rng.integers(0,7,500);batch=rng.integers(0,6,len(pid))
    z=sea.coarsen([pid,batch])
    x=rng.poisson(.7,len(pid));y=rng.poisson(.24,len(pid));u=rng.integers(4890,12960,len(pid))
    args=sea.joint(u,x,y,4000)
    old=sea.decomposed(pid,z,*args)
    result=collect(pid,z,*args)
    np.testing.assert_allclose(result[:84],old)
    assert not result[84:].any()
    a=(x>0)*1.;b=(y>0)*1.
    d=collect(pid,z,a,b,a*b,True)
    p=sea.counting(pid,z,x,y)
    np.testing.assert_allclose(p[:,:3],d[:84,[1,2,4]])
    q=paired(result,d,1.)
    require(q['personas']==7 and not q['suficiente'],'Comparación de tamaño')
    np.testing.assert_allclose(q['diferencia'],sea.mean_d(result[:84][:,[1,2,4]])-sea.mean_d(p))
    print('Coinciden las definiciones de Seattle y PFC',flush=True)
if __name__=='__main__':
    testing2()
    if len(sys.argv)>1:types(Path(sys.argv[1]))
