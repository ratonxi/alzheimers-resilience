from plataforma75.vcell.trayectorias import *
import time
def curves(q,area,n=999):
    rng=np.random.default_rng(20261221+int(area=='DFC'))
    # A single n×pseudobulks array per region, one random selection per donor and subtype.
    g=q.groupby(['person','r','cl'],observed=True,sort=True)
    total=g.size();labels=g[['ad','stage']].first().reset_index()
    v=np.empty((n+1,len(total),len(G)+1),np.int64)
    for i,(_,a)in enumerate(g):
        x=a[G+['u']].to_numpy(dtype=np.int64)
        if len(x)<=60:v[:,i]=x.sum(axis=0)
        else:
            v[0,i]=x[np.linspace(0,len(x)-1,60,dtype=int)].sum(axis=0)
            sel=np.stack([rng.choice(len(x),60,replace=False)for _ in range(n)])
            v[1:,i]=x[sel].sum(axis=1)
    logs=np.log2(v[:,:,:-1]/v[:,:,[-1]]*1.e6+.5)
    y={k:logs[:,:,j]for j,k in enumerate(G)}
    avg=np.mean([y[k]for k in REF],axis=0);m=.5*(y['SCG2']+y['SCG3'])
    vals={'log2_'+k:z for k,z in y.items()}
    vals.update(G=(2*m+y['VGF'])/3.-avg,S=m-avg,V=y['VGF']-m,RPH3A_rel_SSV=y['RPH3A']-avg)
    for key in ['PCSK1','PCSK2','CPE']:vals[key+'_rel_SCG']=y[key]-m
    stats0={}
    for cl in TYPES:
        mask=(labels.cl.eq(cl)&labels.stage.notna()).to_numpy()
        d=stats.rankdata(labels.stage.to_numpy()[mask]);d=d-d.mean();d=d/np.linalg.norm(d)
        for k in GENES:
            r=stats.rankdata(vals[k][:,mask],axis=1)
            r-=r.mean(axis=1,keepdims=True);r/=np.linalg.norm(r,axis=1,keepdims=True)
            a=r@d
            p=2*stats.t.sf(np.abs(a)*np.sqrt((len(d)-2.)/(1.-a*a)),len(d)-2)
            stats0[(A,cl,area,k)]=(a,p)
    lk=labels.pivot(index=['person','ad'],columns='cl',values='r')
    ix=labels.reset_index(names='id').pivot(index=['person','ad'],columns='cl',values='id')
    ix=ix[['Sst','L2/3 IT']].dropna()
    ad=ix.index.get_level_values('ad')
    for k in CORE:
        gap=vals[k][:,ix.Sst.to_numpy(int)]-vals[k][:,ix['L2/3 IT'].to_numpy(int)]
        a=gap[:,ad=='High'];b=gap[:,ad.isin(['Not AD','Low'])]
        p=stats.mannwhitneyu(a,b,axis=1).pvalue
        stats0[(B,'Sst_minus_L23_IT',area,k)]=(a.mean(axis=1)-b.mean(axis=1),p)
    return stats0
def run(cache,out,n):
    t0=time.monotonic();all_={}
    baseline=pd.read_csv(out/'r75_trayectorias.tsv',sep='\t')
    for area in ('STG','DFC'):
        a=read_local(cache,area);a=a[a.u.ge(4000)]
        info=curves(a,area,n)
        print('Repeticiones',area,len(info),n,round(time.monotonic()-t0,1),flush=True)
        all_.update(info)
    versions={v:baseline[baseline.version.eq(v)].set_index(KEY) for v in VERSIONS}
    results=[];n_ties=0
    for target,(a,p) in all_.items():
        seq=versions['suma_UMI'].loc[target]
        full=versions['sin_tope'].loc[target]
        demand(abs(seq.coef-a[0])<1.e-10 and abs(seq.p-p[0])<1.e-9,'Reproducción lineal '+str(target))
        b=a[1:];ns=p[1:]
        demand(np.isfinite(b).all(),'Indefinición de rho')
        lo,mid,hi=np.quantile(b,[.025,.50,.975])
        results.append(dict(zip(KEY,target),n=int(seq.n),lineal=a[0],p_lineal=p[0],todos=full.coef,p_todos=full.p,
                       sorteos=n,li=lo,mediana=mid,ls=hi,minimo=b.min(),maximo=b.max(),frac_positiva=np.mean(b>0.),
                       frac_mismo_signo=np.mean(np.sign(b)==np.sign(full.coef)),frac_p05=np.mean(ns<.05),
                       percentil_lineal=(np.sum(b<a[0])+.5*np.sum(b==a[0]))/n,fuera=bool(lo>a[0]or hi<a[0]),
                       sesgo=mid-full.coef,cambio_lineal=a[0]-full.coef))
    f=pd.DataFrame(results)
    demand(len(f)==88 and not f.duplicated(KEY).any(),'Control de filas')
    exported(f,out,'trayectorias_azar')
    print(f.groupby('region').agg(fuera=('fuera','sum'),n=('n','size'),mitad=('frac_mismo_signo','median'),minimo=('frac_mismo_signo','min')).to_string(),flush=True)
if __name__=='__main__':run(Path(sys.argv[1]),Path(sys.argv[2]),int(sys.argv[3]))
