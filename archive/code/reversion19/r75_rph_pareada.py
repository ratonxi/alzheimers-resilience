from r75_rph_comun import *
from itertools import combinations
def paired(a,b):
    z=a.merge(b,on='person',suffixes=['_1','_2'],how='inner',validate='1:1')
    demand(len(z)==z.person.nunique(),'Emparejamiento')
    z=z[z.lg_t_1.notna()&z.lg_t_2.notna()].reset_index(drop=True)
    for k in ['lg_t','lg_a','rin','lg_n','lg_g','lg_u','fallos','multi',*MAIN]:
        z['d_'+k]=z[k+'_1']-z[k+'_2']
    return z
def regress_regions(q):
    r=[]
    for a,b in [('MTG','ITG'),('STG','ITG'),('MTG','STG'),('MTG','DFC'),('DFC','ITG'),('MEC','ITG')]:
        u=q[q.r==a].copy();v=q[q.r==b].copy()
        z=paired(u,v)
        if len(z)<16:continue
        for t in (1,2):
            z[f'tau{t}']=z[f'lg_t_{t}'].rank()
        z['lado1']=z['tau1']/len(z);z['lado2']=z['tau2']/len(z)
        z['drango']=z.lado1-z.lado2
        for g in MAIN[:3]:
            for src,dst in [(1,2),(2,1)]:
                target=(a,b)[src-1];extra=(a,b)[dst-1]
                for label,adj in [('misma_muestra',[]),('otra_zona',[f'tau{dst}']),
                         ('otra_calidad',[f'tau{dst}',f'lg_g_{src}',f'lg_u_{src}',f'lg_n_{src}',f'rin_{src}',f'multi_{src}'])]:
                    r.append(dict(tipo='marginal',zona=target,otra=extra,variable=g,modelo=label,
                        corr_tau=z.lado1.corr(z.lado2),**hc3(z[f'tau{src}'],z[f'{g}_{src}'],z[adj])))
            for kind in ['d_lg_t','drango']:
                for label,adj in [('simple',[]),('calidad',['d_lg_g','d_lg_n','d_lg_u','d_rin','d_multi'])]:
                    r.append(dict(tipo='diferencia_'+kind,zona=a,otra=b,variable=g,modelo=label,corr_tau=z.lado1.corr(z.lado2),
                        **hc3(z[kind],z[f'd_{g}'],z[adj],rank_x=False)))
    return pd.DataFrame(r)
def group_fit(x,yy,adj,ids):
    # Within donor, with region fixed effects included in adj. Partitioned residuals.
    ids=np.asarray(ids,dtype=int)
    _,b=np.unique(ids,return_inverse=True)
    n=len(ids);g=len(np.unique(ids))
    def ctr(v):
        return v-np.bincount(b,v)[b]/np.bincount(b)[b]
    x=np.asarray(x,float);y=ctr(np.asarray(yy,float))
    v=ctr(x)
    iqr=np.subtract(*np.quantile(x,[.75,.25]))
    a=np.stack([ctr(t)for t in np.asarray(adj,dtype=float).T],axis=1)
    u,s,_=np.linalg.svd(a,full_matrices=False)
    m=s>s[0]*1.e-9
    h=u[:,m]
    r=v-h@(h.T@v)
    df=n-g-int(m.sum())-1;ss=r@r
    demand(ss>1.e-7 and df>=6 and g>=10,'Variación insuficiente')
    beta=(r@y)/ss
    resid=y-h@(h.T@y)-r*beta
    cluster=np.bincount(b,r*resid)/ss
    se=np.linalg.norm(cluster)*np.sqrt((n-1)/df*g/(g-1))
    w=stats.t.ppf(.975,g-1)*se
    riqr=np.subtract(*np.quantile(r,[.75,.25]))
    return dict(n=n,personas=g,gdl=df,iqr=iqr,iqr_residual=riqr,rango_residual=riqr/iqr,
        var_residual=ss/np.sum((x-x.mean())**2),efecto_por_unidad=beta,se=se,li=beta-w,ls=beta+w,
        efecto_por_IQR=iqr*beta,efecto_IQR_residual=riqr*beta,p=2*stats.t.sf(abs(beta/se),g-1))
def fixed(x):
    vals=[]
    for geo in ('seis','temporales','tres_iguales','HT','10X','multioma','sin_ITG','sin_MTG'):
        if geo in ('HT','10X','multioma'):
            tech=dict(HT='10xV3.1_HT',**{'10X':'10Xv3.1','multioma':'10xMulti'})[geo]
            a=x[x.assay==tech]
        else:
            a=x
        q=aggregate(a)
        if geo in ('temporales','tres_iguales'):
            q=q[q.r.isin(['ITG','STG','MTG'])]
        if geo.startswith('sin_'):q=q[q.r!=geo[4:]]
        q=q[q.lg_t.notna()]
        q=q[q.groupby('person').r.transform('size')>=(3 if geo=='tres_iguales'else 2)].reset_index(drop=True)
        if q.person.nunique()<16:continue
        q['rt']=q.groupby('r').lg_t.rank(pct=True)
        q['otra']=q.multi.gt(0).astype(float)
        pcs,_=subpcs(q)
        q=q.join(pcs)
        region=pd.get_dummies(q.r,dtype=float,drop_first=True)
        basic=['lg_g','lg_u','rin','lg_n','fallos','multi','otra']
        for field in MAIN[:3]:
            for weight in ('lg_t','rt'):
                for label,adj in [('region',[]),('calidad',basic),('composicion',basic+pcs.columns.to_list())]:
                    j=group_fit(q[weight],q[field],pd.concat([region,q[adj]],axis=1),q.person)
                    vals.append(dict(panel=geo,x=weight,variable=field,ajuste=label,zonas=q.r.nunique(),**j))
    return pd.DataFrame(vals)
def within(x):
    v=[]
    for variant,sub in [('todos',x),('sin_fallos',x[~x.failure]),('sin_multioma',x[x.assay.ne('10xMulti')])]:
        q=aggregate(sub)
        for k,r in [('MTG','ITG'),('STG','ITG'),('MTG','STG'),('MTG','DFC')]:
            z=paired(q[q.r.eq(k)],q[q.r.eq(r)])
            for delta in [np.inf,1.,.5,.25]:
                g=z[z.d_lg_t.abs()<=delta]
                for name in MAIN[:3]:
                    y=g['d_'+name].to_numpy(float)
                    n=len(y)
                    if n>=8:
                        a=y.mean();w=stats.t.ppf(.975,n-1)*stats.sem(y)
                        lo,hi=a-w,a+w;p=stats.ttest_1samp(y,0.).pvalue
                    else:a=lo=hi=p=np.nan
                    v.append(dict(variante=variant,zona=k,otra=r,variable=name,limite_log=delta if np.isfinite(delta)else 'sin_limite',n=n,
                          mediana_dif_tau=g.d_lg_t.median()if n else np.nan,media_log2=a,porcentaje=100*np.expm1(a*np.log(2))if np.isfinite(a)else np.nan,
                          li=lo,ls=hi,p=p))
    return pd.DataFrame(v)
def run(tray,old,out):
    x=source(tray,old);x=x[x.r.isin(RGL)&(x.u>=4000)].copy()
    a=regress_regions(aggregate(x))
    a['p_holm']=p_adjust(a.p)
    emit(a,out,'pares')
    print(a.loc[(a.zona=='MTG')&(a.otra=='ITG')&a.variable.eq(RAT),['tipo','modelo','n','corr_tau','b','li','ls','p','sostiene']].round(5).to_string(index=False),flush=True)
    c=within(x)
    emit(c,out,'pares_cercanos')
    f=fixed(x)
    f['p_holm']=p_adjust(f.p)
    emit(f,out,'intrapersona')
    print(f[f.variable.eq(RAT)&f.x.eq('lg_t')&f.ajuste.eq('composicion')][['panel','n','personas','iqr_residual','var_residual','efecto_IQR_residual','p']].round(4).to_string(index=False),flush=True)
if __name__=='__main__':run(*map(Path,sys.argv[1:4]))
