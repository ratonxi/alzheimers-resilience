"""Asociación con memoria y estabilidad de la coincidencia SCG2–VGF por donante de SEA-AD."""
from pathlib import Path
import numpy as np,pandas as pd,sys,hashlib,time
from scipy import stats
from r84_pfc_edad import regress,fields,require,dfres,emit,holm
import r84_sea_igualada as sea
NEED='pid r assay load sub u g failure mt dbl ad RUNX2 VGF SCG2 GAD1 GAD2 SLC17A7 PVALB SST'.split()
ZONES={'MTG':'10Xv3.1','DFC':'10Xv3.1','ITG':'10xV3.1_HT','STG':'10xV3.1_HT'}
CLASSES=['Pvalb','Sst','Vip','Lamp5']
DEMO=['edad','mujer','estudios']
PATH=DEMO+['braak','cerad']
CORT=PATH+['derecho','cortical']
ALL=CORT+['inferior']
COP=['late','lewy','microinfartos','arteriolas','caa']
MARG=['f_sc','f_vgf']
def read_inputs(root,cl):
    tab=dfres(root,'sea_umi_'+cl).iloc[0]
    f=root/'local'/(cl+'_UMI.parquet')
    with f.open('rb') as s:require(hashlib.file_digest(s,'sha256').hexdigest()==tab.local_sha256,'Archivo de núcleos')
    d=pd.read_parquet(f,columns=NEED,use_threads=False)
    require(d.pid.between(0,83).all()and len(d)==tab.nucleos and d.failure.sum()==tab.con_fallo,'Censo')
    ph=pd.read_csv(root/'local/sec_memoria.tsv',sep='\t')
    pm=pd.read_csv(root/'local/qc84.tsv',sep='\t')
    require(len(ph)==len(pm)==84 and ph.memoria.notna().sum()==69 and ph[ALL+['memoria']].dropna().shape[0]==64,'Censo de personas')
    np.testing.assert_allclose(ph.pmi,pm.pmi,atol=1.e-11,rtol=1.e-11)
    require(np.array_equal(pm.iloc[d.pid.to_numpy(),1].astype(str).to_numpy(),d.ad.astype(str).to_numpy()),'Orden de donantes')
    return d,ph
def assay(d,xgene='SCG2',observed=False):
    require(d.u.min()>=4000 and d.assay.nunique()==1 and d.r.nunique()==1,'Técnica o profundidad')
    pid=d.pid.to_numpy(int)
    gp=sea.codes(d)
    bins=sea.coarsen([gp[k]for k in ['pid','load','sub']])
    x=d[xgene].to_numpy(np.int64)
    y=d.VGF.to_numpy(np.int64)
    if observed:
        xy=((x>0)&(y>0)).astype(float);x=(x>0).astype(float);y=(y>0).astype(float)
    else:x,y,xy=sea.joint(d.u.to_numpy(np.int64),x,y,4000)
    return pid,bins,x,y,xy
def ratio(a,b):
    return np.divide(a,b,where=b>1.e-13,out=np.full_like(np.asarray(a,float),np.nan))
def metrics(pid,bins,x,y,xy,raw=None):
    n=np.bincount(bins)[bins]
    ok=n>=2
    def sums(v):return np.bincount(pid[ok],weights=v[ok],minlength=84)
    t=sea.decomposed(pid,bins,x,y,xy)
    N,ny,c,e,o=t.T
    nx=sums(x)
    term=x*(np.bincount(bins,weights=y)[bins]-y)/np.maximum(1,n-1)
    np.testing.assert_allclose(sums(term),o,atol=1.e-10,rtol=1.e-11)
    s=pd.DataFrame(dict(num=N,peso=ny,peso_x=nx,f_sc=ratio(nx,N),f_vgf=ratio(ny,N),f_ambos=ratio(c,N),f_media=ratio(.5*(nx+ny),N),
        delta=ratio(c-o,ny),al_reves=ratio(c-o,nx),exceso=ratio(c-o,N),sin_competencia=ratio(e-o,ny)))
    if raw is not None:
        for lab in ['u','g','mt','dbl']:
            val=raw[lab].to_numpy(float)
            s['qc_'+lab]=ratio(sums(np.log(val)if lab in ('u','g')else val),N)
        s['f_PV']=ratio(sums(raw.PVALB.gt(0).to_numpy(float)),N)
    return t,s
def continuous(a):
    s=np.std(a,axis=0)
    return (a-a.mean(0))/np.where(s>1.e-12,s,1.)
def predict(y,c,x):
    # C y X se leen antes de ordenar. El último rango de X es la variable incorporada al segundo modelo.
    n=len(y);idx=np.arange(n)
    ss=np.empty((n,2))
    for k in range(n):
        mask=idx!=k
        z=c[mask];sd=z.std(axis=0)
        z=(c-z.mean(axis=0))/np.where(sd>1.e-12,sd,1.)
        w=x[mask]
        r=np.zeros(x.shape)
        r[mask]=(stats.rankdata(w,axis=0)-.5)/(n-1)
        r[k]=((w<x[k]).sum(0)+.5*(w==x[k]).sum(0))/(n-1)
        a=np.column_stack([np.ones(n),z,r])
        for j,g in enumerate([a[:,:-1],a]):
            ss[k,j]=g[k]@np.linalg.lstsq(g[mask],y[mask],rcond=1.e-9)[0]-y[k]
    mse=(ss**2).mean(axis=0);mae=np.abs(ss).mean(axis=0)
    dd=ss[:,0]**2-ss[:,1]**2
    loo=dd.sum()-dd
    return dict(ecm0=mse[0],ecm1=mse[1],eam0=mae[0],eam1=mae[1],ganancia=1.-mse[1]/mse[0],
         menos_error=int((abs(ss[:,1])<abs(ss[:,0])).sum()),min_ganancia_sin_error=loo.min()/(n-1),max_ganancia_sin_error=loo.max()/(n-1))
def model(q,xx='delta',cc=ALL,marg=False,restrict=(),loo=False,reference=False):
    mx=(MARG if marg else [])+[xx]
    d=q[list(dict.fromkeys([*mx,'memoria',*cc,*restrict]))].dropna().astype(float)
    n=len(d)
    row=dict(n=n,suficiente=False,p=np.nan,beta=np.nan)
    if n<12:return row
    raw=d[mx].to_numpy()
    r=stats.rankdata(raw,axis=0)
    den=(np.subtract(*np.quantile(r[:, -1],[.75,.25])) if reference else n*.5)
    if den<=0:return row
    x=r[:,-1]/den
    y=d.memoria.to_numpy()
    clinical=d[cc].to_numpy()
    h=np.column_stack([clinical,r[:,:-1]])
    w=regress(x,y,h)
    if w is None or w['hc3'][0]<=1.e-12:return row
    info=fields(w,0)
    if loo and n>=20:info.update(predict(y,clinical,raw))
    row.update(info);row['suficiente']=bool(n>=30 and info['df']>=10)
    return row
def regress_test():
    rng=np.random.default_rng(885460)
    k=57
    d=pd.DataFrame(rng.normal(size=(k,11)),columns=ALL+MARG+['delta'])
    d['memoria']=.70*stats.rankdata(d.delta)/k+1.4*d.edad+.09*rng.normal(size=k)
    for add in [False,True]:
        res=model(d,marg=add,loo=True)
        assert .28<res['beta']<.42 and res['p']<1.e-7 and res['ganancia']>.40
        val=stats.rankdata(d.delta)/(.5*k)
        ctrl=np.column_stack([np.ones(k),d[ALL],stats.rankdata(d[MARG].to_numpy(),axis=0)]) if add else np.column_stack([np.ones(k),d[ALL]])
        full=np.column_stack([ctrl,val])
        out=[]
        for i in range(k):
            z=np.arange(k)!=i
            out.append(np.linalg.lstsq(full[z],d.memoria.to_numpy()[z],rcond=None)[0][-1])
        np.testing.assert_allclose([min(out),max(out),np.linalg.norm(out-res['beta'])],[res['min_sin_una'],res['max_sin_una'],res['hc3']],atol=1.e-10)
    print('Prueba de pendiente, HC3 y exclusiones individuales correcta',flush=True)
def verify_previous(d,ph,ref,cl,r):
    a=assay(d,'RUNX2')
    _,s=metrics(*a)
    q=ph.join(s)
    u=ref[ref.region.eq(r)&ref.tipo.eq(cl)]
    for v in u.itertuples():
        g=q[q.peso>=v.minimo]
        z=g[ALL+['memoria','delta','peso']].dropna()
        assert len(z)==v.n
        if len(z):np.testing.assert_allclose([z.peso.median(),z.delta.median()],[v.mediana_peso,v.mediana_delta],atol=2.e-10)
        if v.n>=30 and np.isfinite(v.p):
            f=model(g,reference=True)
            np.testing.assert_allclose([f['beta'],f['p']],[v.b,v.p],atol=2.e-8)
    require(len(u)==3,'Verificación del número previo de personas')
def reliability(assay0,ok,seed,k=100):
    # Dos mitades disjuntas, asignando al azar el lado con una célula más en cada estrato impar.
    pid,bins,x,y,xy=assay0
    values=['delta','f_sc','f_vgf','f_ambos','f_media','exceso','al_reves']
    rng=np.random.default_rng(seed)
    n=np.bincount(bins)
    base=np.repeat(n.cumsum()-n,n)
    out=[];counts=[];detail=[]
    for i in range(k):
        order=np.argsort(bins+rng.random(len(bins)),kind='stable')
        side=np.empty(len(bins),bool)
        side[order]=((np.arange(len(base))-base+rng.integers(2,size=len(n))[bins[order]])%2).astype(bool)
        if i==0:assert np.max(np.abs(np.bincount(bins,weights=side)*2-n))<=1
        a,b=[metrics(*(v[t]for v in assay0))[1]for t in (side,~side)]
        va=a.loc[ok,values].to_numpy();vb=b.loc[ok,values].to_numpy()
        if not len(va):return []
        support=np.isfinite(va)&np.isfinite(vb)
        count=support.sum(0);counts.append(count)
        ra=stats.rankdata(np.where(support,va,np.nan),axis=0,nan_policy='omit')
        rb=stats.rankdata(np.where(support,vb,np.nan),axis=0,nan_policy='omit')
        ra=np.where(support,ra-.5*(1+count),0.)
        rb=np.where(support,rb-.5*(1+count),0.)
        rc=ratio((ra*rb).sum(0),np.linalg.norm(ra,axis=0)*np.linalg.norm(rb,axis=0))
        out.append(np.where(count>=10,rc,np.nan))
    for j,key in enumerate(values):
        w=np.array(out)[:,j]
        w=w[np.isfinite(w)]
        v=np.array(counts)[:,j]
        row=dict(indice=key,particiones=k,con_soporte=len(w),elegibles=int(ok.sum()),n_mediana=np.median(v),n_min=v.min(),n_max=v.max())
        if len(w):
            lo,mid,hi=np.quantile(w,[.025,.50,.975])
            row.update(rho_mediana=mid,p025=lo,p975=hi,menores_cero=(w<0).sum())
        detail.append(row)
    return detail
def summarize(a):
    t,s=metrics(*a)
    p=sea.calculations(t,1.,True)
    p.update(peso_sc=s.peso_x.sum(),marginal_sc=s.peso_x.sum()/s.num.sum(),marginal_vgf=s.peso.sum()/s.num.sum(),
             juntos=t[:,2].sum(),peso_3=(s.peso>=3).sum(),n_50=(s.num>=50).sum())
    return p
def cell_checks(d,cl):
    # Se toma la mediana en el conjunto elegible previo a seleccionar por PVALB.
    low=d.dbl<=d.groupby('pid',observed=True).dbl.transform('median')
    clean=low&d.SLC17A7.eq(0)&(d.GAD1.gt(0)|d.GAD2.gt(0))
    keep=clean&d.PVALB.ge(2)
    sets={'todos':np.ones(len(d),bool),'PVALB_0':d.PVALB.eq(0),'PVALB_2':d.PVALB.ge(2),'estricto':keep,
        'PVALB_0_limpio':clean&d.PVALB.eq(0),'resto':~keep}
    res=[];pair={}
    for tag,flag in sets.items():
        s=d[flag].copy()
        if len(s)<50:continue
        for obs in [False,True]:
            a=assay(s,observed=obs)
            row=dict(modelo=tag,n_antes=len(s),umbral='observada'if obs else'4000',mediana_u=s.u.median(),
                    ambos_observados=(s.VGF.gt(0)&s.SCG2.gt(0)).sum(),VGF=s.VGF.gt(0).sum(),SCG2=s.SCG2.gt(0).sum())
            w,b=metrics(*a)
            if (w[:,1]>0).sum()>=10:
                z=sea.calculations(w,1.,True)
                row.update(z)
                pair[tag,obs]=b
            res.append(row)
    out=[]
    for i,(l,r)in enumerate([('PVALB_2','PVALB_0'),('estricto','PVALB_0_limpio'),('estricto','resto')]):
        for obs in [False,True]:
            if (l,obs)not in pair or(r,obs)not in pair:continue
            u=pair[l,obs];v=pair[r,obs]
            for m in [0,1,3]:
                ok=(u.peso>=m)&(v.peso>=m)&u.delta.notna()&v.delta.notna()
                if ok.sum()<10:continue
                a=u.loc[ok,'delta'].to_numpy();b=v.loc[ok,'delta'].to_numpy()
                z=a-b
                e=stats.ttest_1samp(z,0.)
                q=e.confidence_interval()
                out.append(dict(izq=l,der=r,umbral='observada'if obs else'4000',minimo=m,n=len(z),media_a=a.mean(),media_b=b.mean(),
                              b=z.mean(),li=q.low,ls=q.high,p=e.pvalue,suficiente=len(z)>=30))
    return res,out
def plan_sensitivity():
    return {'sin_ajustes':([],[]),'sin_lesiones':(DEMO,[]),'lesiones':(PATH,[]),'corteza':(CORT,[]),
       'sin_ajustes_mismos':([],ALL),'sin_lesiones_mismos':(DEMO,ALL),'lesiones_mismos':(PATH,ALL),'corteza_mismos':(CORT,ALL),
       'principal':(ALL,[]),'corteza_resto':(PATH+['derecho','fuera_ITG','inferior'],[]),
       'calidad':(ALL+['pmi','qc_u','qc_g','qc_mt','qc_dbl'],[]),'otras':(ALL+COP,[]),'visitas':(ALL+['visitas','anos_visitas'],[]),
       'mismos_tau':(ALL,['AT8_ITG']),'con_tau':(ALL+['AT8_ITG'],[]),'marca':(ALL+['f_PV'],[])}
def run(root,cl):
    d,ph=read_inputs(root,cl)
    ctrl=dfres(root,'sea_cognicion_nucleos')
    rows={k:[]for k in ['principal','indices','ajustes','estabilidad','coincidencia','identidad','diferencias']}
    coverage={}
    for ordinal,(r,tech)in enumerate(ZONES.items()):
        h=d[d.r.eq(r)&d.assay.eq(tech)&(~d.failure)&d.u.ge(4000)].copy()
        require(len(h)>0,'Falta región')
        print(cl,r,len(h),flush=True)
        if ordinal<2:verify_previous(h,ph,ctrl,cl,r)
        labels=dict(tipo=cl,region=r,metodo=tech)
        a=assay(h)
        t,s=metrics(*a,raw=h)
        q=ph.join(s)
        rows['coincidencia'].append(dict(**labels,**summarize(a)))
        for threshold in [1,3,10]:
            f=q[q.num.ge(50)&q.peso.ge(threshold)]
            pop=f[ALL+['memoria','delta','peso','num']].dropna()
            lab=dict(**labels,minimo=threshold,con_senal=len(f),nucleos=pop.num.sum(),peso_mediano=pop.peso.median(),delta_mediana=pop.delta.median())
            for marg in [False,True]:
                z=model(f,marg=marg,loo=True)
                rows['principal'].append(dict(**lab,marginales=marg,**z))
            if threshold!=3:continue
            coverage[r]=set(pop.index)
            for x in ['delta','f_sc','f_vgf','f_ambos','f_media','exceso','al_reves','sin_competencia']:
                w=model(f,xx=x,loo=True)
                rows['indices'].append(dict(**lab,indice=x,**w))
            for k,(cc,rr)in plan_sensitivity().items():
                for marg in (False,True):
                    z=model(f,cc=cc,marg=marg,restrict=rr,loo=False)
                    rows['ajustes'].append(dict(**labels,modelo=k,marginales=marg,**z))
            if len(pop)>=10:
                pairs=reliability(a,q.index.isin(pop.index),886470+ordinal*151+CLASSES.index(cl)*710)
                rows['estabilidad'].extend(dict(**labels,**x)for x in pairs)
        if cl=='Pvalb':
            u,v=cell_checks(h,cl)
            rows['identidad'].extend(dict(**labels,**x)for x in u)
            rows['diferencias'].extend(dict(**labels,**x)for x in v)
    rows['solapamiento']=[dict(tipo=cl,primera=r,segunda=v,en_ambas=len(coverage[r]&coverage[v]),union=len(coverage[r]|coverage[v]))for r in ZONES for v in ZONES]
    for k,data in rows.items():
        if data:emit(root/'res','scmem_'+k+'_'+cl,data)
def combine(root):
    for k in ['principal','indices','ajustes','estabilidad','coincidencia','identidad','diferencias','solapamiento']:
        focus=k in ('identidad','diferencias')
        tables=[dfres(root,'scmem_'+k+'_'+c)for c in (['Pvalb']if focus else CLASSES)]
        y=pd.concat(tables,ignore_index=True)
        if 'p'in y:
            if k in ['coincidencia','identidad']:y['suficiente']=y.personas.ge(30)&y.peso.ge(50)
            valid=y.suficiente&y.p.notna()
            budget={'principal':96,'indices':128,'ajustes':512,'coincidencia':16,'identidad':48,'diferencias':72}[k]
            require(len(y)<=budget,'Tamaño')
            p=y.p.where(valid,1.).to_numpy()
            y['holm_total']=holm(np.r_[p,np.ones(budget-len(y))])[:len(y)]
            y.loc[~valid,'holm_total']=np.nan
            if k=='principal':
                mask=y.tipo.eq('Pvalb')&y.region.isin(['MTG','DFC'])&y.minimo.eq(3)
                require(mask.sum()==4 and len(y)==96,'Cuatro contrastes de interés')
                y.loc[mask,'holm4']=holm(p[mask])
                y.loc[~valid,'holm4']=np.nan
                print(y.loc[mask,['region','marginales','n','beta','li','ls','parcial','p','holm4','ganancia']].round(6).to_string(index=False),flush=True)
        emit(root/'res','scmem_'+k,y)
if __name__=='__main__':
    regress_test()
    root=Path(sys.argv[1])
    for cl in sys.argv[2:]:
        if cl=='juntar':combine(root)
        elif cl in CLASSES:run(root,cl)
        else:raise ValueError(cl)
