"""RPH3A y área AT8. Los agregados se forman por persona, nunca se tratan núcleos como réplicas."""
from pathlib import Path
import numpy as np,pandas as pd,sys,hashlib
from scipy import stats
from plataforma75.vcell.regionales import LOCK,check,demand,MARKS
from plataforma75.vcell.trayectorias import REG,REF,read_local,grouped,G
GEN=['RPH3A']+REF
RAT='RPH3A_rel_SSV'
MAIN=[RAT,'RPH3A','SSV']+REF
TYPES=['Sst','Pvalb','L23-IT','Vip','Lamp5','Pax6','Sncg','L4-IT','L5-IT','L6-IT']
RGL=['MTG','ITG','STG','DFC','HIP','MEC']
def emit(t,dest,name):
    dest.mkdir(exist_ok=True,parents=True)
    p=dest/('r75_rph_'+name+'.tsv')
    demand(not {'Donor ID','id','key','person','sample_id','participant','tumor_id','link'}&set(t.columns),'Solo información agregada')
    s=t.to_csv(sep='\t',index=False,lineterminator='\n',float_format='%.13g').encode('utf-8')
    demand(b'H20.'not in s and b'H21.'not in s and b'H22.'not in s and b'H23.'not in s,'Comprobar identificadores')
    if p.exists():demand(p.read_bytes()==s,'Revisar cambio '+str(p))
    else:p.write_bytes(s)
    print(p.name,len(t),flush=True)
def source(tray,old):
    for k,v in LOCK.items():check(old/k,v)
    x=read_local(tray,'Sst')
    s=pd.read_parquet(old/'diez_sst.parquet',columns=['id','n','subtipo','g','method','region'])
    d=pd.read_parquet(old/'diez_resumen.parquet',columns=['id','region','method','rin','lg_t','tau','lg_a'])
    demand(len(x)==len(s)==231107 and np.array_equal(x.local,np.arange(len(x))),'Orden')
    for a,b in [('r','region'),('u','n'),('assay','method'),('genes','g')]:
        demand(np.array_equal(x[a].to_numpy(),s[b].to_numpy()),a)
    x=x[['person','r','assay','ad','stage','cog','u','genes','failure','lg_t']+MARKS].copy()
    x['id']=s.id.to_numpy();x['sub']=s.subtipo.to_numpy()
    d=d.rename(columns={'region':'r','method':'assay','lg_t':'tau_ref'})
    y=x.merge(d,on=['id','r','assay'],how='left',validate='m:1')
    ids=y[['person','id']].drop_duplicates()
    demand(ids.person.nunique()==ids.id.nunique()==len(ids)==84,'Cruce')
    np.testing.assert_allclose(y.lg_t,y.tau_ref,rtol=0,atol=0,equal_nan=True)
    np.testing.assert_allclose(y.lg_t,np.log(y.tau+.01),rtol=1.e-12,atol=1.e-12,equal_nan=True)
    demand(y.rin.notna().all()and y['sub'].nunique()==19 and y['sub'].notna().all(),'Covariables incompletas')
    return y
def logexpr(cnt,total,correction=.5):
    m=np.asarray(cnt,dtype=np.float64)
    t=np.asarray(total,dtype=np.float64)
    demand(np.isfinite(m).all()and (m>=0).all()and (t>0).all(),'UMI no válidas')
    return np.log2(m*1.e6/t[:,None]+correction)
def terms(cnt,total):
    g=logexpr(cnt,total)
    y=pd.DataFrame(g,index=cnt.index,columns=cnt.columns)
    y['SSV']=y[REF].mean(axis=1)
    y[RAT]=y.RPH3A-y.SSV
    for r in REF:
        y['solo_'+r]=y.RPH3A-y[r]
        y['sin_'+r]=y.RPH3A-y[[k for k in REF if k!=r]].mean(axis=1)
    y['media_cpm']=np.log2(1.e6*cnt.RPH3A/total+.5)-np.log2(1.e6*cnt[REF].mean(axis=1)/total+.5)
    y['pseudocuenta']=np.log2(cnt.RPH3A+.5)-np.log2(cnt[REF]+.5).mean(axis=1)
    return y
def aggregate(x,by_tech=False):
    a=x.copy()
    a['multi']=a.assay.eq('10xMulti').astype(float)
    cols=['person','r']+(['assay'] if by_tech else [])
    g=a.groupby(cols,observed=True)
    sv=g[GEN+['u']].sum()
    c=g.agg(n=('u','size'),gt=('genes','mean'),pr=('u','mean'),rin=('rin','mean'),fallos=('failure','mean'),multi=('multi','mean'),
            tau=('tau','first'),lg_t=('lg_t','first'),lg_a=('lg_a','first'),ad=('ad','first'),stage=('stage','first'),rna0=('RPH3A',lambda s:int((s>0).sum())))
    comp=a.groupby(cols+['sub'],observed=True).size().unstack('sub',fill_value=0)
    demand((comp.sum(axis=1)==c.n).all(),'Composición')
    comp=comp.div(c.n,axis=0).add_prefix('s_')
    c['lg_n']=np.log(c.n);c['lg_g']=np.log(c['gt']);c['lg_u']=np.log(c.pr)
    c['pct']=c.rna0/c.n
    c['lib']=sv.u
    c['c_rph']=sv.RPH3A
    return c.join(comp).join(terms(sv[GEN],sv.u)).reset_index()
def p_adjust(p,how='holm',m=None):
    a=np.asarray(p,dtype=float);good=np.isfinite(a);z=a[good];r=np.argsort(z,kind='stable')
    val=np.full(len(a),np.nan);n=len(z);m=n if m is None else m
    if n==0:return val
    demand(m>=n,'Número de hipótesis insuficiente')
    if how=='holm':k=np.maximum.accumulate((m-np.arange(n))*z[r])
    elif how=='bh':k=np.minimum.accumulate((m*z[r]/np.arange(1,n+1))[::-1])[::-1]
    else:raise ValueError(how)
    val[np.flatnonzero(good)[r]]=np.minimum(1.,k)
    return val
def row_r(a,b):
    # Cada fila es una muestra con reemplazo. Se recalculan los rangos con los nuevos empates.
    ar=stats.rankdata(a,axis=1);br=stats.rankdata(b,axis=1)
    ar-=ar.mean(1)[:,None];br-=br.mean(1)[:,None]
    denom=np.sqrt((ar**2).sum(1)*(br**2).sum(1))
    return np.divide((ar*br).sum(1),denom,where=denom>0.,out=np.full(len(a),np.nan))
def spearman(x,y,nboot=1999):
    ok=np.isfinite(x)&np.isfinite(y)
    x=np.asarray(x,float)[ok];y=np.asarray(y,float)[ok]
    n=len(x)
    if n<9 or np.ptp(x)==0 or np.ptp(y)==0:return dict(n=n,rho=np.nan,p=np.nan)
    r,p=stats.spearmanr(x,y)
    i=np.arange(n)
    loo=np.repeat(i,n).reshape(n,n).T
    ix=loo[~np.eye(n,dtype=bool)].reshape(n,n-1)
    l=row_r(x[ix],y[ix])
    lo=hi=np.nan
    if nboot:
        ix=np.random.default_rng(81509+n).integers(n,size=(nboot,n))
        v=row_r(x[ix],y[ix])
        lo,hi=np.nanquantile(v,[.025,.975])
    return dict(n=n,rho=r,p=p,li=lo,ls=hi,min_sin_persona=np.nanmin(l),max_sin_persona=np.nanmax(l),sd_y=np.std(y,ddof=1))
def subpcs(d,k=3):
    cols=[c for c in d.columns if c.startswith('s_')]
    x=np.sqrt(d[cols].to_numpy(dtype=float))
    u,s,_=np.linalg.svd(x-x.mean(axis=0),full_matrices=False)
    m=min(k,int((s>1.e-8).sum()))
    return pd.DataFrame(u[:,:m]*s[:m],columns=[f'comp{j}'for j in range(m)],index=d.index),float(np.sum(s[:m]**2)/np.sum(s**2))
def hc3(x,y,adj=(),rank_x=True,rank_y=False):
    x=np.asarray(x,float);y=np.asarray(y,float)
    n0=len(y)
    q=np.asarray(adj,dtype=float).reshape(n0,-1)
    use=np.isfinite(y)&np.isfinite(x)&np.isfinite(q).all(axis=1)
    x=x[use];y=y[use];q=q[use];n=len(y)
    if n<12 or np.ptp(x)==0 or np.ptp(y)==0:return dict(n=n,b=np.nan,p=np.nan)
    if rank_x:x=stats.rankdata(x)
    if rank_y:y=stats.rankdata(y)/n
    spread=np.subtract(*np.quantile(x,[.75,.25]))
    if spread==0:return dict(n=n,b=np.nan,p=np.nan)
    x=(x-x.mean())/spread
    q=q[:,np.ptp(q,axis=0)>1.e-9]
    q=(q-q.mean(0))/q.std(0)
    a=np.column_stack([np.ones(n),q])
    u,s,_=np.linalg.svd(a,full_matrices=False)
    h=u[:,s>s[0]*1.e-8]
    r=x-h@(h.T@x);ss=r@r;df=n-h.shape[1]-1
    if ss<1.e-7 or df<8:return dict(n=n,b=np.nan,p=np.nan)
    b=r@y/ss
    resid=y-h@(h.T@y)-b*r
    lev=np.sum(h*h,1)+r*r/ss
    if lev.max()>=1-1.e-8:return dict(n=n,b=np.nan,p=np.nan,leverage=lev.max())
    dy=r*resid/((1.-lev)*ss)
    se=np.linalg.norm(dy)
    if se<1.e-13:return dict(n=n,b=np.nan,p=np.nan)
    crit=stats.t.ppf(.975,df)
    return dict(n=n,b=b,se=se,li=b-crit*se,ls=b+crit*se,p=2*stats.t.sf(abs(b/se),df),
          escala_x=spread,gdl=df,sostiene=np.sqrt(ss/(x@x)),rango_residual=np.subtract(*np.quantile(r,[.75,.25])),
          leverage=lev.max(),min_sin_persona=b-dy.max(),max_sin_persona=b-dy.min())
def verification(x,dest):
    from r6_pan_completo import load_all
    src=load_all('Sst')
    verify=[]
    for (r,method),(a,u)in src.items():
        w=x.loc[x.r.eq(r)&x.assay.eq(method)&~x.failure&x.id.isin(a.index)]
        g=w.groupby('id',observed=True)
        s=g[MARKS+['u']].sum().loc[a.index]
        tau=g.lg_t.first().loc[a.index]
        cnt=g.size().loc[a.index]
        demand(np.array_equal(a.n,cnt)and np.array_equal(a.suma_X,s.u),'Número de lecturas')
        z=[k for k in MARKS if k in u.columns]
        demand(len(z)>=len(G) and set(GEN).issubset(z),'Genes disponibles')
        error=np.abs(s[z].to_numpy()-u[z].to_numpy())
        demand(error.max()==0,'Conteos distintos con pseudobulk')
        tauerr=np.nanmax(abs(a.AT8.to_numpy()-tau.to_numpy()-np.log(100.)))
        demand(tauerr<1.e-10,'Otra escala de tau')
        verify.append(dict(region=r,tecnica=method,n=len(a),nucleos=cnt.sum(),genes=len(z),valores=error.size,
                   diferentes=np.sum(error!=0),maximo=error.max(),error_log_tau=tauerr))
    emit(pd.DataFrame(verify),dest,'verificacion')
def run(tray,old,out):
    x=source(tray,old)
    verification(x,out)
    print('Listas las medidas de 231107 núcleos',flush=True)
    core=x[x.r.isin(RGL)&x.u.ge(4000)].copy()
    a=aggregate(core)
    s=a[(a.r=='MTG')&a.lg_t.notna()]
    demand(len(s)==83 and abs(stats.spearmanr(s.lg_t,s[RAT]).statistic+.435)<.002,'MTG')
    print('Referencias',[(k,spearman(s.lg_t,s[k],499))for k in MAIN[:3]],flush=True)
if __name__=='__main__':run(*map(Path,sys.argv[1:4]))
