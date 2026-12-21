"""Modelos de probabilidad lineal dentro de una muestra y subtipo. Inferencia retirando personas completas."""
from r84_liu_lectura import *
from r84_gen_lectura import holm
from scipy import stats
from functools import lru_cache
import itertools
NAMES=['PVALB','SST','LAMP5','VIP']
G7=['VGF','SCG2','RUNX2']
G18=['ATP8B1','NEDD4L']
M18={'rs2571244':57806419,'rs2571221':57796850,'rs2437035':57803261,'rs2571218':57800777}
@lru_cache(maxsize=1)
def layout():
    x=table('liu_ventanas_matriz')
    probes={'VGF':x[x.indice].columna.item()}
    for k,i in M18.items():
        z=x[x.chr.eq('chr18')].copy()
        p=z[z.lo.lt(i)&z.hi.ge(i)]
        if k=='rs2571218':
            assert not len(p)
            delta=np.maximum(z.lo-i,i-1-z.hi)
            p=z.loc[[delta.idxmin()]]
            k='vecina_'+k
        probes[k]=p.columna.item()
    assert len(set(probes.values()))==5
    u=x.loc[x.externo,'columna'].to_list()
    v=x.loc[x.frecuencia,'columna'].to_list()
    assert len(u)==49 and len(v)==50
    assert not(set(u+v)&set(probes.values()))
    return x,probes,u,v
def pull(what,cols=None):
    if what in ('clave_r','clave_a','pares'):what=what+'2'
    f=DB/(what+'.parquet')
    return pd.read_parquet(f,columns=cols)
def covars(typ):
    if typ=='atac':return ['fila','ATAC.Class','ATAC.Subclass','ATAC.Subtype','nFrags','picos','suma_ATAC','TSSEnrichment','DoubletScore','DoubletEnrichment','PromoterRatio','NucleosomeRatio','BlacklistRatio','ReadsInTSS']
    return ['fila','RNA.Class','RNA.Subclass','RNA.Subtype','total_counts','n_genes_by_counts','pct_counts_mt','suma_ARN','genes','total_counts_mt','pct_counts_ribo']
COM=['LibType','Study','BrainRegion','Sex','Pathology','age_death','pmi']
def clean(typ,v):
    if typ=='atac':
        v=v.rename(columns={'ATAC.Class':'Acl','ATAC.Subclass':'Asub','ATAC.Subtype':'Atipo','nFrags':'F','picos':'K','suma_ATAC':'SA','TSSEnrichment':'tss','DoubletScore':'doble'})
        v['G_A']=np.where(v.Atipo.astype(str).str.contains('Chandelier'),'Chandelier',v.Asub.astype(str).str.replace('Inh ','',regex=False))
    else:
        v=v.rename(columns={'RNA.Class':'Rcl','RNA.Subclass':'Rsub','RNA.Subtype':'Rtipo','total_counts':'U','n_genes_by_counts':'J','pct_counts_mt':'mt','suma_ARN':'SU','genes':'SG'})
        v['G_R']=np.where(v.Rtipo.astype(str).str.contains('Chandelier'),'Chandelier',v.Rsub.astype(str).str.replace('Inh ','',regex=False))
    return v
def joined(extra_a=(),extra_r=()):
    _,probes,u,v=layout()
    p=pull('pares')
    n=len(p);cols=list(dict.fromkeys(list(probes.values())+u+v+list(extra_a)))
    a=clean('atac',pull('atac',covars('atac')+COM+cols).iloc[p.fila_a.to_numpy()].reset_index(drop=True))
    r=clean('rna',pull('rna',covars('rna')+COM+list(dict.fromkeys(G7+G18+list(extra_r)))).iloc[p.fila_r.to_numpy()].reset_index(drop=True))
    kk=pull('clave_a').iloc[p.fila_a.to_numpy()].reset_index(drop=True)
    rr=pull('clave_r').iloc[p.fila_r.to_numpy()].reset_index(drop=True)
    for x,y in [(a,kk),(r,rr)]:
        np.testing.assert_array_equal(x.fila,y.fila)
        assert y.multi.all()and y.par.all()
    for col in ('pid','sid'):np.testing.assert_array_equal(kk[col],rr[col])
    # Alias de la misma referencia bibliográfica Xiong et al. 2023 solo en los pares Multiome de PFC.
    alias=a.Study.astype(str).eq('Xiong et al., 2023, Cell')&r.Study.astype(str).eq('Xiong et al., Cell, 2023.')&a.BrainRegion.eq('PFC')&r.BrainRegion.eq('PFC')
    assert alias.sum()==97071 and len(a)==288480
    r['Study']=r.Study.astype(str).mask(alias,'Xiong et al., 2023, Cell')
    for col in COM[1:]:
        if col in ['age_death','pmi']:np.testing.assert_allclose(a[col].to_numpy(float),r[col].to_numpy(float),rtol=0.,atol=.0001)
        else:assert a[col].astype(str).eq(r[col].astype(str)).all(),col
    g=pd.DataFrame(dict(pid=kk.pid,sid=kk.sid,alib=kk.lid,rlib=rr.lid))
    g['lib']=g.groupby(['alib','rlib'],observed=True).ngroup()
    x=pd.concat([g,a.drop(columns='fila'),r.drop(columns=COM+['fila'])],axis=1)
    assert x.columns.is_unique and len(x)==n
    assert x.groupby('lib').pid.nunique().max()==1
    x['ext']=x[u].gt(0).mean(axis=1)
    x['freq']=x[v].gt(0).mean(axis=1)
    x['media_ctrl']=(x.ext+x.freq)*.5
    x['par_grueso']=x.Acl.astype(str).eq(x.Rcl.astype(str))
    x['par_fino']=x.Asub.astype(str).eq(x.Rsub.astype(str))&x.Atipo.astype(str).eq(x.Rtipo.astype(str))
    x=x.sort_values(['pid','lib']).reset_index(drop=True)
    print('Muestra',n,x.pid.nunique(),x.lib.nunique(),x.par_grueso.sum(),x.par_fino.sum(),flush=True)
    return x
@lru_cache(maxsize=1)
def isumi():
    u=table('liu_arn_medidas').iloc[0]
    return bool(u.no_enteros==0 and u.igual_suma==u.filas)
def diag(d):
    _,pr,_,_=layout()
    cols=['F','K','SA','tss','doble','DoubletEnrichment','PromoterRatio','NucleosomeRatio','U','J','mt','SG','SU','ext','freq',*G7,*G18,*pr.values()]
    rows=[]
    for c in cols:
        x=d[c].to_numpy(float)
        f=x[np.isfinite(x)]
        rec=dict(variable=c,n=len(d),validos=len(f),positivos=int((f>0).sum()))
        if len(f):
            rec.update(dict(zip(['minimo','q05','q50','q95','maximo'],np.quantile(f,[0,.05,.5,.95,1]))))
        rows.append(rec)
    emit(OUT,'liu_variables_enlace',rows)
    print('Discretos',isumi(),flush=True)
    print(pd.DataFrame(rows)[['variable','validos','positivos','q50']].to_string(index=False),flush=True)
def center(d,side):
    typ='Rtipo'if side!='ATAC' else'Atipo'
    gg=pd.factorize(pd.MultiIndex.from_frame(d[['lib',typ]]))[0]
    assert len(d)and gg.min()==0
    return gg
def deme(v,group):
    m=group.max()+1
    cnt=np.bincount(group,minlength=m)
    assert cnt.min()>0
    out=np.empty_like(v,dtype=float)
    for j in range(v.shape[1]):
        t=v[:,j]
        out[:,j]=t-(np.bincount(group,weights=t,minlength=m)/cnt)[group]
    return out
def panel(d,genes,extra=False,exclude=None):
    gene=d[genes].to_numpy(float)
    base=d.U.to_numpy(float)-(gene.sum(1)if isumi()else 0)
    nn=d.J.to_numpy(float)-(gene>0).sum(1)
    pk=d.K.to_numpy(float)
    if exclude is not None:pk=pk-d[exclude].gt(0).sum(axis=1).to_numpy()
    a=np.column_stack([base,nn,d.F,pk])
    a=np.log10(np.where(a>0,a,np.nan))
    if extra:a=np.column_stack([a,d.doble,d.mt,d.tss])
    return a
def infer(fits):
    xx=np.asarray(fits,float)
    n=len(xx)-1
    if n<3 or not np.isfinite(xx).all():return {}
    b=xx[0];leave=xx[1:]
    pp=n*b-(n-1)*leave
    se=pp.std(ddof=1)/np.sqrt(n)
    if se<1.e-12:return {}
    tcrit=stats.t.ppf(.975,n-1)
    return dict(b=b,li=b-tcrit*se,ls=b+tcrit*se,err=se,min_sin_una=leave.min(),max_sin_una=leave.max(),
                cambio_max=np.max(abs(leave-b)),pseudo=pp.mean(),p=2*stats.t.sf(abs(pp.mean()/se),n-1),p_b=2*stats.t.sf(abs(b/se),n-1))
def model(x,y,adj,pid,group,active=None):
    x=np.asarray(x,float).ravel()
    y=np.asarray(y,float).reshape(len(x),-1)
    z=np.column_stack([x,y,adj])
    ok=np.isfinite(z).all(axis=1)
    assert ok.all()and len(ok)==len(pid)
    v=deme(z,group)
    q=y.shape[1]+1
    if active is not None:
        mask=(np.abs(deme(np.asarray(active,float),group))>1.e-10).any(axis=1)
        assert np.intersect1d(group[mask],group[~mask]).size==0
        v=v[mask];pid=pid[mask]
    else:mask=np.ones(len(x),bool)
    rows=[]
    if len(pid)<1:return [{}for _ in range(y.shape[1])]
    ids,cut=np.unique(pid,return_index=True)
    assert np.all(pid[:-1]<=pid[1:])
    parts=np.stack([m.T@m for m in np.split(v,cut[1:])])
    full=parts.sum(axis=0)
    ss=np.concatenate([full[None,:,:],full[None]-parts])
    r=ss[:,:q,:q].copy()
    if v.shape[1]>q:
        a=ss[:,q:,q:];cross=ss[:,q:,:q]
        scal=np.sqrt(np.clip(np.diagonal(a,axis1=1,axis2=2),1.e-18,None))
        norm=a/scal[:,:,None]/scal[:,None,:]
        sc2=cross/scal[:,:,None]
        # Inversa generalizada solo para retirar las covariables, nunca para crear un contraste no identificado.
        rank=np.linalg.matrix_rank(norm,tol=1.e-10,hermitian=True)
        adjproj=sc2.swapaxes(1,2)@np.linalg.pinv(norm,rcond=1.e-11,hermitian=True)@sc2
        r-=adjproj
    else:rank=np.zeros(len(ss),int)
    vxx=r[:,0,0]
    for j in range(y.shape[1]):
        vxy=r[:,0,j+1];vyy=r[:,j+1,j+1]
        xx=x[mask];yy=y[mask,j]
        item=dict(nucleos=len(pid),estratos=len(np.unique(group[mask])),personas=len(ids),X=int((xx>0).sum()),Y=int((yy>0).sum()),ambos=int(((xx>0)&(yy>0)).sum()),
             informativas=int((parts[:,0,0]>1.e-8).sum()),varian_Y=int((parts[:,j+1,j+1]>1.e-8).sum()),ajuste=int(rank[0]),rango_minimo=int(rank.min()))
        if vxx[0]>1.e-8 and vyy[0]>1.e-8:
            item['r']=vxy[0]/np.sqrt(vxx[0]*vyy[0])
            item['pendiente']=100*vxy[0]/vxx[0]
            assert abs(item['r'])<=1.00001
            if np.all(vxx>1.e-8) and np.all(vyy>1.e-8):
                item.update(infer(100*vxy/vxx))
        rows.append(item)
    return rows
def test():
    rng=np.random.default_rng(358763)
    p=np.repeat(np.arange(16),28)
    group=np.repeat(np.arange(32),14)
    x=rng.random(len(p))<.2
    adj=rng.normal(size=(len(p),3))
    y=np.column_stack([.04*x+.2*adj[:,1]+rng.normal(size=len(p)),rng.random(len(p))<.31])
    a=model(x,y,np.c_[adj,adj[:,0]],p,group)
    full=np.c_[x,adj,np.eye(32)[group]]
    beta=np.stack([np.linalg.lstsq(full[p!=k],y[p!=k],rcond=None)[0][0]*100 for k in range(-1,16)])
    for i,b in enumerate(a):
        u=infer(beta[:,i])
        for k,r in u.items():np.testing.assert_allclose(b[k],r,rtol=2.e-8,atol=2.e-8)
    x0=np.zeros(len(p))
    assert 'p'not in model(x0,y,adj,p,group)[0]
    print('Pendientes, jackknife y predictores no identificables comprobados',flush=True)
