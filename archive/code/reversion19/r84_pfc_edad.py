"""Edad y señal de ARN o acceso. Contraste de las magnitudes de S3 para todos los rasgos publicados y disponibles."""
from r84_pfc_principal import *
from itertools import permutations
def regress(x,y,adj):
    # Coeficiente de x por unidad natural, mediante eliminación del subespacio de ajuste por SVD.
    x=np.asarray(x,float);y=np.asarray(y,float).reshape(len(x),-1)
    n=len(x)
    h=np.asarray(adj,dtype=float).reshape(n,-1)
    require(np.isfinite(np.column_stack([x,y,h])).all(),'Valores no observados')
    h=h[:,np.std(h,axis=0)>1.e-12]
    h=np.column_stack([np.ones(n),(h-h.mean(axis=0))/h.std(0)])
    u,s,_=np.linalg.svd(h,full_matrices=False)
    q=u[:,s>s[0]*1.e-10]
    df=n-q.shape[1]-1
    if df<10:return None
    a=x-q@(q.T@x)
    ss=a@a
    if ss<1.e-12:return None
    w=y-q@(q.T@y)
    b=a@w/ss
    err=w-a[:,None]*b
    leverage=np.sum(q*q,1)+a*a/ss
    den=np.sum((y-y.mean(axis=0))**2,axis=0)
    rss=np.sum(err**2,axis=0)
    slope_se=np.sqrt(rss/(df*ss))
    valid=(leverage<1-1.e-10)
    if not valid.all():
        # Valores de x perfectamente explicados por un indicador aislado. Solo alcanzables en cortes secundarios.
        return None
    delta=(a/(ss*(1-leverage)))[:,None]*err
    robust=np.linalg.norm(delta,axis=0)
    r2=1.-np.divide(rss,den,out=np.ones_like(den),where=den>1.e-13)
    r_adj=1.-(1.-r2)*(n-1.)/df
    pc=(a/np.sqrt(ss))@w
    cor=np.divide(pc,np.linalg.norm(w,axis=0),out=np.full_like(b,np.nan),where=np.linalg.norm(w,axis=0)>1.e-13)
    def pvalues(se):return 2*stats.t.sf(np.abs(np.divide(b,se,out=np.full_like(b,np.nan),where=se>1.e-13)),df)
    crit=stats.t.ppf(.975,df)
    return dict(n=n,df=df,predictores=n-df-1,desv_x=np.std(x),proporcion_x=ss/np.sum((x-x.mean())**2),
          beta=b,se=slope_se,p_clasica=pvalues(slope_se),hc3=robust,p=pvalues(robust),li=b-crit*robust,ls=b+crit*robust,
          min_sin_una=b-delta.max(0),max_sin_una=b-delta.min(0),r2=r2,r2adj=r_adj,parcial=cor,max_hat=leverage.max())
def fields(res,i):
    return {k:v[i]if isinstance(v,np.ndarray)else v for k,v in res.items()}
def study_design(d,bank='indicadores',order=None):
    v=[(d.Sex==sorted(d.Sex.unique())[0]).to_numpy(float),d.PMI.to_numpy(float)]
    if bank=='indicadores':v.append(pd.get_dummies(d.BrainBank,drop_first=True,dtype=float).to_numpy())
    elif bank=='ordinal':v.append(d.BrainBank.map({name:i for i,name in enumerate(order)}).to_numpy(float))
    elif bank=='cohorte':v.append(d.cohort.eq('HBCC').to_numpy(float))
    elif bank=='sin':return np.empty((len(d),0))
    else:raise ValueError(bank)
    return np.column_stack(v)
def cov(d,plan,mix):
    if plan=='simple':return study_design(d,'sin')
    if plan=='cohorte':return study_design(d,'cohorte')
    a=study_design(d)
    if plan=='banco':return a
    b=np.column_stack([a,np.log(d.n.to_numpy()),np.log(d.depth.to_numpy())])
    if plan=='profundidad':return b
    if plan=='composicion'and mix:return np.column_stack([b,d[INN[1:]].to_numpy()])
    if plan=='calidad':
        return np.column_stack([b,d[('mt rb doble'.split() if 'mt'in d else ['picos'])].to_numpy(float)])
    raise ValueError(plan)
def dataset_pfc(root,kind):
    d=demographics(root)
    t=load_private(root,'pfc_arn'if kind=='rna'else'pfc_atac')
    table=pd.read_excel(root/list(INDEX)[2],sheet_name='Significant Genes'if kind=='rna'else 'Significant Peaks',engine='calamine')
    ref=table[table.cell_type.eq('InN')].copy().set_index(table.columns[1])
    if kind=='rna':
        raw=load_private(root,'pfc_flotante')
        require(np.array_equal(raw[['fila','pid']],t[['fila','pid']]),'Cotejo ARN')
        targets=['VGF','RUNX2','SST']
        names=[z for z in ref.index if z in t and z in raw]
        require(set(targets).issubset(names),'Marcadores')
        subset=t[names].copy();float0=raw[names].copy()
    else:
        f=dfres(root,'pfc_seleccion_atac')
        columns=dict(zip(f.pico,f.columna))
        names=[k for k in ref.index if k in columns]
        targets=['suma_'+j for j in ('objetivo','tss','resto_amplio') if 'suma_'+j in t]
        subset=t[[columns[g]for g in names]+targets].copy()
        subset.columns=names+targets
        float0=None
    return d,t,ref,names,targets,subset,float0
def aggregate(d,t,subset,raw,mode,typ):
    if typ=='InN':mask=np.ones(len(t),bool)
    else:mask=t['sub'].eq(typ).to_numpy()
    a=t.loc[mask]
    z=subset.loc[mask].to_numpy(float)
    pid=a.pid.to_numpy()
    ids,jj,n=np.unique(pid,return_inverse=True,return_counts=True)
    b=d.loc[ids].copy()
    depth=a['U'if mode=='rna'else'cuenta'].to_numpy(float)
    require(depth.min()>0 and np.isfinite(depth).all(),'Profundidad')
    def plus(v):
        arr=np.asarray(v,dtype=float).reshape(len(jj),-1)
        result=np.zeros((len(ids),arr.shape[1]))
        np.add.at(result,jj,arr)
        return result
    u=plus(depth)
    b['n']=n;b['total']=u.ravel();b['depth']=b.total/n
    for k in INN:b[k]=plus(a['sub'].eq(k)).ravel()/n
    np.testing.assert_allclose(b[INN].sum(axis=1),1.)
    for k in (['mt','rb','doble','G'] if mode=='rna'else['picos']):
        b[k]=plus(a[k]).ravel()/n
    count=plus(z)
    cpm=1.e6*count/u
    logn=plus(np.log1p(1.e4*z/depth[:,None]))
    data={'suma':count,'media':count/n[:,None],'deteccion':plus(z>0)/n[:,None],'cpm':cpm,'log2cpm':np.log2(.5+cpm),
         'suma_log10k':logn,'media_log10k':logn/n[:,None],'suma_log1m':plus(np.log1p(1.e6*z/depth[:,None])),
         'suma_log':plus(np.log1p(z))}
    if raw is not None:data['suma_guardada']=plus(raw.loc[mask].to_numpy(float))
    return b,data
def compare(d,arrays,ref,names,mode):
    if not names:return [],[]
    schemes=[('indicadores',None),('cohorte',None)]+[('ordinal',opt)for opt in permutations(sorted(d.BrainBank.unique()))]
    truth=ref.loc[names]
    count=len(truth)
    detail=[];summary=[]
    for bank,order in schemes:
        design=study_design(d,bank,order)
        col=','.join(order)if order else ''
        for key,y in arrays.items():
            r=regress(d.Age,y[:,:count],design)
            require(r is not None,'Soporte de S3')
            base=dict(modalidad=mode,banco=bank,orden=col,escala=key)
            obs=truth.slope.to_numpy()
            dev=r['beta']-obs
            sed=r['se']-truth.standard_error.to_numpy()
            r2d=r['r2']-truth.r_squared.to_numpy()
            sign=np.sign(r['beta'])==np.sign(obs)
            zdev=dev/truth.standard_error.to_numpy()
            exact=(np.abs(dev)<1e-6)&(np.abs(sed)<1e-6)&(np.abs(r2d)<1e-6)
            summary.append(dict(**base,n=r['n'],predictores=r['predictores'],rasgos=count,direccion=sign.sum(),iguales=exact.sum(),
                   mediana_error=np.median(abs(dev)),mae_se=np.mean(abs(sed)),mae_r2=np.mean(abs(r2d)),mediana_error_tipico=np.median(abs(zdev)),
                   max_error_tipico=np.max(abs(zdev)),rmse_tipico=np.mean(zdev*zdev)**.5))
            for j,g in enumerate(names):
                detail.append(dict(**base,rasgo=g,publicada=obs[j],error_publicado=truth.standard_error.iloc[j],r2_publicado=truth.r_squared.iloc[j],
                    pendiente=r['beta'][j],se=r['se'][j],hc3=r['hc3'][j],r2=r['r2'][j],dif_beta=dev[j],dif_error=sed[j],dif_r2=r2d[j],dif_tipica=zdev[j]))
    return summary,detail

def validate_truth(root,mode):
    d,t,ref,names,targets,subset,raw=dataset_pfc(root,mode)
    out=root/'res'
    if subset.shape[1]==0:
        print('Sin ventana observable',mode,flush=True)
        return
    q=d.groupby('BrainBank').cohort.nunique()
    require(len(q)==4 and q.eq(1).all(),'Cohorte por banco')
    print(mode,'S3 encontrados',len(names),'otros',len(targets),flush=True)
    age=[];pair=[];qc=[];data_ref=None
    for typ in ['InN',*INN]:
        u,arr=aggregate(d,t,subset,raw,mode,typ)
        mix=typ=='InN'
        if mix:
            data_ref=u
            summary,detail=compare(u,arr,ref,names,mode)
            if summary:
                emit(out,'pfc_s3_'+mode+'_resumen',summary)
                emit(out,'pfc_s3_'+mode+'_rasgos',detail)
                print(pd.DataFrame(summary).groupby('escala')[['direccion','mediana_error_tipico','mae_r2']].agg(['min','max']).round(4).to_string(),flush=True)
        scales=['suma','media','deteccion','cpm','log2cpm','suma_log10k','media_log10k']
        if 'suma_guardada'in arr:scales.append('suma_guardada')
        pcols=subset.columns.get_indexer(targets)
        require(len(pcols)>0 and min(pcols)>=0,'Nombres')
        for label,flag in [('todas',np.ones(len(u),bool)),('desde_30',u.Age.ge(30)),('antes_65',u.Age.lt(65)),('desde_65',u.Age.ge(65)),
                          ('min_50',u.n.ge(50)),('HBCC',u.cohort.eq('HBCC')),('NABEC',u.cohort.eq('NABEC'))]:
            obs=u.loc[flag]
            if len(obs)<30:continue
            base=dict(tipo=typ,grupo=label)
            for attr in ['n','depth','total']+([*INN]if mix else[]):
                info=regress(obs.Age,obs[attr],study_design(obs))
                if info is not None:qc.append(dict(**base,variable=attr,**fields(info,0)))
            if label in ['todas','min_50']:models=['simple','cohorte','banco','profundidad','calidad']+(['composicion']if mix else[])
            else:models=['banco','profundidad']+(['composicion']if mix else[])
            for model in models:
                aux=cov(obs,model,mix)
                for scale in scales if label=='todas'else ['deteccion','log2cpm','cpm']:
                    a=arr[scale][np.asarray(flag)][:,pcols]
                    fit=regress(obs.Age,a,aux)
                    if fit is not None:
                        for i,j in enumerate(targets):
                            est=fields(fit,i)
                            age.append(dict(**base,rasgo=j,escala=scale,modelo=model,mediana=np.median(a[:,i]),ceros=int((a[:,i]==0).sum()),
                                        **est,por_decada=est['beta']*10))
                    if mode=='rna':
                        controls=aux if model=='simple'else np.column_stack([obs.Age,aux])
                        x=a[:,1];y=a[:,0]
                        fit=regress(x,y,controls)
                        if fit is not None:pair.append(dict(**base,modelo=model,escala=scale,**fields(fit,0),
                            rho=stats.spearmanr(x,y).statistic,pearson_r2=stats.pearsonr(x,y).statistic**2,intercepto_simple=y.mean()-np.polyfit(x,y,1)[0]*x.mean()))
    age=pd.DataFrame(age)
    age['holm_total']=holm(age.p.fillna(1.))
    age['holm_principal']=np.nan
    mask=age.grupo.eq('todas')&age.escala.eq('log2cpm')&age.modelo.eq('banco')
    age.loc[mask,'holm_principal']=holm(age.loc[mask,'p'].fillna(1.))
    emit(out,'pfc_edad_'+mode,age)
    emit(out,'pfc_edad_calidad_'+mode,revise(qc,['grupo']))
    print(age.loc[mask,['tipo','rasgo','n','beta','li','ls','p','holm_principal']].round(6).to_string(index=False),flush=True)
    if pair:
        pair=pd.DataFrame(pair)
        pair['holm_total']=holm(pair.p.fillna(1.))
        mask=pair.grupo.eq('min_50')&pair.escala.eq('log2cpm')&pair.modelo.eq('profundidad')
        pair['holm_cinco']=np.nan
        pair.loc[mask,'holm_cinco']=holm(pair.loc[mask,'p'].fillna(1.))
        emit(out,'pfc_asociacion',pair)
        print(pair.loc[mask,['tipo','n','parcial','beta','li','ls','p','holm_cinco']].round(6).to_string(index=False),flush=True)
def unit_age():
    rng=np.random.default_rng(35851)
    x=rng.normal(size=72)
    h=rng.normal(size=(72,5))
    y=rng.normal(size=(72,4))
    z=np.column_stack([x,np.ones(72),h])
    obs=regress(x,y,np.c_[h,h[:,2],np.ones(72)])
    coef=np.linalg.lstsq(z,y,rcond=None)[0]
    np.testing.assert_allclose(obs['beta'],coef[0],rtol=1.e-10)
    cov=np.linalg.inv(z.T@z)[0,0]
    np.testing.assert_allclose(obs['se'],np.sqrt(cov*np.sum((y-z@coef)**2,axis=0)/(len(y)-z.shape[1])),rtol=1.e-10)
    loo=np.stack([np.linalg.lstsq(np.delete(z,i,axis=0),np.delete(y,i,axis=0),rcond=None)[0][0]for i in range(len(x))])
    np.testing.assert_allclose(obs['min_sin_una'],loo.min(0),rtol=1.e-10)
    np.testing.assert_allclose(obs['hc3'],np.linalg.norm(loo-coef[0],axis=0),rtol=1.e-10)
    require(regress(x,y,np.c_[x,h])is None,'Alias exacto')
    print('Pendientes, error convencional y HC3 recuperados con mínimos cuadrados independientes',flush=True)
if __name__=='__main__':
    unit_age()
    for mode in sys.argv[2:]:validate_truth(Path(sys.argv[1]),mode)
