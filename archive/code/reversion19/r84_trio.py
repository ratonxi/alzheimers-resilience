"""Vínculos con el ARN y la detección en la región de VGF con soporte común para tres mediciones."""
from r84_sea_cromatina import *
import r84_pfc_principal as pc
from r84_captura import MARKERS
from functools import lru_cache
TYPES0={'Sst':'InN SST','Pvalb':'InN PVALB','Vip':'InN VIP','Lamp5':'InN LAMP5'}
TESTS=[x for x in ACT if x!='VGF']
require(set(MARKERS)==set(ACT)and len(TESTS)==38,'Panel')
SCORES=['ARN','ARN_cond_pico','pico','pico_cond_VGF','VGF_cond_X','producto','pico_por_VGF_cond_X','r_ARN','r_pico','r_VGF_pico']
def source(root,study,cl):
    if study=='sea':
        t,f,info=layout(root,cl)
        d=t[t.principal].copy()
        d['grupo']=d.gfull
        cols=f.loc[f.amplia.gt(0),'columna'].to_list()
    else:
        require(study=='pfc','Serie')
        u,f,info=pc.inputs(root)
        d=u[u['sub'].eq(TYPES0[cl])].copy()
        cols=f.loc[f.amplia.gt(0),'columna'].to_list()
        d['grupo']=d.pid
        d['f']=d.fr if d.fr.gt(0).all()else d.cis
        d['objetivo']=d.suma_objetivo
        d['u']=d.U;d['g']=d.G
        a=load_private(root,'pfc_arn').set_index('fila').loc[d.fila]
        require(np.array_equal(a.pid,d.pid),'Identidad')
        for k in ACT:
            if k in d:np.testing.assert_array_equal(a[k].to_numpy(),d[k].to_numpy())
            elif k in a:d[k]=a[k].to_numpy()
    d['regionales']=d[cols].gt(0).sum(axis=1)
    d=d.sort_values(['pid','grupo'],ignore_index=True)
    require(d.groupby('grupo').pid.nunique().max()==1 and d.f.gt(0).all(),'Soporte')
    return d
def prep(d,name,model):
    groups=pd.factorize(d.grupo)[0]
    st=d.pid.to_numpy()
    x=d[name].to_numpy(float)
    y=d.VGF.to_numpy(float)
    a=np.column_stack([x>0,y>0,d.objetivo.to_numpy()>0]).astype(float)
    apply_s=model=='con_SST'and name!='SST'
    used=[name,'VGF']+(['SST']if apply_s else [])
    panel=d[used].to_numpy(float)
    u=d.u.to_numpy(float)-panel.sum(axis=1)
    g=d.g.to_numpy(float)-(panel>0).sum(axis=1)
    n=d.picos.to_numpy(float)
    if model=='sin_picos':n=n-d.regionales.to_numpy()
    quality=np.column_stack([u,g,d.f.to_numpy(float),n])
    require((quality>0).all()and np.isfinite(quality).all(),'Covariables')
    z=np.log10(quality)
    if apply_s:z=np.column_stack([z,d.SST.to_numpy()>0])
    whole=np.column_stack([z,a])
    residues,ng=demean(whole,groups)
    active=(np.abs(residues[:,-3:-1])>1.e-10).any(axis=1)
    # Cuando el marcador varía en un estrato su residuo es distinto de cero en todas sus filas.
    require(np.unique(groups[active]).size+np.unique(groups[~active]).size==ng,'Estratos sin partir')
    return whole,residues,st,groups,active
def per_matrices(z,people):
    _,index=np.unique(people,return_index=True)
    require(np.all(np.diff(people)>=0)and (not len(z)or index.min()==0),'Orden')
    if not len(z):return np.zeros((0,z.shape[1],z.shape[1]))
    a=np.stack([q.T@q for q in np.split(z,index[1:])])
    np.testing.assert_allclose(a.sum(axis=0),z.T@z,rtol=2.e-10,atol=1.e-9)
    return a
def metrics(ss):
    # Orden del bloque final X, VGF y pico. Las demás columnas son controles comunes.
    a=ss[:,:-3,:-3];b=ss[:,:-3,-3:]
    diag=np.diagonal(a,axis1=1,axis2=2)
    scales=np.sqrt(np.clip(diag,1.e-22,None))
    standardized=a/scales[:,:,None]/scales[:,None,:]
    eigen=np.linalg.eigvalsh(standardized)
    ok=eigen[:,0]>1.e-10
    result=np.full((len(ss),len(SCORES)),np.nan)
    if not ok.any():return result
    u=ss[ok,-3:,-3:]-np.swapaxes(b[ok],1,2)@np.linalg.solve(a[ok],b[ok])
    np.testing.assert_allclose(u,np.swapaxes(u,1,2),atol=1.e-8,rtol=1.e-9)
    xx,yy,pp=(u[:,j,j]for j in range(3))
    xy=u[:,0,1];xp=u[:,0,2];yp=u[:,1,2]
    dxp=xx*pp-xp*xp;dxy=xx*yy-xy*xy
    use=(np.minimum.reduce([xx,yy,pp,dxp,dxy])>1.e-9)
    if not use.any():return result
    xx,yy,pp,xy,xp,yp,dxp,dxy=(j[use]for j in (xx,yy,pp,xy,xp,yp,dxp,dxy))
    total=xy/xx;res=(xy*pp-yp*xp)/dxp
    px=xp/xx;pxy=(xp*yy-xy*yp)/dxy;ypx=(yp*xx-xy*xp)/dxp
    pyx=(yp*xx-xy*xp)/dxy
    product=px*ypx
    np.testing.assert_allclose(total,res+product,atol=1.e-8,rtol=1.e-9)
    r=np.column_stack([xy/np.sqrt(xx*yy),xp/np.sqrt(xx*pp),yp/np.sqrt(yy*pp)])
    require(np.max(np.abs(r))<=1.0000001,'Correlaciones')
    result[np.flatnonzero(ok)[use]]=np.column_stack([100.*np.column_stack([total,res,px,pxy,ypx,product,pyx]),r])
    return result
def individual_run(d):
    w,z,person,grp,ok=prep(d,'RUNX2','base')
    mat=per_matrices(z,person)
    vals=metrics(mat)
    reasons=[]
    select=[]
    for j,(pid,idx)in enumerate(d.groupby('pid').indices.items()):
        code='valido';n=len(idx);q=w[idx,-3:-1].sum(axis=0)
        if n<30:code='pocos'
        elif np.minimum(q,n-q).min()<3:code='soporte'
        elif n-np.unique(grp[idx]).size-(z.shape[1]-1)<10:code='grados'
        elif not np.isfinite(vals[j]).all():code='rango'
        reasons.append(code);select.append(code=='valido')
    mask=np.array(select)
    t=vals[mask];count=len(t)
    info=pd.Series(reasons).value_counts().to_dict()
    if count<2:return [],info
    check=contrast(t,seed=849771)
    rows=[]
    for k,j in zip(SCORES,check,strict=True):
        j.pop('ajustada')
        rows.append(dict(resultado=k,suficiente=count>=10,**j))
    np.testing.assert_allclose(rows[0]['media'],rows[1]['media']+rows[5]['media'],atol=1.e-9)
    return rows,info

@lru_cache(maxsize=3)
def repeats(n):
    return np.random.default_rng(864831).multinomial(n,np.full(n,1./n),size=19999).astype(float)
def uncertainty(mat):
    n=len(mat)
    s=mat.sum(axis=0,keepdims=True)
    ref=metrics(s)[0]
    if n<3 or not np.isfinite(ref).all():return []
    leave=metrics(s-mat)
    if not np.isfinite(leave).all():return []
    pseudo=n*ref-(n-1)*leave
    se=pseudo.std(axis=0,ddof=1)/np.sqrt(n)
    p=2*stats.t.sf(np.abs(np.divide(pseudo.mean(axis=0),se,out=np.full_like(se,np.nan),where=se>1.e-13)),n-1)
    weights=repeats(n)
    samples=metrics((weights@mat.reshape(n,-1)).reshape(len(weights),*s.shape[1:]))
    valid=np.isfinite(samples).all(axis=1)
    if valid.sum()<19000:return []
    band=np.quantile(samples[valid],[.025,.975],axis=0)
    return [dict(resultado=name,estimacion=ref[j],li=band[0,j],ls=band[1,j],min_sin_una=leave[:,j].min(),max_sin_una=leave[:,j].max(),
            se_jack=se[j],media_pseudo=pseudo[:,j].mean(),p=p[j],validas=valid.sum())for j,name in enumerate(SCORES)]
def one(d,name,model):
    if name not in d:return dict(estado='ausente',suficiente=False),[]
    w,z,person,grp,ok=prep(d,name,model)
    pp=person[ok]
    informative=np.unique(person[np.abs(z[:,-3])>1.e-10])
    npers=len(informative)
    x,y,v=w[ok,-3:].sum(axis=0)
    base=dict(nucleos=ok.sum(),estratos=np.unique(grp[ok]).size,personas=np.unique(pp).size,informativas=npers,
            X=x,Y=y,P=v)
    sufficient=(npers>=30 and x>=50 and y>=50)
    # No calcular intervalos inferenciales si el soporte es insuficiente.
    meta=dict(**base,estado='valido'if sufficient else 'soporte',suficiente=sufficient)
    if not sufficient:return meta,[]
    mat=per_matrices(z[ok],pp)
    res=uncertainty(mat)
    if not res:meta.update(estado='rango_o_escaso',suficiente=False)
    return meta,res
def single(root,study,cl):
    d=source(root,study,cl)
    people,reasons=individual_run(d)
    rows=[];count=[]
    for model in ['base','con_SST']+(['sin_picos']if cl=='Sst'else[]):
        for j,gene in enumerate(TESTS):
            if model=='con_SST'and gene=='SST':continue
            base=dict(estudio=study,tipo=cl,modelo=model,gen=gene)
            info,entries=one(d,gene,model)
            count.append(dict(**base,**info))
            rows.extend(dict(**base,**info,**q)for q in entries)
            if j%10==0:print(study,cl,model,j,flush=True)
    require(len([x for x in count if x['modelo']=='base'])==38,'Panel de 38 marcadores')
    f=pd.DataFrame(rows)
    out=root/'res'
    tag='tri_'+study+'_'+cl+'_'
    emit(out,tag+'panel',count)
    emit(out,tag+'muestras',[dict(estudio=study,tipo=cl,**reasons)])
    if people:emit(out,tag+'igual',people)
    if len(f):
        f['holm38']=f.groupby(['modelo','resultado']).p.transform(lambda q:adjust(q,38))
        emit(out,tag+'agrupado',f)
        z=f[(f.gen=='RUNX2')&(f.modelo=='base')]
        print(z[['tipo','resultado','informativas','nucleos','estimacion','li','ls','p','holm38']].round(5).to_string(index=False),flush=True)
def adjust(v,n):return holm(np.r_[v.fillna(1.).to_numpy(),np.ones(n-len(v))])[:len(v)]
def gather(root,study):
    data=[]
    for cl in SUB:
        tag='tri_'+study+'_'+cl+'_'
        dfres(root,tag+'panel')
        if (root/'res'/('r84_'+tag+'agrupado.tsv')).exists():data.append(dfres(root,tag+'agrupado'))
    a=pd.concat(data,ignore_index=True)
    a['holm152']=a.groupby(['modelo','resultado']).p.transform(lambda q:adjust(q,152))
    a['holm_todo']=holm(a.p.fillna(1.))
    emit(root/'res','tri_'+study,a)
    return a
def together(root):
    a,b=[dfres(root,'tri_'+j)for j in ['sea','pfc']]
    keys=['tipo','modelo','resultado','gen']
    z=a.merge(b,on=keys,validate='1:1',suffixes=('_sea','_pfc'))
    z['mismo_signo']=z.estimacion_sea*z.estimacion_pfc>0
    z['p']=np.where(z.mismo_signo,np.maximum(z.p_sea,z.p_pfc),1.)
    z['holm38']=z.groupby(['modelo','tipo','resultado']).p.transform(lambda q:adjust(q,38))
    z['holm152']=z.groupby(['modelo','resultado']).p.transform(lambda q:adjust(q,152))
    z['holm_entre_resultados']=z.groupby('modelo').p.transform(lambda q:adjust(q,152*len(SCORES)))
    z['holm_general']=adjust(z.p,152*len(SCORES)*3)
    emit(root/'res','tri_concordancia',z)
    print(z[z.modelo.eq('base')&z.holm152.lt(.05)].groupby(['tipo','resultado']).size(),flush=True)
def test_triple():
    g=np.random.default_rng(8496112)
    m=16;n=95
    base=g.standard_normal((m*n,4))
    labels=g.integers(0,2,(len(base),3))*1.
    pid=np.repeat(np.arange(m),n)
    grp=pid*3+g.integers(0,3,len(pid))
    z,ng=demean(np.column_stack([base,labels]),grp)
    d=per_matrices(z,pid)
    calc=metrics(d)
    for k in range(m):
        u=z[pid==k]
        x,y,p=u[:,-3:].T
        cov=u[:,:-3]
        def fit(a,*cols):return np.linalg.lstsq(np.column_stack([*cols,cov]),a,rcond=None)[0]
        xp=fit(p,x)[0]
        py=fit(y,x,p)[1]
        z0=[fit(y,x)[0],fit(y,x,p)[0],xp,fit(p,x,y)[0],py,xp*py,fit(p,x,y)[1]]
        np.testing.assert_allclose(100*np.array(z0),calc[k,:7],atol=1.e-9)
    obs=uncertainty(d)
    x,y,p=z[:,-3:].T
    direct=regress(x,y,z[:,:-3])
    np.testing.assert_allclose(direct['beta'][0]*100,obs[0]['estimacion'],atol=1.e-9)
    slopes=[]
    for k in range(m):
        h=z[pid!=k]
        slopes.append(np.linalg.lstsq(h[:,:-2],100*h[:,-2],rcond=None)[0][-1])
    np.testing.assert_allclose([np.min(slopes),np.max(slopes)],[obs[0]['min_sin_una'],obs[0]['max_sin_una']],atol=1.e-9)
    print('Identidades y jackknife frente a regresiones separadas verificados',flush=True)
if __name__=='__main__':
    test_triple()
    if len(sys.argv)>2:
        root=Path(sys.argv[1]);study=sys.argv[2]
        if study=='juntar':together(root)
        elif study in ['sea','pfc']:
            for cl in sys.argv[3:]:
                if cl=='cerrar':gather(root,study)
                else:single(root,study,cl)
        else:raise ValueError(study)
