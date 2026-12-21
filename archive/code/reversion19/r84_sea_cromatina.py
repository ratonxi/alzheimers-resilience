"""Cromatina a la altura de VGF y marcadores de ARN en las mismas células de SEA-AD."""
from r84_sea_atac import *
from r84_pfc_principal import individual,contrast,holm,revise,dfres,demean
from r84_pfc_edad import regress,fields
from scipy import stats
def layout(root,cl):
    t=load_private(root,'sea_atac_'+cl)
    f=dfres(root,'sea_ventanas_'+cl)
    info=dfres(root,'sea_atac_'+cl).iloc[0]
    require(t.i.is_unique and t.j.is_unique and len(t)==info.enlazados and info.tipo==cl,'Identidad del grupo')
    for k in ('pid','r','sub','cl','assay','load','batch'):require(info['coinciden_'+k]==len(t),'Comprobar '+k)
    require((t.principal==(t.limpio&t.seleccion)).all()and t.pid.between(0,83).all(),'Criterio de selección')
    k=['r','sub','assay']
    t['gfix']=pd.factorize(pd.MultiIndex.from_frame(t[k]),sort=False)[0]
    t['gfull']=pd.factorize(pd.MultiIndex.from_frame(t[k+['pid']]),sort=False)[0]
    t['glote']=pd.factorize(pd.MultiIndex.from_frame(t[k+['pid','load']]),sort=False)[0]
    require(t.groupby('pid').ad.nunique().max()==1,'Grupo de lesiones')
    t['alto']=t.ad.isin(['Intermediate','High'])
    t['bajo']=t.ad.isin(['Low','Not AD'])
    return t,f,info
def build(d,f):
    y={}
    for k in ['objetivo','tss_idx','amplio','izquierda','derecha']:
        if k not in d:continue
        y[k]=d[k].gt(0).to_numpy(float)
        idx=f.loc[f[k],'columna']
        np.testing.assert_array_equal(y[k],d[idx].gt(0).any(axis=1))
    require('objetivo'in y,'Objetivo no medido')
    for k in f.columna:y[k]=d[k].gt(0).to_numpy(float)
    cols=f.loc[f.control,'columna'].to_list()
    require(len(cols)==50,'Picos externos')
    y['otros']=np.stack([y[k]for k in cols]).mean(axis=0)
    for k in ['otros','izquierda','derecha','amplio']:
        if k in y:y['dif_'+k]=y['objetivo']-y[k]
    return pd.DataFrame(y)
def design(d,mode):
    labels=['RUNX2','VGF']+(['SST']if mode=='con_SST'else[])
    v=d[labels].to_numpy(dtype=float)
    u=d.u.to_numpy(float)-v.sum(axis=1)
    g=d.g.to_numpy(float)-(v>0).sum(axis=1)
    peaks=d.picos.to_numpy(float)
    if mode=='sin_pico':peaks=peaks-(d.objetivo.to_numpy()>0)
    z=np.column_stack([u,g,d.f.to_numpy(float),peaks])
    require(np.isfinite(z).all()and z.min()>0,'Calidad')
    h=np.log10(z)
    h-=h.mean(axis=0)
    if mode=='sin_diversidad':h=h[:,[0,2,3]]
    if mode=='cuadrado':h=np.column_stack([h,h*h])
    if mode=='sin_ajuste':h=h[:,:0]
    if mode=='sin_VGF':labels=labels[:1]
    if mode=='sin_RUNX2':labels=labels[1:]
    return np.column_stack([d[labels].to_numpy()>0,h]).astype(float),labels,h
def within(data,x,y,h):
    estimates=[];reasons=[]
    groups=data.gfix.to_numpy()
    for pid,ix in data.groupby('pid').indices.items():
        b,r,df=individual(groups[ix],x[ix],y[ix],h)
        if b is not None:estimates.append(b)
        reasons.append(dict(pid=pid,n=len(ix),motivo=r,gl=df,alto=data.alto.iat[ix[0]],bajo=data.bajo.iat[ix[0]]))
    meta=pd.DataFrame(reasons)
    ok=meta[meta.motivo.eq('ok')].reset_index(drop=True)
    return np.asarray(estimates).reshape(len(ok),h,y.shape[1]),ok,meta
def fixed_cr1(data,x,y,names,group='gfull',effect=None,scale=100.):
    b=data[group].to_numpy()
    n=np.bincount(b)
    top=np.zeros(len(b),bool)
    for j in range(len(names)):
        tot=np.bincount(b,weights=x[:,j])
        top|=((tot>0)&(tot<n))[b]
    if top.sum()<25:return None
    ids=data.pid.to_numpy()[top]
    count,labels=np.unique(ids,return_inverse=True)
    m=len(count);n=len(ids)
    if m<3:return None
    take=names
    if effect is not None:
        z=np.asarray(effect,dtype=float)
        require(len(z)==len(data)and np.isfinite(z).all(),'Indicador')
        x=np.column_stack([x[:,:len(names)]*z[:,None],x])
    a,ng=demean(np.column_stack([x[top],y[top]]),b[top])
    p=x.shape[1];span=n-p-ng
    if span<10:return None
    xx=a[:,:p];yy=a[:,p:]
    coef,_,rank,_=np.linalg.lstsq(xx,yy,rcond=1.e-10)
    if rank<p:return None
    inv=np.linalg.inv(xx.T@xx)[:len(names)]
    err=yy-xx@coef
    result=[]
    for j,name in enumerate(take):
        load=xx@inv[j]
        score=np.zeros((m,y.shape[1]))
        np.add.at(score,labels,err*load[:,None])
        require(np.abs(score.sum(axis=0)).max()<1.e-6,'Error de proyección')
        se=scale*np.sqrt(np.sum(score*score,0)*(n-1.)/span*m/(m-1.))
        val=coef[j]*scale
        q=stats.t.ppf(.975,m-1)
        p0=2*stats.t.sf(np.abs(np.divide(val,se,out=np.full_like(val,np.nan),where=se>1.e-12)),m-1)
        for k in range(len(se)):
            result.append(dict(predictor=name,ind=k,personas=m,nucleos=n,estratos=ng,media=val[k],se=se[k],li=val[k]-q*se[k],ls=val[k]+q*se[k],p=p0[k]))
    return result

def estimates(d,f,cl):
    rows=[];grouped=[];support=[];between=[];aux=[]
    require((d.alto|d.bajo).all(),'Cobertura de ADNC')
    zones=[('todas',d.principal),('validas',d.limpio),('alto',d.principal&d.alto),('bajo',d.principal&d.bajo),
              ('MTG_DFC',d.principal&d.r.isin(['MTG','DFC']))]
    for r in sorted(set(d.r)):zones.append((r,d.principal&d.r.eq(r)))
    def record(data,x,y,names,keys,windows,group='gfull',effect=None):
        info=fixed_cr1(data,x,y,names,group,effect)
        if info is not None:
            for tag in info:
                win=windows[tag.pop('ind')]
                grouped.append(dict(**keys,ventana=win,**tag))
    for label,flag in zones:
        s=d.loc[flag].reset_index(drop=True)
        if len(s)<30:continue
        built=build(s,f)
        options=['lineal','sin_VGF','sin_RUNX2','sin_diversidad','cuadrado','sin_ajuste','sin_pico','lote']
        if cl=='Sst':options.append('con_SST')
        if label!='todas':options=['lineal']
        for mode in options:
            complete=mode=='lineal'and label=='todas'
            tags=dict(tipo=cl,grupo=label,modelo=mode)
            x,markers,h=design(s,mode)
            y=built if complete else built[['objetivo','otros','dif_otros']]
            values=y.to_numpy(float);windows=y.columns.to_list()
            if mode!='lote':
                v,ok,meta=within(s,x,values,len(markers))
                for reason,z in meta.groupby('motivo'):
                    support.append(dict(**tags,motivo=reason,muestras=len(z),nucleos=z.n.sum(),gl_min=z.gl.min()))
                if len(ok)>=2:
                    for j,name in enumerate(markers):
                        if name=='SST':continue
                        for win,rec in zip(windows,contrast(v[:,j,:],seed=842771)):
                            rec.pop('ajustada')
                            rows.append(dict(**tags,predictor=name,ventana=win,nucleos=int(ok.n.sum()),suficiente=len(ok)>=10,**rec))
            record(s,x,values,markers,tags,windows,'glote'if mode=='lote'else'gfull')
            if mode!='lineal':continue
            if label in ['todas','MTG_DFC']:
                effect=s.alto if label=='todas'else s.r.eq('MTG')
                tag=dict(tags,modelo='interaccion_alto'if label=='todas'else'interaccion_MTG')
                record(s,x,values[:,:1],markers,tag,windows,effect=effect)
            # Diferencia en VGF tomando RUNX2 como predictor, con el pico o sin él.
            for with_peak in [False,True]:
                z=x[:,0:1];names=['RUNX2']
                if with_peak:
                    z=np.column_stack([z,built.objetivo.to_numpy()])
                    names.append('ATAC')
                z=np.column_stack([z,h])
                tag=dict(tags,modelo='VGF_con_pico'if with_peak else'VGF_sin_pico')
                record(s,z,x[:,1:2],names,tag,['ARN_VGF'])
        if label not in ['todas','MTG_DFC','alto','bajo','validas']:
            by=s.groupby('pid')
            u=by.size()
            pr=pd.DataFrame({'n':u,'t':by.u.sum(),'f':by.f.sum(),'g':by.g.sum(),'picos':by.picos.sum(),
               'p':s.objetivo.gt(0).groupby(s.pid).mean(),'alto':by.alto.mean()})
            pr['rp']=np.log2(.5+by.RUNX2.sum()*1.e6/pr.t)
            pr['vp']=np.log2(.5+by.VGF.sum()*1.e6/pr.t)
            for ct in [30,50]:
                z=pr[pr.n.ge(ct)]
                if len(z)<15:continue
                q=np.column_stack([np.log(z.n),np.log(z.t/z.n),np.log(z.f/z.n),z.alto])
                for pred,other in [('rp','vp'),('vp','rp')]:
                    for name,ctrl in [('simple',np.empty((len(z),0))),('ajuste',q),('mutuo',np.column_stack([q,z[other]]))]:
                        res=regress(z[pred],100*z.p,ctrl)
                        if res is not None:between.append(dict(tipo=cl,region=label,minimo=ct,predictor='RUNX2'if pred=='rp'else'VGF',
                                                modelo=name,**fields(res,0)))
        print(cl,label,len(s),s.pid.nunique(),flush=True)
    for name,lst in [('personas',rows),('agrupado',grouped)]:
        z=pd.DataFrame(lst)
        a=z[(z.modelo=='lineal')&(z.grupo=='todas')]
        for pred in ['RUNX2','VGF']:
            q=a[a.predictor==pred]
            g=q[q.ventana.isin(f.loc[f.control,'columna'])]
            if not len(g):continue
            ref=q[q.ventana=='objetivo'].iloc[0]
            dif=q[q.ventana=='dif_otros'].iloc[0]
            require(len(g)==50 and g.personas.eq(ref.personas).all(),'Controles')
            np.testing.assert_allclose(dif.media,ref.media-g.media.mean(),atol=1.e-9,rtol=1.e-9)
            aux.append(dict(tipo=cl,metodo=name,predictor=pred,personas=ref.personas,nucleos=ref.nucleos,objetivo=ref.media,controles=len(g),
                 menores_iguales=(g.media<=ref.media).sum(),mayores_iguales=(g.media>=ref.media).sum(),minimo=g.media.min(),
                 maximo=g.media.max(),mediana=g.media.median(),media=g.media.mean(),p_dif=dif.p))
    return dict(personas=rows,agrupado=grouped,soporte=support,entre=between,controles=aux)
def save_one(root,cl):
    d,f,info=layout(root,cl)
    if info.toca==0:print(cl,'Sin solape',flush=True);return
    for name,lst in estimates(d,f,cl).items():
        if not len(lst):continue
        emit(root/'res','sea_epigen_'+name+'_'+cl,lst)
        if name in ['personas','agrupado']:
            u=pd.DataFrame(lst)
            print(u[(u.modelo=='lineal')&(u.grupo=='todas')&(u.ventana=='objetivo')][['tipo','predictor','personas','media','li','ls','p']].round(5).to_string(index=False),flush=True)
def finalize(root):
    for name in ['personas','agrupado','entre']:
        vals=[]
        for cl in SUB:
            tag='sea_epigen_'+name+'_'+cl
            if dfres(root,'sea_atac_'+cl).toca.iat[0]>0:vals.append(dfres(root,tag))
        if not vals:continue
        t=pd.concat(vals,ignore_index=True)
        t['holm_total']=holm(t.p.fillna(1.))
        if name!='entre':
            flags=t.ventana.eq('objetivo')&t.modelo.eq('lineal')&t.grupo.eq('todas')
            t['holm_cuatro']=np.nan
            t.loc[flags,'holm_cuatro']=revise(t[flags],['predictor'],4).holm.to_numpy()
            w=t.ventana.eq('dif_otros')&t.modelo.eq('lineal')&t.grupo.eq('todas')
            t['holm_picos']=np.nan
            t.loc[w,'holm_picos']=revise(t[w],['predictor'],4).holm.to_numpy()
            g=t.ventana.eq('objetivo')&t.modelo.eq('lineal')&~t.grupo.isin(['todas','validas','alto','bajo','MTG_DFC'])
            t['holm_regiones']=np.nan;t.loc[g,'holm_regiones']=holm(t.loc[g,'p'].fillna(1.))
            print(name,t.loc[flags,['tipo','predictor','personas','nucleos','media','li','ls','p','holm_cuatro']].round(6).to_string(index=False))
        emit(root/'res','sea_epigen_'+name,t)

def reference():
    rng=np.random.default_rng(864382)
    n=1200
    d=pd.DataFrame({'pid':np.repeat(np.arange(12),100),'sub':rng.integers(0,3,size=n)})
    d['gfull']=d.pid*3+d['sub']
    x=np.column_stack([rng.integers(0,2,(n,2)),rng.normal(size=(n,4))])
    y=rng.normal(size=(n,6))
    for g in [None,(d.pid>6).to_numpy(float)]:
        result=fixed_cr1(d,x,y,['R','V'],'gfull',effect=g)
        w=x if g is None else np.column_stack([x[:,:2]*g[:,None],x])
        m=np.column_stack([w,np.eye(36)[d.gfull.to_numpy()]])
        coef=np.linalg.lstsq(m,y,rcond=None)[0]
        inv=np.linalg.pinv(m)
        res=y-m@coef
        for row in result:
            i=['R','V'].index(row['predictor']);j=row['ind']
            np.testing.assert_allclose(row['media'],100*coef[i,j],atol=1.e-10)
            score=np.stack([inv[i,d.pid==k]@res[d.pid==k,j]for k in range(12)])
            se=100*np.linalg.norm(score)*np.sqrt(12*(n-1)/(11*(n-m.shape[1])))
            np.testing.assert_allclose(row['se'],se,rtol=1.e-10)
    print('Proyecciones y errores contrastados con variables indicadoras',flush=True)
if __name__=='__main__':
    reference()
    for cl in sys.argv[2:]:
        if cl=='--cerrar':finalize(Path(sys.argv[1]))
        else:save_one(Path(sys.argv[1]),cl)
