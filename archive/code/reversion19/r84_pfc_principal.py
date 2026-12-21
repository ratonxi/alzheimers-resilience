"""VGF medido por ARN y ATAC en el mismo núcleo prefrontal. Observación por muestra."""
from r84_captura import *
from scipy import stats
from r75_sst_medir import contrast,holm,demean
def demographics(root):
    a,d=load_design(root)
    did=pd.Index(sorted(pd.unique(a.SampleID)))
    t=d.set_index('SampleID').loc[did,['Age','PMI','Sex','BrainBank','cohort']].reset_index(drop=True)
    require(len(t)==357 and t.notna().all().all()and t.Sex.nunique()==2 and t.BrainBank.nunique()==4,'Muestras de referencia')
    require(t.groupby('BrainBank').cohort.nunique().eq(1).all(),'Banco')
    t.index.name='pid'
    return t
def dfres(root,name):return pd.read_csv(root/'res'/('r84_'+name+'.tsv'),sep='\t',low_memory=False)
def logcov(d,kind):
    g=d.G.to_numpy(float)-(d.VGF.to_numpy()>0)-(d.SST.to_numpy()>0)
    u=d.U.to_numpy(float)-d.VGF.to_numpy(float)-d.SST.to_numpy(float)
    cols={'u':u,'g':g,'picos':d.picos.to_numpy(float)}
    keys=['fr','cis']
    if kind=='sin_frag':keys=[]
    if kind=='cuenta':keys=['cuenta']
    if kind=='cis':keys=keys[::-1]
    if kind=='sin_genes':cols.pop('g')
    for key in keys:
        v=d[key].to_numpy(float)
        if np.all(np.isfinite(v)&(v>0)) and not any(np.array_equal(v,f)for f in cols.values()):
            cols[key]=v;break
    B=np.column_stack(list(cols.values()))
    require(np.isfinite(B).all() and (B>0).all(),'Calidad técnica')
    B=np.log10(B);B-=B.mean(axis=0)
    if kind=='cuadrado':B=np.column_stack([B,B**2])
    if kind=='crudo':return B[:,:0],'ninguna'
    return B,','.join(cols)
def inputs(root):
    d=demographics(root)
    r=load_private(root,'pfc_arn')
    b=load_private(root,'pfc_atac')
    f=dfres(root,'pfc_seleccion_atac')
    qc=dfres(root,'pfc_qc_atac').iloc[0]
    for v in [r,b]:
        require(v.fila.is_unique and len(v)==NINN and v.ct.eq('InN').all(),'Censo')
    fields=['fila','pid','ct','sub','coh']
    r=r.sort_values('fila',ignore_index=True);b=b.sort_values('fila',ignore_index=True)
    for k in fields:require(np.array_equal(r[k].values,b[k].values),'Desacuerdo en '+k)
    col=['fila','pid','ct','sub','coh','batch','U','G','mt','rb','SST','RUNX2','VGF']
    data=r[col].copy()
    require(np.array_equal(data.coh.to_numpy(),d.cohort.to_numpy()[data.pid]),'Poblaciones')
    for k in ['Age','PMI','Sex','BrainBank']:data[k]=d[k].to_numpy()[data.pid]
    more=b.drop(columns=fields+['inner'])
    require(len(data.columns.intersection(more.columns))==0,'Columnas repetidas')
    data=pd.concat([data,more],axis=1)
    require(data.fila.is_unique and set(data['sub'])==set(INN),'Subclases')
    return data,f,qc
def panel(data,f):
    yy={}
    def build(key):
        cols=f.loc[f[key],'columna'].to_list()
        if not len(cols):return
        v=data[cols].to_numpy()
        yy[key]=np.any(v>0,1).astype(float)
        require(np.array_equal(yy[key].astype(bool),data['abre_'+key]),'Reconstrucción del indicador')
    for key in ['objetivo','tss','solape','resto_amplio','izquierda','derecha']:build(key)
    ctrl=[]
    for row in f.itertuples():
        v=data[row.columna].to_numpy().astype(float)
        require((v>0).sum()==row.n and v.sum()==row.suma,'Intersección ATAC')
        yy[row.columna]=(v>0).astype(float)
        if row.control:ctrl.append(row.columna)
    if ctrl:
        require(len(ctrl)==50,'Picos externos')
        yy['media_externos']=np.mean([yy[k]for k in ctrl],axis=0)
    if 'objetivo' in yy:
        for k in ['resto_amplio','izquierda','derecha','media_externos']:
            if k in yy:yy['dif_'+k]=yy['objetivo']-yy[k]
        for k in ctrl:yy['dif_'+k]=yy['objetivo']-yy[k]
    return pd.DataFrame(yy)
def predictors(d,kind):
    b,name=logcov(d,kind)
    markers=['VGF']if kind=='sin_sst'else['VGF','SST']
    x=np.column_stack([(d[m].to_numpy()>0).astype(float)for m in markers]+[b])
    return x,markers,name
def individual(g,x,y,h):
    n=len(x);p=x.shape[1]
    if n<30:return None,'menos_30',0
    if np.min(np.minimum(x[:,:h].sum(axis=0),n-x[:,:h].sum(axis=0)))<3:return None,'positivos_negativos',0
    a,ng=demean(np.column_stack([x,y]),g)
    df=n-ng-p
    if df<10:return None,'grados',df
    z,_,rank,_=np.linalg.lstsq(a[:,:p],a[:,p:],rcond=1.e-10)
    if rank<p:return None,'rango',df
    return 100*z[:h], 'ok',df
def people(d,x,y,h):
    p=d.pid.to_numpy()
    grp=pd.factorize(d['sub'],sort=True)[0]
    estimates=[];rows=[]
    for key,index in d.groupby('pid',sort=True).indices.items():
        b,c,df=individual(grp[index],x[index],y[index],h)
        if b is not None:estimates.append(b)
        rows.append(dict(pid=key,soporte=c,df=df,n=len(index),edad=d.Age.iat[index[0]],cohorte=d.coh.iat[index[0]],
                         pos=int(x[index,0].sum()),marca=int(d.SST.to_numpy()[index].astype(bool).sum())))
    meta=pd.DataFrame(rows)
    ok=meta[meta.soporte.eq('ok')].reset_index(drop=True)
    v=np.asarray(estimates).reshape(len(ok),h,y.shape[1])
    return v,ok,meta
def pooled(d,x,y,h,age=False):
    # Efectos fijos por muestra y subclase, únicamente estratos informativos para alguno de los marcadores.
    b=pd.factorize(pd.MultiIndex.from_frame(d[['pid','sub']]),sort=False)[0]
    keep=np.zeros(len(d),bool);freq=np.bincount(b)
    for j in range(h):
        total=np.bincount(b,x[:,j])
        keep|=((total>0)&(total<freq))[b]
    if keep.sum()<30:return None
    ids=d.pid.to_numpy()[keep]
    inv_pid,cnt=np.unique(ids,return_counts=True)
    n=len(ids);m=len(cnt)
    if m<3:return None
    if age:x=np.column_stack([x[:,0]*(d.Age.to_numpy()-55.)/10.,x])
    p=x.shape[1]
    a,ng=demean(np.column_stack([x[keep],y[keep]]),b[keep])
    x=a[:,:p];z=a[:,p:]
    coef,_,rank,_=np.linalg.lstsq(x,z,rcond=1.e-10)
    if rank<p or n-ng-p<10:return None
    loading=x@np.linalg.inv(x.T@x)[:,0]
    err=z-x@coef
    sums=np.zeros((m,y.shape[1]))
    np.add.at(sums,np.searchsorted(inv_pid,ids),err*loading[:,None])
    require(np.abs(sums.sum(axis=0)).max()<1.e-6,'Ecuación normal')
    se=100.*np.sqrt(np.sum(sums*sums,0)*m/(m-1.)*(n-1.)/(n-p-ng))
    effect=100.*coef[0]
    q=stats.t.ppf(.975,m-1)
    t=np.divide(effect,se,out=np.zeros_like(effect),where=se>1.e-12)
    prob=2*stats.t.sf(abs(t),m-1)
    return [dict(personas=m,nucleos=n,estratos=ng,media=effect[j],li=effect[j]-q*se[j],ls=effect[j]+q*se[j],
            se=se[j],p=prob[j]if se[j]>1.e-12 else np.nan)for j in range(y.shape[1])]

def strata(d):
    return {'todas':np.ones(len(d),bool),'HBCC':d.coh.eq('HBCC').to_numpy(),'NABEC':d.coh.eq('NABEC').to_numpy(),
          'desde_65':d.Age.ge(65).to_numpy(),'antes_65':d.Age.lt(65).to_numpy(),'desde_30':d.Age.ge(30).to_numpy()}
def coverage(d,f,y,note):
    rows=[]
    for typ in [*INN,'InN']:
        where=d['sub'].eq(typ)if typ in INN else d.ct.eq(typ)
        for group,mask in strata(d).items():
            sel=where&mask
            u=d[sel]
            for k in ['objetivo','tss','solape','resto_amplio','izquierda','derecha']:
                if k not in y:continue
                l=y.loc[sel,k]
                v=u.VGF.gt(0);w=u.SST.gt(0);p=u.RUNX2.gt(0)
                rows.append(dict(tipo=typ,grupo=group,definicion=note,ventana=k,
                     muestras=u.pid.nunique(),n=len(u),con_vgf=u.loc[v,'pid'].nunique(),vgf=v.sum(),sst=w.sum(),runx2=p.sum(),
                     atac=l.sum(),vgf_atac=l[v].sum(),sin_vgf_atac=l[~v].sum(),sst_vgf=(v&w).sum(),
                     n_umi=u.U.median(),n_genes=u.G.median(),n_picos=u.picos.median()))
    return rows
def trend(v,age):
    t=(np.asarray(age,dtype=float)-55.)/10.
    if len(t)<10 or np.var(t)<1.e-10:return None
    x=np.column_stack([np.ones(len(t)),t])
    inv=np.linalg.inv(x.T@x)
    h=np.sum((x@inv)*x,1)
    if np.max(h)>.99999:return None
    b=inv@x.T@v
    se=np.linalg.norm((v-x@b)/(1-h)*(x@inv[:,1]))
    q=stats.t.ppf(.975,len(t)-2)
    return dict(por_decada=b[1],se=se,li=b[1]-q*se,ls=b[1]+q*se,p=2*stats.t.sf(abs(b[1]/se),len(t)-2) if se>1.e-13 else np.nan)
def revise(a,keys,m=None):
    if not len(a):return a
    t=pd.DataFrame(a)
    out=np.full(len(t),np.nan)
    for k,j in t.groupby(keys,dropna=False).indices.items():
        p=t.p.to_numpy(float)[j]
        size=len(p)if m is None else m
        require(size>=len(p),'Tamaño de familia')
        u=holm(np.r_[np.nan_to_num(p,nan=1.),np.ones(size-len(p))])
        out[j]=u[:len(p)]
    out[t.p.isna()]=np.nan
    t['holm']=out
    return t
def full(root):
    d,f,qc=inputs(root)
    note='exacta'if qc.exactos else ('aproximacion'if qc.picos_solape else 'ausente')
    y0=panel(d,f)
    out=root/'res'
    emit(out,'pfc_coincidencia',coverage(d,f,y0,note))
    compact=[k for k in y0 if not k.startswith('p0')and not k.startswith('dif_p')]
    obs=[];aggregate=[];age0=[];sup=[];windows=[]
    for typ in [*INN,'InN']:
        sel=d['sub'].eq(typ)if typ in INN else d.ct.eq(typ)
        u=d.loc[sel].reset_index(drop=True)
        for kind in (['lineal','sin_sst','cuadrado','crudo','sin_genes','sin_frag','cuenta','cis']if typ==INN[0]else['lineal','sin_sst']):
            wide=kind=='lineal'and typ==INN[0]
            y=y0.loc[sel].reset_index(drop=True)
            if not wide:y=y[[g for g in compact if g in ('objetivo','tss','resto_amplio','dif_resto_amplio','dif_media_externos')]]
            if not len(y.columns):continue
            base=y.to_numpy(float)
            x,markers,cov=predictors(u,kind)
            h=len(markers)
            v,ok,meta=people(u,x,base,h)
            key=dict(tipo=typ,definicion=note,modelo=kind,covariables=cov)
            for tag,g in meta.groupby('soporte'):
                sup.append(dict(**key,soporte=tag,personas=len(g),nucleos=g.n.sum(),positivos=g.pos.sum(),sst=g.marca.sum(),df_min=g.df.min()))
            ages,cohs=ok.edad.to_numpy(),ok.cohorte.to_numpy()
            flags={'todas':np.ones(len(ok),bool),'HBCC':cohs=='HBCC','NABEC':cohs=='NABEC','desde_65':ages>=65,'antes_65':ages<65,'desde_30':ages>=30}
            for group,where in strata(u).items():
                if kind not in ['lineal','sin_sst']and group!='todas':continue
                if kind=='sin_sst'and typ!=INN[0]and group!='todas':continue
                ks=y.columns.to_list()if wide and group=='todas'else [k for k in y if k in compact]
                if not ks:continue
                idx=y.columns.get_indexer(ks)
                pos=flags[group]
                label=dict(**key,grupo=group)
                if pos.sum()>=2:
                    info=contrast(v[pos,0,:][:,idx],seed=84211)
                    for tag,r in zip(ks,info):
                        del r['ajustada']
                        obs.append(dict(**label,ventana=tag,nucleos=int(ok.loc[pos,'n'].sum()),vgf=int(ok.loc[pos,'pos'].sum()),
                              suficiente=bool(pos.sum()>=10),**r))
                    if wide and group=='todas':
                        for j in idx:
                            a=trend(v[pos,0,j],ages[pos])
                            if a is not None:age0.append(dict(**label,ventana=y.columns[j],**a))
                for interaction in [False,True]if group=='todas'and kind=='lineal'else[False]:
                    data=pooled(u[where],x[where],base[where][:,idx],h,age=interaction)
                    if data is not None:
                        for tag,r in zip(ks,data):
                            aggregate.append(dict(**label,ventana=tag,efecto='interaccion_decada'if interaction else'nivel',**r))
            print('Fin',typ,kind,len(ok),'muestras estimables',flush=True)
    for name,lst in [('por_muestra',obs),('agrupada',aggregate)]:
        t=pd.DataFrame(lst)
        if not len(t):continue
        if 'efecto'not in t:t['efecto']='nivel'
        t['holm_tipos']=np.nan;t['holm_cohortes']=np.nan
        t['holm_ventanas']=np.nan;t['holm_externos']=np.nan
        cm=t.modelo.eq('lineal')&t.efecto.eq('nivel')
        for label,flag,keys,k in [
           ('tipos',cm&t.grupo.eq('todas')&t.ventana.eq('objetivo'),['grupo'],5),
           ('cohortes',cm&t.grupo.isin(['HBCC','NABEC'])&t.ventana.eq('objetivo'),['grupo','efecto'],5),
           ('ventanas',cm&t.tipo.eq(INN[0])&t.grupo.eq('todas')&t.ventana.isin(['dif_resto_amplio','dif_izquierda','dif_derecha','dif_media_externos']),['grupo'],4),
           ('externos',cm&t.tipo.eq(INN[0])&t.grupo.eq('todas')&t.ventana.str.startswith('dif_p'),['grupo'],50)]:
            if flag.any():t.loc[flag,'holm_'+label]=revise(t[flag],keys,k).holm.to_numpy()
        sec=cm&t.ventana.eq('objetivo')&t.grupo.isin(['HBCC','NABEC'])
        t['holm_diez']=np.nan
        if sec.any():t.loc[sec,'holm_diez']=revise(t[sec],['efecto'],10).holm.to_numpy()
        t['holm_total']=holm(t.p.fillna(1.))
        t['primaria']=(name=='por_muestra')&(note=='exacta')&cm&t.tipo.eq(INN[0])&t.grupo.eq('todas')&t.ventana.eq('objetivo')&t.personas.ge(10)
        emit(out,'pfc_'+name,t)
        focus=t.loc[cm&t.grupo.eq('todas')&t.ventana.eq('objetivo'),['definicion','tipo','personas','nucleos','media','li','ls','p','holm_tipos','primaria']]
        print(focus.round(5).to_string(index=False),flush=True)
        if len(focus):
            for row in focus[focus.tipo==INN[0]].itertuples():
                keys=f.loc[f.control,'columna'].to_list()
                w=t.loc[cm&t.tipo.eq(INN[0])&t.grupo.eq('todas')&t.ventana.isin(keys)]
                require(len(w)==50 and w.personas.eq(row.personas).all(),'Mismo soporte')
                windows.append(dict(metodo=name,personas=row.personas,media=row.media,picos=len(w),superan=w.media.ge(row.media).sum(),minimo=w.media.min(),
                     mediana=w.media.median(),maximo=w.media.max(),media_externa=w.media.mean(),diferencia=row.media-w.media.mean()))
    emit(out,'pfc_soporte',sup)
    if len(age0):emit(out,'pfc_pendientes',revise(age0,['modelo']))
    if windows:emit(out,'pfc_comparadores',windows)

def testing():
    rng=np.random.default_rng(81425)
    k=11;m=95;n=k*m
    df=pd.DataFrame({'pid':np.repeat(np.arange(k),m),'sub':rng.integers(0,3,n),'Age':np.repeat(np.arange(k)*5+30,m),'coh':'A',
                     'SST':rng.integers(0,2,n),'VGF':rng.integers(0,2,n),'G':rng.integers(500,1000,n),'U':rng.integers(1800,3000,n),
                     'picos':rng.integers(500,1000,n),'fr':rng.integers(2000,3000,n),'cis':rng.integers(1500,3000,n)})
    x,_,_=predictors(df,'lineal')
    y=rng.integers(0,2,(n,7))
    v,s,r=people(df,x,y,2)
    require(v.shape==(k,2,7)and len(s)==k,'Referencia')
    u=pooled(df,x,y,2)
    for j in range(k):
        a=df.pid==j
        z=np.column_stack([x[a],np.eye(3)[df['sub'][a]]])
        np.testing.assert_allclose(np.linalg.lstsq(z,100.*y[a],rcond=None)[0][:2],v[j],atol=1.e-10)
    Z=np.column_stack([x,np.eye(k*3)[3*df.pid+df['sub']]])
    b=np.linalg.lstsq(Z,100*y,rcond=None)[0]
    np.testing.assert_allclose([r['media']for r in u],b[0],atol=1.e-10)
    a=np.linalg.pinv(Z)[0]
    se=np.linalg.norm(np.stack([a[df.pid==j]@(100*y-Z@b)[df.pid==j] for j in range(k)]),axis=0)*np.sqrt(k*(n-1)/((k-1)*(n-Z.shape[1])))
    np.testing.assert_allclose([r['se']for r in u],se,atol=1.e-10)
    a=pooled(df,x,y,2,age=True)
    age=np.column_stack([(df.Age.to_numpy()-55.)/10.*x[:,0],Z])
    np.testing.assert_allclose([r['media']for r in a],np.linalg.lstsq(age,y*100.,rcond=None)[0][0],atol=1.e-10)
    require(revise(pd.DataFrame([{'p':.04,'s':3},{'p':.09,'s':3}]),['s'],4).holm.iat[0]==.16,'Holm')
    print('Prueba verificada contra indicadores independientes por muestra y subtipo',flush=True)
if __name__=='__main__':
    testing()
    if len(sys.argv)>1:full(Path(sys.argv[1]))
