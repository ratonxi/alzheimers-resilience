"""Volúmenes ex vivo. Procedimiento analítico en todos los participantes con imagen y seguimiento."""
from r84_sea_cognicion import *
from sea_datos import xdata,remap
from functools import lru_cache
Y=['memoria','casi','ejecutiva','lenguaje','espacial']
LATERAL=BASE+['derecho']
IT='Inferior Temporal Cortex'
HC='Hemisphere Cortex'
@lru_cache(None)
def images():
    raw=xdata('sea-ad_cohort_mri_volumetrics.xlsx')
    t=pd.DataFrame(raw[1:],columns=raw[0]).set_index('Donor ID').apply(pd.to_numeric,errors='coerce')
    a=remap(t.loc[:,t.columns.str.startswith('Left ')].dropna())
    b=remap(t.loc[:,t.columns.str.startswith('Right ')].dropna())
    a.columns=a.columns.str.slice(5).str.removesuffix(' Volume')
    b.columns=b.columns.str.slice(6).str.removesuffix(' Volume')
    demand(len(a)==33 and len(b)==46 and set(a.columns)==set(b.columns) and a.columns.is_unique,'Atlas')
    u=a.combine_first(b)[a.columns]
    demand(u.shape==(79,75)and u.eq(0).sum().sum()==4 and not u.lt(0).any().any(),'Tamaño o ceros')
    d=clin().loc[u.index].copy()
    np.testing.assert_array_equal(d.derecho,u.index.isin(b.index))
    cols={IT:'inferior',HC:'cortical','Hippocampus':'hipocampo','Middle Temporal Cortex':'medio'}
    for k,j in cols.items():np.testing.assert_allclose(np.log(u[k]),d[j],atol=2.e-13)
    for y in Y:demand(d[y].notna().equals(d.memoria.notna()),'Soporte distinto entre dominios')
    d=d.dropna(subset=['memoria',*CORT])
    demand(len(d)==64 and d.estudio.sum()==43 and d.act.eq(1).all(),'Cohorte')
    return d,u.loc[d.index]
def transfer_train(d,cc,x,y,tr,te):
    assert not np.any(tr&te)and np.any(tr)and np.any(te)
    a=np.asarray(d[cc],float)
    if x is not None:a=np.c_[a,x]
    t=a[tr]
    s=t.std(0)
    ok=s>1.e-10
    z=np.c_[np.ones(len(a)),(a[:,ok]-t[:,ok].mean(0))/s[ok]]
    pred=z[te]@np.linalg.lstsq(z[tr],y[tr],rcond=1.e-10)[0]
    return pred
def press(a,x,y):
    # Eliminación de una persona con identidades de la matriz de proyección para todos los predictores.
    q=regressors(a);v=residual(y,q)
    z=residual(x,q);s=np.linalg.norm(z,axis=0)
    demand(min(s)>1.e-10,'Variación insuficiente')
    z=z/s
    h=(q*q).sum(1)
    w=1.-h[:,None]-z*z
    demand(np.min(w)>1.e-9,'Apalancamiento unitario')
    e0=v/(1.-h)
    e1=(v[:,None]-z*(v@z))/w
    return e0,e1
def summarize(e0,e1):
    mse=np.mean(e0*e0);new=np.mean(e1*e1)
    return dict(n=len(e0),ecm_base=mse,ecm_nuevo=new,fraccion=1.-new/mse,rmse_relativo=1.-np.sqrt(new/mse),
      eam_base=np.abs(e0).mean(),eam_nuevo=np.abs(e1).mean(),mejoran=(np.abs(e1)<np.abs(e0)).sum())
def check_press(d,cc,x,y):
    a=x.to_numpy()
    base,trial=press(d[cc],a,y)
    for i in range(len(d)):
        test=np.arange(len(d))==i
        yy=y[i]
        p0=transfer_train(d,cc,None,y,~test,test)
        np.testing.assert_allclose(base[i],yy-p0[0],rtol=1.e-8,atol=1.e-10)
        for j in np.unique([0,x.columns.get_loc(IT),x.columns.get_loc('Hippocampus'),len(x.columns)-1,(i*17)%len(x.columns)]):
            p1=transfer_train(d,cc,a[:,j],y,~test,test)
            np.testing.assert_allclose(trial[i,j],yy-p1[0],rtol=1.e-8,atol=1.e-10)
def dataset(name):
    d,t=images()
    d=d.copy();t=t.copy();cc=CORT
    if name=='sin_corteza':cc=LATERAL
    else:t=t.drop(columns=HC)
    if name!='lineal':t=np.log(t.where(t>0))
    if name=='completa':
        t=t.dropna()
        d=d.loc[t.index]
    return d,t,cc
def common_groups(x):
    groups={}
    for col in x.columns:
        key=tuple(x[col].notna())
        groups.setdefault(key,[]).append(col)
    return groups
def errors(a,x,y):
    valid=x.notna().to_numpy()
    e0=np.zeros_like(valid,dtype=float);e1=e0.copy()
    for ok,names in common_groups(x).items():
        ok=np.asarray(ok,bool)
        b0,b1=press(a[ok],x.loc[ok,names].to_numpy(dtype=float),y[ok])
        ix=np.ix_(ok,x.columns.get_indexer(names))
        e0[ix]=b0[:,None];e1[ix]=b1
    return e0,e1,valid
def pick(e0,e1):
    return 1.-(e1*e1).sum(0)/(e0*e0).sum(0)
def ordinal(v):
    order=np.argsort(-v,kind='stable')
    rank=np.empty(len(v),int)
    rank[order]=np.arange(len(v))+1
    return rank
def analyse(name,domain):
    d,x,cc=dataset(name)
    a=d[cc].to_numpy(dtype=float)
    y=d[domain].to_numpy(float)
    cols=x.columns
    n=len(d)
    if domain=='memoria'and name=='completa':check_press(d,cc,x,y)
    base,trial,obs=errors(a,x,y)
    full=pick(base,trial)
    position=ordinal(full)
    leave=[];ch=[];ref=[];new=[];fallback=0
    for ix in range(n):
        ok=np.arange(n)!=ix
        b,t,_=errors(a[ok],x.loc[ok],y[ok])
        u=pick(b,t);leave.append(u)
        j=np.argmax(u)
        ch.append(j)
        ref.append(base[ix,cols.get_loc(IT)])
        if u[j]<=0 or not obs[ix,j]:
            new.append(ref[-1]);fallback+=1
        else:new.append(trial[ix,j])
    leave=np.array(leave)
    chosen=np.bincount(ch,minlength=len(cols))
    record=dict(analisis=name,resultado=domain)
    nested=dict(**record,veces_ITG=chosen[cols.get_loc(IT)],retornos_base=fallback,distintas=(chosen>0).sum(),
          **summarize(np.array(ref),np.array(new)))
    rows=[]
    for j,key in enumerate(cols):
        ok=obs[:,j]
        delta=summarize(base[ok,j],trial[ok,j])
        v=hc3(x.loc[ok,key],y[ok],a[ok],rank_x=False)
        demand(v.pop('n')==delta['n'] and abs(full[j]-delta['fraccion'])<1.e-10,'Denominador')
        q=regressors(a[ok])
        r=pcorr(x.loc[ok,key].to_numpy(),y[ok],q)
        rows.append(dict(**record,region=key,puesto=position[j],veces_primera=chosen[j],excluidas=n-ok.sum(),
          minima=leave[:,j].min(),maxima=leave[:,j].max(),r_parcial=r,**delta,**v))
    return rows,nested
def permutation():
    d,x,cc=dataset('completa')
    y=d.memoria.to_numpy(float)
    a=d[cc].to_numpy(float)
    z=x.to_numpy(float)
    base,trial=press(a,z,y)
    gain=pick(base,trial)
    q=regressors(a)
    h=(q*q).sum(1)
    v=residual(y,q);g=y-v
    zx=normalized(residual(z,q))
    den=1.-h[:,None]-zx*zx
    n=len(d);ns=9999
    for method in ('permutacion','cambio_signo'):
        rng=np.random.default_rng(855720)
        def batch_loo(yy):
            yy=residual(yy.T,q).T
            u0=(yy/(1.-h))**2
            proj=yy@zx
            # Forma factorizada para evitar generar un cubo gigantesco en cada iteración.
            ww=1./den**2
            u1=(yy*yy)@ww-2.*proj*(yy@(zx*ww))+(proj**2)*np.sum((zx**2)*ww,axis=0)
            return 1.-u1/u0.sum(1)[:,None]
        np.testing.assert_allclose(batch_loo(y[None,:])[0],gain,atol=2.e-12)
        if method=='permutacion':draws=v[np.argsort(rng.random((ns,n)),axis=1)]
        else:draws=(v/np.sqrt(1.-h))*rng.choice([-1.,1.],size=(ns,n))
        dist=batch_loo(g+draws)
        maximum=dist.max(1)
        for j,key in enumerate(x):
            yield dict(metodo=method,region=key,n=n,repeticiones=ns,mejora=gain[j],puesto=ordinal(gain)[j],
              p=(1.+np.sum(dist[:,j]>=gain[j]-1.e-13))/(ns+1),p_max=(1.+np.sum(maximum>=gain[j]-1.e-13))/(ns+1),
              mediana_max=np.median(maximum),p95_max=np.quantile(maximum,.95))
def transport():
    d,x,cc=dataset('positivos')
    d,x=d.copy(),x.copy()
    y=d.memoria.to_numpy(float)
    a=d[cc].to_numpy(dtype=float)
    for training in [True,False]:
        tr=d.estudio.eq(training).to_numpy()
        te=~tr
        assert tr.sum() in [43,21]
        b,t,_=errors(a[tr],x.loc[tr],y[tr])
        g=pick(b,t);jb=np.argmax(g)
        p0=transfer_train(d,cc,None,y,tr,te)
        for label in ('fijado','seleccion'):
            key=IT if label=='fijado'else x.columns[jb]
            raw=x[key].to_numpy()
            use=tr&np.isfinite(raw)
            test=te&np.isfinite(raw)
            p=transfer_train(d,cc,raw,y,use,test)
            if label=='seleccion' and g[jb]<=0:p=p0[test[te]]
            prev=transfer_train(d,cc,None,y,use,test)
            if key==IT:np.testing.assert_allclose(prev,p0)
            vals=np.c_[a,raw]
            outside=(vals[test]<vals[use].min(0))|(vals[test]>vals[use].max(0))
            ext=np.c_[np.ones(len(vals)),vals]
            H=ext[use]
            lev=np.sum((ext[test]@np.linalg.pinv(H,rcond=1.e-10))**2,axis=1)
            yield dict(origen='inicial'if training else'ampliacion',seleccion=label,medida=key,
                       entrenamiento=use.sum(),ganancia_interna=g[x.columns.get_loc(key)],falta_medida=te.sum()-test.sum(),
                       extrapolan=outside.any(1).sum(),fuera_braak=outside[:,cc.index('braak')].sum(),fuera_cerad=outside[:,cc.index('cerad')].sum(),
                       apalancamiento_mediano=np.median(lev),apalancamiento_maximo=lev.max(),
                       alto_entrenamiento=int((d.loc[use,'adnc']>=2).sum()),alto_prueba=int((d.loc[test,'adnc']>=2).sum()),
                       **summarize(y[test]-prev,y[test]-p))
def focus():
    d,x,cc=dataset('positivos')
    for key,extra in [('principal',[]),('otras',COP),('tejido',['pmi','ph','rin']),('visitas',['visitas','anos_visitas']),
              ('demencia',['demencia']),('todo',COP+['pmi','ph','rin','visitas','anos_visitas','demencia']),
              ('sin_lesiones',[]),('solo_inicial',[]),('solo_ampliacion',[]),('derecha',[]),('izquierda',[])]:
        k=cc+extra
        if key=='sin_lesiones':k=DEM+['derecho','cortical']
        t=d.dropna(subset=k)
        if key=='solo_inicial':t=t.loc[t.estudio]
        elif key=='solo_ampliacion':t=t.loc[~t.estudio]
        elif key in ('derecha','izquierda'):t=t.loc[t.derecho.eq(int(key=='derecha'))]
        y=t.memoria.to_numpy(float)
        v=t.inferior.to_numpy(float)
        a=t[k].to_numpy(float)
        h=regressors(a)
        r=pcorr(v,y,h)
        b,w=press(a,v[:,None],y)
        own=hc3(v,y,a,rank_x=False);own.pop('n')
        yield dict(modelo=key,r_parcial=r,**summarize(b,w[:,0]),**own)
def app(root):
    records=[];procedures=[]
    for name in ('positivos','completa','lineal','sin_corteza'):
        for domain in Y:
            print(name,domain,flush=True)
            data,step=analyse(name,domain)
            records+=data;procedures.append(step)
    table=pd.DataFrame(records)
    table['holm_panel']=table.groupby(['analisis','resultado']).p.transform(lambda q:p_adjust(q,m=len(q)))
    table['holm_dominios']=table.groupby('analisis').p.transform(lambda q:p_adjust(q,m=len(q)))
    table['holm_todo']=p_adjust(table.p,m=len(table))
    perm=pd.DataFrame(permutation())
    tr=pd.DataFrame(transport())
    sens=pd.DataFrame(focus())
    for name,t in [('regiones',table),('interna',procedures),('permutaciones',perm),('transferencia',tr),('itg',sens)]:
        emit(root/'res','sea_atlas_'+name,t)
    g=table[(table.analisis=='positivos')&(table.resultado=='memoria')]
    print(g.nsmallest(6,'puesto')[['region','puesto','n','fraccion','mejoran','r_parcial','p','holm_panel','veces_primera']].round(5).to_string(index=False))
    print(perm[perm.region.eq(IT)].round(5).to_string(index=False))
    print(tr[['origen','medida','n','seleccion','extrapolan','fraccion']].round(5).to_string(index=False))
if __name__=='__main__':app(Path(sys.argv[1]))
