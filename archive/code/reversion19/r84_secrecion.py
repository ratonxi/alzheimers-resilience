"""Comparar secreción, actividad y control de identidad en las dos colecciones.
No exportar observaciones de núcleos o datos a nivel de persona.
"""
from r84_trio import *
from dataclasses import dataclass
FIVE='SCG2 SST FOS NPTX2 RUNX2'.split()
FULL=FIVE+'FOSB EGR1 JUNB PVALB GAD1 GAD2 SLC17A7'.split()
def extended(root,study,cl,demo=None):
    d=source(root,study,cl)
    if study=='sea':
        f=dfres(root,'sea_ventanas_'+cl)
        if demo is None:demo=clin().sort_values('Donor ID').reset_index(drop=True)
        require(len(demo)==84,'Correspondencia Seattle')
        d['PMI']=demo.pmi.to_numpy()[d.pid.to_numpy()]
        require((demo['Overall AD neuropathological Change'].astype(str).to_numpy()[d.pid.to_numpy()]==d.ad.astype(str).to_numpy()).all(),'Patología')
    else:
        f=dfres(root,'pfc_seleccion_atac')
        r=load_private(root,'pfc_arn').set_index('fila').loc[d.fila]
        require(np.array_equal(d.pid,r.pid) and np.array_equal(d.VGF,r.VGF),'Enlace control de doblete')
        d['dbl']=r.doble.to_numpy()
        d['glote']=pd.factorize(pd.MultiIndex.from_frame(d[['pid','batch']]))[0]
        require(d.groupby('pid').batch.nunique().max()==1,'Lote prefrontal')
    require(np.isfinite(d[['PMI','dbl','mt']].to_numpy(float)).all(),'Calidad no medida')
    d['dbajo']=d.dbl<=d.groupby('pid').dbl.transform('median')
    d['inhibidor']=d.SLC17A7.eq(0)&(d.GAD1.gt(0)|d.GAD2.gt(0))
    d['pmi_largo']=d.PMI.gt(d.groupby('pid').PMI.first().median())
    ctrl=f.loc[f.control,'columna'].to_list()
    require(len(ctrl)==50 and f.loc[f.control,'objetivo'].sum()==0,'Controles')
    d['ctrl']=d[ctrl].gt(0).mean(axis=1)
    d['pico']=d.objetivo.gt(0).astype(float)
    require(set(FULL).issubset(d.columns),'Panel incompleto')
    return d,ctrl
def leave_pieces(data,pid):
    pid=np.asarray(pid)
    require(np.all(np.diff(pid)>=0),'Orden')
    ids,ind=np.unique(pid,return_index=True)
    by=np.stack([m.T@m for m in np.split(data,ind[1:])])
    full=by.sum(axis=0)
    np.testing.assert_allclose(full,data.T@data,rtol=1.e-9,atol=2.e-8)
    return ids,np.concatenate([full[None,:,:],full[None,:,:]-by]),by
def solve(z,k,extra=0):
    a=z[:,:k,:k]
    b=z[:,:k,k:]
    scales=np.sqrt(np.clip(np.diagonal(a,axis1=1,axis2=2),1.e-22,None))
    standardized=a/scales[:,:,None]/scales[:,None,:]
    lo=np.linalg.eigvalsh(standardized)[:,0]
    ok=lo>1.e-10
    x=np.full((len(a),k,b.shape[2]),np.nan)
    if ok.any():x[ok]=np.linalg.solve(a[ok],b[ok])
    return x
def jack(xx,minimum=3):
    xx=np.asarray(xx,float)
    n=len(xx)-1
    if n<minimum or not np.isfinite(xx).all():return {}
    b=xx[0];leave=xx[1:]
    pp=n*b-(n-1)*leave
    se=pp.std(ddof=1)/np.sqrt(n)
    if se<1.e-12:return {}
    tcrit=stats.t.ppf(.975,n-1)
    return dict(b=b,li=b-tcrit*se,ls=b+tcrit*se,err=se,min_sin_una=leave.min(),max_sin_una=leave.max(),
       pseudo=pp.mean(),p=2*stats.t.sf(abs(pp.mean()/se),n-1))
def cluster(x,d,by='grupo'):
    # Se eliminan exactamente los efectos de grupo en todas las columnas.
    g=pd.factorize(d[by])[0]
    r,n=demean(x,g)
    require(n>0 and (g>=0).all()and d.groupby(by,observed=True).pid.nunique().max()==1,'Centrado')
    return r
def formulas(d,genes,by='grupo',extras=False,ctl=(),active=False):
    require(len(genes)==len(set(genes)),'Marcadores repetidos')
    used=genes+([]if 'VGF'in genes else ['VGF'])
    m=d[used].to_numpy(float)
    z=np.column_stack([d.u.to_numpy(float)-m.sum(1),d.g.to_numpy(float)-(m>0).sum(1),d.f.to_numpy(float),d.picos.to_numpy(float)])
    require(np.isfinite(z).all()and (z>0).all(),'Profundidad')
    x=np.log10(z)
    if extras:x=np.column_stack([x,d.dbl,d.mt])
    x=np.column_stack([m[:,:len(genes)]>0,x]).astype(float)
    y=np.column_stack([d.VGF.gt(0),d.pico,d.ctrl,d.pico-d.ctrl]).astype(float)
    if len(ctl):y=np.column_stack([y,d[list(ctl)].gt(0).to_numpy(float)])
    data=cluster(np.column_stack([x,y]),d,by)
    if active:
        # Igual que el panel de 152, variación en el ARN de alguno de los dos.
        mask=(np.abs(data[:,[0,x.shape[1]]])>1.e-10).any(axis=1)
    else:mask=np.ones(len(d),bool)
    return data,mask,x.shape[1],y
def influence(d,genes,by='grupo',extras=False,ctl=(),active=False):
    if len(d)<10 or d.pid.nunique()<4:return []
    data,sel,k,y=formulas(d,genes,by,extras,ctl,active)
    pid=d.pid.to_numpy()[sel]
    if len(np.unique(pid))<4:return []
    ids,z,raw=leave_pieces(data[sel],pid)
    fit=solve(z,k)*100.
    # Cuando Y=VGF y el predictor es VGF esta fila no se interpreta ni publica.
    np.testing.assert_allclose(fit[:,:,1]-fit[:,:,2],fit[:,:,3],rtol=1.e-9,atol=1.e-8,equal_nan=True)
    if len(ctl):np.testing.assert_allclose(fit[:,:,4:].mean(2),fit[:,:,2],rtol=1.e-9,atol=1.e-8,equal_nan=True)
    rows=[]
    for i,g in enumerate(genes):
        nx=(d[g].to_numpy()[sel]>0).sum()
        donors=(raw[:,i,i]>1.e-8).sum()
        for j,key in enumerate(['ARN','pico','control','diferencia']):
            if key=='ARN'and g=='VGF':continue
            k0=0 if j==0 else 1
            ny=int(y[sel,k0].sum())
            both=((d[g].to_numpy()[sel]>0)&(y[sel,k0]>0)).sum()
            ok=donors>=30 and min(nx,ny)>=50
            a=dict(gen=g,medida=key,nucleos=int(sel.sum()),personas=len(ids),informativas=donors,X=nx,Y=ny,ambos=both)
            q=jack(fit[:,i,j])
            a.update(suficiente=bool(ok and q),valido=bool(q))
            if q:a.update(q)
            if len(ctl) and j==1 and np.isfinite(fit[0,i]).all():
                v=fit[0,i,4:];b=fit[0,i,1]
                a.update(mayores_iguales=int((v>=b).sum()),menores_iguales=int((v<=b).sum()),min_control=v.min(),max_control=v.max())
            rows.append(a)
    return rows
