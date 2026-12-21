"""Sensibilidad por igualación de moléculas de ARN entre núcleos, para la pareja de ARN y ATAC."""
from r84_regiones import *
from scipy.special import gammaln
import r84_sea_igualada as s4
def rare(n,x,k):
    n=n.astype(np.int64)
    x=x.astype(np.int64)
    assert np.all((x>=0)&(x<=n)&(n>=k))and k>0
    f=1.-s4.missing(n,x,k)
    sel=np.flatnonzero(x>0)[:151]
    np.testing.assert_allclose(f[sel],stats.hypergeom.sf(0,n[sel],x[sel],k),atol=2.e-10)
    return f
G3=['RUNX2','VGF','SCG2']
def common_table(d,st,depth):
    if st=='pfc':
        d=d.copy();d['r']='PFC'
    k=int(depth)if depth!='minimo'else int(d.u.min())
    a=d[d.u.ge(k)].copy()
    if not len(a):return None
    p=gids(a,['r','pid'])
    idx=np.unique(p,return_index=True)[1]
    sub=a.iloc[idx]
    t=pd.DataFrame(dict(pid=sub.pid.to_numpy(),zona=sub.r.astype(str).to_numpy(),n=np.bincount(p)))
    assert not t.duplicated(['pid','zona']).any()
    u=a.u.to_numpy(float)
    assert np.all(u==np.rint(u)) and np.min(u)>=k
    t['pico']=mean(a.pico.to_numpy(float),p)
    t['media50']=mean(a.ctrl.to_numpy(float),p)
    t['pico_media50']=t.pico-t.media50
    for g in G3:
        counts=a[g].to_numpy(float)
        assert np.all(counts==np.rint(counts))
        for name,val in [('observada',counts>0),('equilibrada',rare(u,counts,k)),('cada10k',counts*10000./u)]:
            t[name+'_'+g]=mean(val.astype(float),p)
    t['log_n']=np.log(t.n);t['log_u']=np.log(mean(u,p));t['log_f']=np.log(mean(a.f.to_numpy(float),p))
    t['PMI']=mean(a.PMI.to_numpy(float),p)
    if st=='sea':
        t['alto']=mean(a.alto.to_numpy(float),p)
        t['ensayo']=sub.assay.to_numpy()
        assert t.ensayo.nunique()==1
    else:
        t['edad']=mean(a.Age.to_numpy(float),p)
        t['banco']=sub.BrainBank.astype(str).to_numpy()
    return t,k
def covars(t,st):
    if st=='pfc':
        b=np.column_stack([t[['log_n','log_f','edad','PMI']].to_numpy(float),pd.get_dummies(t.banco,drop_first=True,dtype=float)])
    else:b=t[['log_n','log_f','alto']].to_numpy(float)
    u=t[['log_u']].to_numpy(float)
    return [('sin',np.empty((len(t),0))),('profundidad',u),('otros',b),('todos',np.column_stack([u,b]))]
def entries(t,focus):
    for name in ['observada','equilibrada','cada10k']:
        if name=='cada10k'and not focus:continue
        x=t[[name+'_'+g for g in G3]].to_numpy(float)
        y=t[Y[:-1]+[name+'_VGF']].to_numpy(float)
        yield name,x,y
def individuals(d,tags,idx):
    rows=[]
    for reg,t in d.groupby('zona',sort=True):
        if len(t)<15:continue
        meta=dict(**tags,region=reg,n=len(t),nucleos=t.n.sum())
        for model,h in covars(t,tags['estudio']):
            for unit,x,y in entries(t,True):
                for method in ['natural','rangos']:
                    a=rankdata(x,axis=0) if method=='rangos'else x
                    b=rankdata(y,axis=0) if method=='rangos'else y
                    for i,g in enumerate(G3):
                        res=regress(a[:,i],b,h)
                        if res is None:continue
                        for j,var in enumerate(Y):
                            if var=='ARN_VGF'and g=='VGF':continue
                            f=fields(res,j)
                            if not np.isfinite(f['p']):continue
                            # Validación numérica de las estimaciones previas.
                            if g=='RUNX2' and var=='pico' and unit=='observada'and tags['profundidad']=='minimo'and model in ('sin','todos'):
                                key=(tags['estudio'],tags['tipo'],tags['minimo'],reg,method,'simple' if model=='sin'else'calidad')
                                old=idx[key]
                                np.testing.assert_allclose([old.parcial,old.p],[f['parcial'],f['p']],atol=1.e-9)
                            rows.append({**meta,'modelo':model,'unidad':unit,'metodo':method,'predictor':g,'Y':var,**f})
    return rows
def combination(d,tags):
    rows=[];support=[]
    for name,q in [('todo',d),('sin_AnG',d[d.zona.ne('AnG')])]:
        t,base=denom(q,name);support.append({**base,**tags})
        n=base['personas']
        if n<12:continue
        idx=t.pid.to_numpy()
        region=pd.get_dummies(t.zona,dtype=float).to_numpy(float)
        for model,h in covars(t,'sea'):
            z=np.column_stack([region,h])
            for unit,x,y in entries(t,True):
                masks=[np.ones(len(t),bool)]+[idx!=k for k in np.unique(idx)]
                arr=np.stack([decompose(x[m],y[m],z[m],idx[m])[0] for m in masks])
                b=jack(arr[:,:,1],n,n-1)
                for j,gen in enumerate(G3):
                    for i,lev in enumerate(['global','entre','dentro','cruzada','efectos_fijos']):
                        for k,yy in enumerate(Y):
                            if yy=='ARN_VGF'and gen=='VGF':continue
                            v=b[:,i,j,k]
                            if not np.isfinite(v).all():continue
                            rr=arr[:,i,0,j,k]
                            rows.append(dict(**base,**tags,modelo=model,unidad=unit,nivel=lev,predictor=gen,Y=yy,r=rr[0],r_min=rr[1:].min(),r_max=rr[1:].max(),b=v[0],se=v[1],p=v[2],li=v[3],ls=v[4],b_min=v[5],b_max=v[6]))
    return rows,support
def main(root):
    ref=dfres(root,'geo_ajustes')
    idx={(a.estudio,a.tipo,a.minimo,a.region,a.metodo,a.modelo):a for a in ref[ref.Y.eq('pico')&ref.unidad.eq('det')].itertuples()}
    tests=[];data=[];pairs=[];support=[]
    for st in ['sea','pfc']:
        for cl in CLASSES:
            d,ctrl=loadstudy(root,st,cl)
            print(st,cl,len(d),d.u.min(),d.u.median(),d.u.max(),flush=True)
            for depth in ['minimo','1000','2000','4000']:
                out=common_table(d,st,depth)
                if out is None:continue
                t,k=out
                for m in [50,30]:
                    a=t[t.n.ge(m)].copy()
                    tags=dict(estudio=st,tipo=cl,minimo=m,profundidad=depth,umi=k)
                    for name,q in a.groupby('zona'):
                        data.append(dict(**tags,region=name,n=len(q),nucleos=q.n.sum(),media_umi=np.exp(q.log_u).mean(),det_runx=q.observada_RUNX2.mean(),
                             det_runx_eq=q.equilibrada_RUNX2.mean(),det_vgf=q.observada_VGF.mean(),det_vgf_eq=q.equilibrada_VGF.mean()))
                    tests.extend(individuals(a,tags,idx))
                    if st=='sea':
                        rows,report=combination(a,tags)
                        pairs.extend(rows);support.extend(report)
    for name,rows in [('soporte',data),('region',tests),('conjunto',pairs),('personas',support)]:
        results=pd.DataFrame(rows)
        if 'p'in results:
            results['holm_total']=holm(results.p.fillna(1.))
        emit(root/'res','prof_atac_'+name,results)
if __name__=='__main__':main(Path(sys.argv[1]))
