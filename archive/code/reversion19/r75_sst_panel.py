"""Especificidad y pérdida artificial de lecturas. Requiere r75_sst_medir.py."""
from r75_sst_medir import *
def panel(a,out):
    d=a
    genes=[c[2:] for c in d.columns if c.startswith('s_')]
    need(len(genes)==30 and set(PRED).issubset(genes),'Panel')
    X,_=outputset(d)
    Y=(d[['s_'+g for g in genes]].to_numpy()>0).astype(float)
    v,m,_=by_person(d,X,Y)
    j=genes.index('VGF')
    ref=cat(out,'sst_principal')
    others=[k for k,g in enumerate(genes)if g not in PRED]
    rows=[];controls=[]
    for group,k in subsets(m):
        vv=v[k]
        base=ref[(ref.estrato==group)&(ref.intervalo=='VGF')&(ref.predictor=='VGF')]
        np.testing.assert_allclose(vv[:,1,j].mean(),base.media.iat[0],rtol=0.,atol=1.e-9)
        for i,pred in enumerate(PRED):
            metrics=contrast(vv[:,i])
            for gi,g in enumerate(genes):
                rows.append(dict(estrato=group,predictor=pred,intervalo=g,**metrics[gi],tasa_general=Y[:,gi].mean(),
                      rango_descendente=int((vv[:,i].mean(0)>vv[:,i,gi].mean()+1.e-12).sum()+1)))
            near=sorted(others,key=lambda x:abs(Y[:,x].mean()-Y[:,j].mean()))[:5]
            alt=np.column_stack([vv[:,i,j]-vv[:,i,h].mean(1)for h in (others,near)])
            for names,res in zip((others,near),contrast(alt)):
                controls.append(dict(estrato=group,predictor=pred,referencia=len(names),control=','.join(genes[z] for z in names),**res))
    emit(out,'panel',rows)
    emit(out,'especificidad',controls)
    print(sorted([(r['intervalo'],round(float(r['media']),2))for r in rows if r['predictor']=='VGF'and r['estrato']=='todos'],key=lambda x:-x[1])[:9],flush=True)
def variation(a,out):
    base=get_q(a)
    X,Y=outputset(a,regions=PRIMARY,base=base)
    v,m,_=by_person(a,X,Y)
    pred=a[['u_SST','u_VGF']].to_numpy(int)
    rng=np.random.default_rng(216827)
    res=[];nd=[]
    # Solo se retienen recuentos de los dos marcadores. Las covariables ya los excluyen.
    # No se repiten los filtros de calidad después de la pérdida artificial.
    for rate in (.75,.50,.25):
        raw=[]
        for i in range(150):
            thin=rng.binomial(pred,rate)
            z=(thin>0).astype(float)
            x=design(a,z,base,'lineal')
            q,g,_=by_person(a,x,Y)
            old=m.set_index('person').index.get_indexer(g.person)
            need((old>=0).all(),'Cambio de criterios')
            init=v[old]
            for group,mask in subsets(g):
                if mask.sum()<2:continue
                for jj,p in enumerate(PRED):
                    for kk,u in enumerate(PRIMARY):
                        raw.append(dict(estrato=group,predictor=p,intervalo=u,
                             personas=int(mask.sum()),media=q[mask,jj,kk].mean(),inicial=init[mask,jj,kk].mean(),
                             diferencia=(q[mask,jj,kk]-init[mask,jj,kk]).mean()))
            nd.append(dict(tasa=rate,restan_sst=z[:,0].sum(),restan_vgf=z[:,1].sum(),ninguno=(z.sum(1)==0).sum()))
        rows=pd.DataFrame(raw)
        for (group,p,u),w in rows.groupby(['estrato','predictor','intervalo']):
            lo,hi=np.quantile(w.media,[.025,.975])
            res.append(dict(retencion=rate,estrato=group,predictor=p,intervalo=u,repeticiones=len(w),
                  personas=w.personas.mean(),personas_min=w.personas.min(),personas_max=w.personas.max(),
                  media=w.media.mean(),p025=lo,p975=hi,antes_mismas=w.inicial.mean(),cambio=w.diferencia.mean(),positiva=(w.media>0).sum()))
        print('Retención',rate,flush=True)
    emit(out,'submuestreo',res)
    rates=pd.DataFrame(nd).groupby('tasa',as_index=False).mean()
    emit(out,'retencion',rates)
def narrow(d,out):
    # La parte de 16.076 bases que queda fuera de las 12.466 es un control de localización, decidido después de ver la asociación.
    need((d.r_VGF>=d.s_VGF).all(),'VGF')
    d=d.copy()
    d['margen_VGF']=d.r_VGF.gt(d.s_VGF)
    d['solo_margen']=d.margen_VGF&~d.VGF
    d['solo_VGF']=~d.margen_VGF&d.VGF
    d['con_margen']=d.margen_VGF&d.VGF
    regions=['VGF','margen_VGF','solo_margen','solo_VGF','con_margen']
    x,y=outputset(d,regions=regions)
    v,m,_=by_person(d,x,y)
    v=np.concatenate([v,v[:,:,0:1]-v[:,:,1:2]],2)
    res=[]
    for group,k in subsets(m):
        for j,g in enumerate(PRED):
            for label,row in zip([*regions,'dentro_menos_margen'],contrast(v[k,j])):
                res.append(dict(estrato=group,predictor=g,intervalo=label,**row))
    emit(out,'margen_VGF',res)
def run(source,out):
    a,_=read_join(source)
    panel(a,out)
    narrow(a,out)
    variation(a,out)
if __name__=='__main__':run(*map(Path,sys.argv[1:3]))
