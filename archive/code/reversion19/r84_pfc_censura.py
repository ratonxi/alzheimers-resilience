"""Sensibilidad al campo de edad y exclusión de la cola sin exponer registros personales."""
from r84_pfc_edad import *
def edades(root,d):
    zz=load_private(root,'pfc_ejes_rna')
    with h5py.File(root/RNA,'r')as f:
        age=np.asarray(getcol(f,'Age'),float)
    require(len(zz)==len(age)==1501089 and np.isfinite(age).all(),'Eje de edad')
    obs=pd.Series(age).groupby(zz.pid.to_numpy())
    require(obs.nunique().max()==1 and len(obs)==357,'Una edad por muestra')
    v=obs.first().loc[d.index]
    dif=~np.isclose(v,d.Age,rtol=1.e-6,atol=1.e-5)
    require(dif.sum()==16 and v[dif].nunique()==1 and d.loc[dif,'Age'].ge(90).all()and v[dif].lt(90).all(),'Censura en la cola')
    n=zz.pid.isin(d.index[dif]).sum()
    row=dict(muestras=len(d),cambios=dif.sum(),nucleos=n,edad_agrupada=v[dif].iloc[0],afectadas_desde90=d.loc[dif,'Age'].ge(90).sum(),
          valores_excel=d.loc[dif,'Age'].nunique(),valores_objeto=v[dif].nunique(),menor_cambio=np.min(abs(d.Age[dif]-v[dif])),
          mayor_cambio=np.max(abs(d.Age[dif]-v[dif])),r=np.corrcoef(d.Age,v)[0,1])
    for k in (18,30,65,90):row['cambio_desde_'+str(k)]=(v.ge(k)!=d.Age.ge(k)).sum()
    emit(root/'res','pfc_dos_edades',[row])
    return v,dif
def run(root,mode):
    d,t,ref,names,targets,subset,raw=dataset_pfc(root,mode)
    out=root/'res'
    v,dif=edades(root,d)
    rows=[];pair=[]
    for typ in ['InN',*INN]:
        u,arr=aggregate(d,t,subset,raw,mode,typ)
        mix=typ=='InN'
        cols=subset.columns.get_indexer(targets)
        require(len(cols)>0 and min(cols)>=0,'Nombres')
        cens=u.copy()
        cens['Age']=v.loc[u.index].to_numpy()
        if mix and mode=='rna':
            summary,detail=compare(cens,arr,ref,names,mode)
            emit(out,'pfc_s3_edad_objeto_resumen',summary)
            emit(out,'pfc_s3_edad_objeto_rasgos',detail)
        work=[('tabla',u),('objeto',cens),('excluidas',u.loc[~dif[u.index]])]
        for tag,h in work:
            for model in ['banco','profundidad']+(['composicion']if mix else[]):
                z=cov(h,model,mix)
                for scale in ['deteccion','log2cpm','cpm','suma']:
                    x=arr[scale][u.index.isin(h.index)][:,cols]
                    fit=regress(h.Age,x,z)
                    require(fit is not None,'Soporte')
                    base=dict(tipo=typ,escala=scale,modelo=model,edad=tag)
                    for j,k in enumerate(targets):rows.append(dict(**base,rasgo=k,**fields(fit,j)))
                    if mode=='rna':
                        f=regress(x[:,1],x[:,0],np.column_stack([h.Age,z]))
                        if f is not None:pair.append(dict(**base,**fields(f,0)))
    for kind,values in [('efecto',rows),('asociacion',pair)]:
        if not values:continue
        z=pd.DataFrame(values)
        keys=['tipo','escala','modelo']+(['rasgo']if kind=='efecto'else[])
        z['holm_total']=holm(z.p.fillna(1.))
        original=dfres(root,'pfc_edad_'+mode if kind=='efecto'else'pfc_asociacion')
        check=z[z.edad=='tabla'].merge(original[original.grupo=='todas'],on=keys,validate='1:1')
        require(len(check)==len(z)//3,'Tríadas')
        for k in ['beta','hc3','n','se','p']:np.testing.assert_allclose(check[k+'_x'],check[k+'_y'],rtol=2.e-10,atol=2.e-12)
        z=z.merge(z.loc[z.edad.eq('tabla'),keys+['beta','hc3']].rename(columns={'beta':'original','hc3':'error_original'}),on=keys,validate='m:1')
        z['cambio']=z.beta-z.original
        z['cambio_tipico']=z.cambio/z.error_original
        z['mismo_signo']=z.beta*z.original>0
        emit(out,'pfc_edad_alterna_'+kind+'_'+mode,z)
        print(mode,kind,z[(z.tipo=='InN')&z.escala.eq('log2cpm')&z.modelo.eq('banco')][keys+['edad','n','beta','p','cambio_tipico']].round(5).to_string(index=False),flush=True)
if __name__=='__main__':
    unit_age()
    for mode in sys.argv[2:]:run(Path(sys.argv[1]),mode)
