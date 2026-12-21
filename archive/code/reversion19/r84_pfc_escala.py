"""Control de escala por el error convencional y el R2 publicados. Solo se guardan agregados."""
from r84_pfc_censura import *
def invariant(arr,se,r2,df=342):
    a=arr-arr.mean(axis=0)
    return (a*a).sum(axis=0)*(1.-r2)/(df*se**2)
def splitmat(y,ax):
    return [dict(parte=k,minimo=np.min(y[i]),mediana=np.median(y[i]),maximo=np.max(y[i]),cv=np.std(y[i])/np.mean(y[i]),
                 error_maximo=np.max(abs(y[i]/ax-1.)))for k,i in [('todos',slice(None)),('primeros',slice(0,27)),('resto',slice(27,None))]]
def prep(root):
    d,t,ref,names,targets,subset,raw=dataset_pfc(root,'rna')
    names=sorted(names)
    assert len(names)==53 and len(ref)==53
    u,arr=aggregate(d,t,subset[names],raw[names],'rna','InN')
    v,diff=edades(root,d)
    arr['media_guardada']=arr['suma_guardada']/u.n.to_numpy()[:,None]
    p=t.groupby('pid').batch
    assert p.nunique().max()==1
    lot=p.first().loc[u.index].astype(str)
    assert lot.nunique()==10
    u['lote']=lot
    u['edad_obj']=v.loc[u.index].to_numpy()
    return u,arr,ref.loc[names],names
def design(u,tag=''):
    q=pd.get_dummies(u.lote,drop_first=True,dtype=float).to_numpy()
    bank=study_design(u)
    sexpmi=bank[:,:2]
    coh=study_design(u,'cohorte')[:,2:]
    yield 'banco','',bank
    yield 'lote','',np.c_[sexpmi,q]
    yield 'cohorte_lote','',np.c_[sexpmi,coh,q]
    yield 'banco_lote','',np.c_[bank,q]
    for order in permutations(sorted(u.BrainBank.unique())):
        v=study_design(u,'ordinal',order)[:,-1:]
        yield 'ordinal_lote',','.join(order),np.c_[sexpmi,v,q]
        yield 'ordinal_cohorte_lote',','.join(order),np.c_[sexpmi,v,coh,q]
def main(root):
    unit_age()
    u,arr,ref,names=prep(root)
    observed=ref.slope.to_numpy()
    err=ref.standard_error.to_numpy()
    r2=ref.r_squared.to_numpy()
    y=arr['cpm']
    inv=invariant(y,err,r2)
    print('Muestras y celdas',len(u),len(np.unique(u.lote)),pd.crosstab(u.lote,u.BrainBank).gt(0).sum(axis=1).to_list(),flush=True)
    robust=[];pair=[]
    for typ,values in arr.items():
        iw=invariant(values,err,r2)
        robust.extend(dict(escala=typ,**line)for line in splitmat(iw,np.median(iw[:27])))
    loc=pd.DataFrame(robust)
    emit(root/'res','pfc_escala_invariante',loc)
    print(loc[loc.parte=='todos'].sort_values('cv').head(4).to_string(index=False),flush=True)
    for name in ['Age','edad_obj']:
        x=u[name].to_numpy(float)
        for tag,order,adj in design(u):
            r=regress(x,y,adj)
            if r is None:raise ValueError((name,tag,order))
            xx=np.sum((x-x.mean())**2)*r['proporcion_x']
            pred=invariant(y,r['se'],r['r2'],r['df'])
            np.testing.assert_allclose(pred,xx,rtol=1.e-10)
            dev=np.abs(r['beta']-observed)
            st=np.abs(r['se']-err)
            dx=np.abs(r['r2']-r2)
            matches=(dev<1.e-6)&(st<1.e-6)&(dx<1.e-6)
            for k,sub in [('todos',slice(None)),('primeros',slice(0,27)),('resto',slice(27,None))]:
                pair.append(dict(edad=name,modelo=tag,orden=order,parte=k,n=r['n'],rango=r['n']-r['df'],df=r['df'],
                      ss_edad=xx,ss_implicada=np.median(inv[sub]),error_edad=np.max(abs(inv[sub]/xx-1)),rasgos=len(observed[sub]),
                      iguales=matches[sub].sum(),mismo_signo=np.sum(observed[sub]*r['beta'][sub]>0),max_beta=dev[sub].max(),max_se=st[sub].max(),
                      max_r2=dx[sub].max(),mae_se=np.mean(st[sub]),mae_r2=dx[sub].mean(),
                      rmse_tipico=np.mean((dev[sub]/err[sub])**2)**.5,mediana_tipica=np.median(dev[sub]/err[sub])))
    b=pd.DataFrame(pair)
    emit(root/'res','pfc_escala_lote',b)
    c=b[b.parte=='todos'].copy()
    print(c.groupby(['modelo','rango']).size().to_string(),flush=True)
    print(c.sort_values(['rmse_tipico','mae_r2'])[['edad','modelo','orden','rango','ss_edad','error_edad','iguales','max_beta','max_se','max_r2','rmse_tipico']].head(6).to_string(index=False),flush=True)
    d=c.loc[c.error_edad.idxmin()]
    print('Equivalencia en X',d.edad,d.modelo,d.orden,d.rango,d.error_edad,flush=True)
if __name__=='__main__':main(Path(sys.argv[1]))
