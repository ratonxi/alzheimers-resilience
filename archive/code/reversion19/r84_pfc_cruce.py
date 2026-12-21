"""RUNX2 frente a VGF entre muestras de corteza prefrontal. Control de otras subclases y comparación con SEA-AD."""
from r84_pfc_edad import *
import r84_seattle_cruce as sc
def matrix_for_type(t,genes,typ):
    a=t[t['sub'].eq(typ)]
    agg=a[['pid','U',*genes]].groupby('pid',sort=True).sum()
    agg['n']=a.groupby('pid').size()
    keep=agg[agg.n>=50]
    label=np.log2(keep[genes].div(keep.U,axis=0)*1.e6+.5)
    v=label[['RUNX2','VGF']].copy()
    tech=pd.DataFrame({'prof':np.log(keep.U/keep.n),'logn':np.log(keep.n)})
    return label,v,tech
def extra(root,raw):
    t=reference_genes(root)
    out={}
    checks=[]
    for cl,typ in zip(sc.SUB,INN,strict=True):
        require(cl.upper()==typ[4:],'Subclase')
        data=raw[typ][0]
        u=raw[typ][1].copy()
        counts=[]
        for tag in ['RUNX2','VGF']:
            subset=t.loc[(t.tipo==cl)&(t.objetivo==tag),'gen']
            require(len(subset)==subset.nunique()==100,'Panel previo')
            genes=[g for g in subset if g in data]
            counts.append(len(genes))
            if genes:u[tag]-=data[genes].mean(axis=1)
            checks.append(dict(tipo=typ,gen=tag,pedidos=len(subset),presentes=len(genes),muestras=len(data),omitidos=','.join(sorted(set(subset)-set(genes)))))
        if min(counts)>=80:out[typ]=u
    return out,checks
def compare_pv(y,common,order,seed):
    # Comparar dos correlaciones parciales en el mismo conjunto de personas usando los pesos del lector de Seattle.
    n=len(common)
    h=sc.regressors(common)
    weights=np.r_[np.ones((1,n),int),np.ones((n,n),int)-np.eye(n,dtype=int),np.random.default_rng(seed).multinomial(n,np.full(n,1./n),size=9999)]
    size=len(order)
    select=[]
    values=[]
    packed=np.column_stack([h,y])
    size0=h.shape[1]
    for i in range(0,len(weights),100):
        w=weights[i:i+100].astype(float)
        v=w@(packed[:,:,None]*packed[:,None,:]).reshape(n,-1)
        v=v.reshape(len(w),packed.shape[1],-1)
        zz=v[:,:size0,:size0]
        zy=v[:,:size0,size0:]
        inv=np.linalg.pinv(zz,hermitian=True,rcond=1.e-10)
        num=v[:,size0:,size0:]-np.swapaxes(zy,1,2)@(inv@zy)
        de=np.diagonal(num,axis1=-2,axis2=-1)
        den=np.sqrt(np.clip(de,0,None))
        prod=den[:,:size,None]*den[:,None,size:]
        value=np.divide(num[:,:size,size:],prod,out=np.full_like(prod,np.nan),where=prod>1.e-12)
        values.append(np.clip(value,-1,1))
    v=np.concatenate(values)
    for k in (0,1,n,n+1,n+50,n+129,weights.shape[0]-1):
        m=sc.subject_weights(y,weights[k],common)
        np.testing.assert_allclose(v[k],m[:,:size].T@m[:,size:],rtol=1.e-7,atol=2.e-8)
    a=order.index(INN[1]);b=order.index(INN[3])
    delta=v[:,a,a]-v[:,b,b]
    if len(order)==4:
        np.testing.assert_allclose(sc.contrast(v)[:,-1],delta,rtol=1.e-9,atol=1.e-10)
    val=delta[0];loo=delta[1:n+1];boot=delta[n+1:]
    ps=n*val-(n-1)*loo
    se=ps.std(ddof=1)/np.sqrt(n)
    ci=np.nanquantile(boot,[.025,.975])
    return dict(n=n,pvalb=v[0,a,a],vip=v[0,b,b],diferencia=val,li=ci[0],ls=ci[1],validas=np.isfinite(boot).sum(),
          min_sin_una=np.min(loo),max_sin_una=np.max(loo),p=2*stats.t.sf(abs(ps.mean()/se),n-1)if se>1.e-13 else np.nan,
          media_pseudo=ps.mean(),se_jack=se)
def run_cross(root):
    d=demographics(root);rna=load_private(root,'pfc_arn')
    genes=['RUNX2','VGF']+sorted(set(reference_genes(root).gen).intersection(rna.columns)-{'RUNX2','VGF'})
    raw={typ:matrix_for_type(rna,genes,typ)for typ in INN}
    adjusted,summary=extra(root,raw)
    emit(root/'res','pfc_referencias',summary)
    crosses=[];diff=[];adjust=[]
    for name,p in [('original',{s:raw[s][1]for s in INN}),('referencias',adjusted)]:
        for sample,order in [('dos',[INN[1],INN[3]]),('cuatro',INN)]:
            if not all(s in p for s in order):continue
            u=d[[all(i in p[s].index for s in order)for i in d.index]]
            groups=[('todas',np.ones(len(u),bool)),('desde_65',u.Age.ge(65)),('antes_65',u.Age.lt(65)),
                         ('HBCC',u.cohort.eq('HBCC')),('NABEC',u.cohort.eq('NABEC'))]
            for group,where in groups:
                v=u.loc[where]
                if len(v)<30:continue
                common=np.column_stack([v.Age,study_design(v)])
                quality=np.stack([raw[s][2].loc[v.index].to_numpy()for s in order])
                h=np.column_stack([common,quality.mean(0)])
                data=np.column_stack([p[s].loc[v.index].to_numpy()[:,j]for j in range(2)for s in order])
                base=dict(escala=name,soporte=sample,grupo=group)
                diff.append(dict(**base,**compare_pv(data,h,order,84641)))
                for a,c1 in enumerate(order):
                    for b,c2 in enumerate(order):
                        r=regress(data[:,a],data[:,len(order)+b],h)
                        if r is not None:crosses.append(dict(**base,runx2=c1,vgf=c2,**fields(r,0)))
                    x=p[c1].loc[v.index].to_numpy()
                    other=np.mean([p[k].loc[v.index].to_numpy()for k in order if k!=c1],axis=0)
                    local=np.column_stack([common,quality[a]])
                    for tag,z in [('propia',local),('otros',np.c_[local,other])]:
                        r=regress(x[:,0],x[:,1],z)
                        if r is not None:adjust.append(dict(**base,tipo=c1,control=tag,**fields(r,0)))
                print(name,sample,group,len(v),flush=True)
    for key,records in [('cruces',crosses),('pvalb_vip',diff),('compartida',adjust)]:
        t=revise(records,['escala','grupo','soporte']if key!='pvalb_vip'else['grupo'])
        t['holm_total']=holm(t.p.fillna(1.))
        emit(root/'res','pfc_'+key,t)
        if key=='pvalb_vip':print(t.loc[t.grupo.eq('todas')].round(5).to_string(index=False),flush=True)
def unit_cross():
    rng=np.random.default_rng(864)
    h=rng.normal(size=(38,6))
    v=rng.normal(size=(38,8))
    w=compare_pv(v,h,INN,888)
    a=v[:,[1,3,5,7]]
    q=compare_pv(a,h,[INN[1],INN[3]],888)
    for key in w:np.testing.assert_allclose(w[key],q[key],rtol=1e-8,atol=1e-9)
    print('Dos y cuatro clases dan el mismo resultado con soporte y ajuste constantes',flush=True)
if __name__=='__main__':
    unit_cross()
    if len(sys.argv)>1:run_cross(Path(sys.argv[1]))
