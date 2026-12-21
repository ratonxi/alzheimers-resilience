"""Comparar la asociación del mismo tipo con tipos cruzados en los mismos donantes."""
from r84_seattle_control import *
def subject_weights(y,w,k):
    # Residuar por QR ponderado para evitar invertir directamente matrices de información.
    z=w.astype(float)
    q=z[:,None]**.5
    b=regressors(k)
    x=b*q
    fit=np.linalg.lstsq(x,y*q,rcond=1.e-10)[0]
    return normalized(y*q-x@fit)
def many_stats(y,h,tally):
    # Todas las columnas comparten la misma proyección dentro de la remuestra.
    cov=np.column_stack([h,y])
    n,k=h.shape
    out=[]
    for i in range(0,len(tally),120):
        w=tally[i:i+120].astype(float)
        j=w.shape[0]
        u=(w@(cov[:,:,None]*cov[:,None,:]).reshape(n,-1)).reshape(j,cov.shape[1],-1)
        zz=u[:,:k,:k]
        zy=u[:,:k,k:]
        inv=np.linalg.pinv(zz,hermitian=True,rcond=1.e-10)
        num=u[:,k:,k:]-np.swapaxes(zy,1,2)@(inv@zy)
        de=np.diagonal(num,axis1=-2,axis2=-1)
        den=np.sqrt(np.clip(de,0,None))
        prod=den[:,:4,None]*den[:,None,4:]
        value=np.divide(num[:,:4,4:],prod,out=np.full_like(prod,np.nan),where=prod>1.e-12)
        out.append(np.clip(value,-1,1))
    return np.concatenate(out)
def contrast(c):
    diagonal=np.diagonal(c,axis1=1,axis2=2)
    others=(c.sum(2)-diagonal)/3.
    return np.column_stack([diagonal-others,diagonal[:,1]-diagonal[:,3]])
def joint(y,k,seed):
    h=regressors(k)
    n=len(y);rng=np.random.default_rng(seed)
    ts=np.r_[np.ones((1,n),int),np.ones((n,n),int)-np.eye(n,dtype=int),rng.multinomial(n,np.full(n,1./n),size=9999)]
    raw=many_stats(y,h,ts)
    for i in [0,1,n,n+1,n+50,n+129,ts.shape[0]-1]:
        t=subject_weights(y,ts[i],k)
        np.testing.assert_allclose(raw[i],t[:,:4].T@t[:,4:],rtol=1.e-7,atol=2.e-8)
    d=contrast(raw)
    for j,key in enumerate(SUB+['Pvalb_menos_Vip']):
        point=d[0,j];loo=d[1:n+1,j];rep=d[n+1:,j]
        pseudo=n*point-(n-1)*loo
        err=pseudo.std(ddof=1)/np.sqrt(n)
        pc=2*stats.t.sf(abs(pseudo.mean()/err),n-1) if err>1.e-13 else np.nan
        ci=np.nanquantile(rep,[.025,.975])
        yield dict(contraste=key,n=n,redibujos=np.isfinite(rep).sum(),estimacion=point,li=ci[0],ls=ci[1],
              sin_una_min=loo.min(),sin_una_max=loo.max(),aprox_jack=pseudo.mean(),se_jack=err,p=pc)
def coeff(y,k):
    q=np.asarray(k,float)
    valid=np.isfinite(q).all(1)
    if valid.sum()<20:return dict(n=valid.sum(),parcial=np.nan,p=np.nan)
    t=y[valid];h=regressors(q[valid])
    if len(t)-h.shape[1]-1<8:return dict(n=len(t),parcial=np.nan,p=np.nan)
    return dict(parcial=pcorr(t[:,0],t[:,1],h),**hc3(t[:,0],t[:,1],q[valid],rank_x=False))
def target_data(out,ann,directory,r):
    z=pd.read_csv(directory/'r84_sea_control_seleccion.tsv',sep='\t')
    z=z[z.region.eq(r)]
    result={name:{}for name in ['sin_restar','resta_100']}
    for cl in SUB:
        data=np.log2(out[cl]+.5)
        v=data[:,ann.index.get_indexer([R,V])]
        bg=[]
        for gene in (R,V):
            names=z.loc[(z.tipo==cl)&(z.objetivo==gene)&(z.posicion<=100),'gen']
            demand(len(names)==names.nunique()==100,'Control de genes')
            pos=ann.index.get_indexer(names)
            demand(min(pos)>=0,'Identidad del control')
            bg.append(data[:,pos].mean(1))
        result['sin_restar'][cl]=v
        result['resta_100'][cl]=v-np.stack(bg,1)
    return result
def run(root):
    crosses=[];contr=[];shared=[]
    for r,m,ids,adj,out,counts,exc,ann in panel(root):
        result=target_data(out,ann,root/'res',r)
        n=len(ids)
        mean=adj['media'][COV].to_numpy(float)
        for label,boxes in result.items():
            f=dict(region=r,metodo=m,genes=label)
            print('Conjunto',r,label,len(ids),flush=True)
            data=np.column_stack([boxes[c][:,j]for j in range(2)for c in SUB])
            if n>len(COV)+9:
                for a in joint(data,mean,184111):contr.append(dict(**f,**a))
            for j,c1 in enumerate(SUB):
                u=adj[c1][COV].to_numpy(float)
                for k,c2 in enumerate(SUB):
                    y=data[:,[j,k+4]]
                    z=adj[c2][QC].to_numpy(float)
                    for key,a in [('simple',np.empty((n,0))),('comun',mean),('propia',np.column_stack([u,z])if j!=k else u)]:
                        crosses.append(dict(**f,runx2=c1,vgf=c2,ajuste=key,**coeff(y,a)))
                t=boxes[c1]
                rest=np.mean([v for c,v in boxes.items()if c!=c1],axis=0)
                covariates={'base':u,'resto_R':np.c_[u,rest[:,0]],'resto_V':np.c_[u,rest[:,1]],'resto_RV':np.c_[u,rest]}
                if len(exc)==4:
                    ex=np.mean([a.to_numpy(float)for a in exc.values()],axis=0)
                    covariates['excitadoras']=np.c_[u,ex]
                    covariates['ambos']=np.c_[u,rest,ex]
                for typ,q in covariates.items():
                    shared.append(dict(**f,tipo=c1,ajuste=typ,**coeff(t,q)))
    a=pd.DataFrame(crosses);b=pd.DataFrame(contr);c=pd.DataFrame(shared)
    adjust(a,['genes','ajuste']);adjust(c,['genes','ajuste'])
    take=b.region.isin(['MTG','DFC'])
    demand(take.sum()==20 and np.isfinite(b.loc[take,'p']).all(),'Familia')
    b.loc[take,'holm10']=b.loc[take].groupby('genes').p.transform(lambda x:p_adjust(x,m=10))
    b['holm_total']=p_adjust(b.p)
    for k,t in [('tipos',a),('diferencias',b),('compartidas',c)]:emit(root/'res','sea_cruce_'+k,t)
    print(b.loc[take,['region','genes','contraste','estimacion','li','ls','p','holm10','holm_total']].round(5).to_string(index=False),flush=True)
    print(c.loc[c.tipo.eq('Pvalb')&c.region.isin(['MTG','DFC'])&c.genes.eq('resta_100'),['region','tipo','ajuste','n','parcial','p','holm_familia']].round(6).to_string(index=False),flush=True)
if __name__=='__main__':run(Path(sys.argv[1]))
