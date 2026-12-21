"""Control del sesgo de disponibilidad y de la anatomía en las asociaciones con memoria."""
from r84_sea_cognicion import *
from itertools import permutations
from math import factorial
BLO=['demografia','lesiones','corteza_lado','inferior']
def parts(d,ct):
    seq=[DEM,['braak','cerad'],['derecho',ct],['inferior']]
    raw=d[['indice','memoria']+sum(seq,[])].to_numpy(dtype=float)
    raw[:,0]=stats.rankdata(raw[:,0])
    x=(raw-raw.mean(0))/raw.std(0)
    n=len(x)
    w=np.vstack([np.ones(n),np.random.default_rng(85571).multinomial(n,np.full(n,1./n),9999)])/n
    ex=w@x
    cov=(w@(x[:,None,:]*x[:,:,None]).reshape(n,-1)).reshape(len(w),x.shape[1],x.shape[1])-ex[:,None,:]*ex[:,:,None]
    ok=np.linalg.eigvalsh(cov)[:,0]>1.e-9
    demand(ok[0] and ok.sum()>=9000,'Insuficiente rango en remuestreo')
    cov=cov[ok]
    den=np.sqrt(cov[:,0,0]*cov[:,1,1])
    indices=np.repeat(np.arange(4),[len(i)for i in seq])
    z={};sr={}
    for mask in range(16):
        use=np.flatnonzero([mask&(1<<i)for i in indices])+2
        h=cov[:,:2,:2].copy()
        if len(use):
            z1=cov[:,use,:2]
            h-=np.swapaxes(z1,1,2)@np.linalg.solve(cov[:,use,:][:,:,use],z1)
        z[mask]=h[:,0,1]/den
        sr[mask]=h[:,0,1]/np.sqrt(h[:,0,0]*h[:,1,1])
    contributions=np.zeros((4,len(den)))
    for order in permutations(range(4)):
        old=0
        for j in order:
            new=old|(1<<j)
            contributions[j]+=z[old]-z[new]
            old=new
    contributions/=factorial(4)
    check=np.abs(contributions.sum(0)-(z[0]-z[15]))
    demand(np.max(check)<1.e-12,'Suma de efectos')
    pred=fit(d,'indice','memoria',sum(seq,[]))
    np.testing.assert_allclose(sr[15][0],pred['r_parcial'],atol=1.e-11)
    lookup={'bruto':z[0],'condicionado':z[15],'diferencia':z[0]-z[15],'r_parcial':sr[15],**dict(zip(BLO,contributions))}
    for key,v in lookup.items():
        lo,hi=np.quantile(v[1:],[.025,.975])
        yield dict(corteza=ct,n=n,termino=key,valor=v[0],li=lo,ls=hi,repeticiones=len(den)-1,error_suma=check.max())
def error(d,cc,rank_gene):
    n=len(d);y=d.memoria.to_numpy()
    a=np.ones((n,1)) if not cc else np.c_[np.ones(n),d[cc].to_numpy(float)]
    if rank_gene:x=d.indice.to_numpy(float)
    e=[]
    for i in range(n):
        ok=np.arange(n)!=i
        u=a.copy()
        if cc:u[:,1:]=(a[:,1:]-a[ok,1:].mean(0))/np.maximum(a[ok,1:].std(0),1.e-8)
        if rank_gene:
            r=np.zeros(n)
            r[ok]=(stats.rankdata(x[ok])-.5)/(n-1)
            r[i]=(np.sum(x[ok]<x[i])+.5*np.sum(x[ok]==x[i]))/(n-1)
            u=np.c_[u,r]
        f=u[i]@np.linalg.lstsq(u[ok],y[ok],rcond=1.e-8)[0]
        e.append(f-y[i])
    return np.array(e)
STEPS={'crudo':[],'demografia':DEM,'lesiones':BASE,'corteza':CORT,'total_ITG':ALL,'fuera':BASE+['derecho','fuera_ITG'],
       'fuera_ITG':BASE+['derecho','fuera_ITG','inferior'],'total_HIP':CORT+['hipocampo'],'total_MTG':CORT+['medio']}
def changes(d):
    ref={'demografia':'crudo','lesiones':'demografia','corteza':'lesiones','total_ITG':'corteza','fuera':'lesiones','fuera_ITG':'fuera',
         'total_HIP':'corteza','total_MTG':'corteza'}
    base={k:error(d,v,False)for k,v in STEPS.items()}
    for label,cc in STEPS.items():
        b0=base[label]
        pairs=[('indice',label,b0,error(d,cc,True))]
        if label in ref:pairs.append(('estructura',ref[label],base[ref[label]],b0))
        for mode,origin,prev,next0 in pairs:
            dif=prev**2-next0**2;loo=(dif.sum()-dif)/(len(d)-1)
            yield dict(n=len(d),modelo=label,contraste=mode,anterior=origin,
                ecm_inicial=np.mean(prev**2),ecm_nuevo=np.mean(next0**2),mejoran=(dif>0).sum(),
                fraccion=dif.sum()/(prev@prev),min_sin_error=loo.min(),max_sin_error=loo.max())
def common_archive(root):
    data={}
    for reg,method,ids,adj,out,counts,exc,ann in panel(root):
        if reg not in TST:continue
        targets=target_data(out,ann,root/'res',reg)
        for cl,idx in build(targets['resta_100'],ids):
            if cl not in MAIN:continue
            d=add_clinical(ids,adj[cl]).join(idx)
            data[reg,cl]=d.dropna(subset=['indice','memoria','medio','hipocampo','fuera_ITG',*ALL,*QC]).copy()
    demand(len(data)==4,'Regiones')
    common=set.intersection(*(set(d.index)for d in data.values()))
    demand(len(common)==58,'Personas compartidas')
    for (r,cl),d in data.items():
        demand(len(d)==(60 if r=='MTG'else 61),'Diferencia en denominador')
        for label,q in [('propia',d),('comun',d[d.index.isin(common)])]:
            yield dict(region=r,tipo=cl,muestra=label),q
def analysis(root):
    delta=[];pred=[];seq=[];im=[]
    for k,d in common_archive(root):
        print(k,len(d),flush=True)
        for ct in ['fuera_ITG','cortical']:
            delta.extend(dict(**k,**rec)for rec in parts(d,ct))
        pred.extend(dict(**k,**rec)for rec in changes(d))
        for title,cc in STEPS.items():
            seq.append(dict(**k,modelo=title,**fit(d,'indice','memoria',cc)))
        for title,cc in [('fuera',STEPS['fuera']),('cortical',CORT),('calidad',STEPS['fuera']+QC),('lesiones',BASE)]:
            im.append(dict(**k,modelo=title,**fit(d,'indice','inferior',cc)))
    im=pd.DataFrame(im)
    ix=im.modelo.eq('fuera')&im.muestra.eq('propia')
    demand(ix.sum()==4,'Anatomía')
    im.loc[ix,'holm4']=p_adjust(im.loc[ix,'p'],m=4)
    im['holm_todo']=p_adjust(im.p,m=len(im))
    key='sea_anatomia_'
    for title,t in [('bloques',delta),('secuencia',seq),('error',pred),('itg',im)]:emit(root/'res',key+title,t)
    g=pd.DataFrame(delta)
    g=g[(g.corteza=='fuera_ITG')&(g.muestra=='propia')]
    print(g.pivot(index=['region','tipo'],columns='termino',values='valor').round(5).to_string())
    print(im.loc[ix,['region','tipo','r_parcial','b','li','ls','p','holm4']].round(5).to_string(index=False))
if __name__=='__main__':analysis(Path(sys.argv[1]))
