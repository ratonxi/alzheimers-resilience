"""Comparación empírica de perfiles de ARN frente a pendiente cognitiva en dos colecciones.
Se calcula el perfil para cada permutación de las personas reusando el producto entre personas.
"""
from r84_tejido import *
from r84_diseno import emit
from scipy import stats
N=99999
SET0=['Pvalb','Sst','Vip','L23-IT','Lamp5','Pax6','Chandelier','Astrocyte','Oligodendrocyte','OPC','Endothelial','Microglia']
def weights():
    out={};audit=[]
    for d in read_chicago():
        label=d.clase.iat[0]
        if label not in SET0:continue
        z=d.loc[d.apto].set_index('gen')
        score=np.sign(z.logFC.to_numpy())*np.minimum(6.,stats.norm.isf(z.p_val.to_numpy()/2.))
        assert np.isfinite(score).all()
        out.setdefault(label,[]).append(pd.Series(score,index=z.index,name=z.cluster_id.iat[0]))
    assert len(out['Pvalb'])==3 and len(out)==len(SET0)
    for k in out:
        f=pd.concat(out[k],axis=1,join='inner')
        audit.append(dict(clase=k,subtipos=f.shape[1],comunes=len(f),genes_min=min(len(t)for t in out[k]),genes_max=max(len(t)for t in out[k])))
        out[k]=f.median(axis=1)
    emit(OUT,'perfil_pesos',audit)
    return out
def standardized(x):
    norm=np.linalg.norm(x,axis=0)
    if np.min(norm)<1.e-10:raise ValueError('vector constante')
    return x/norm
def prep(group,mode='principal',sub=None):
    tab,a=obs(group,mode=='sin_fallos')
    t,key,co=set_support(tab,mode)
    if sub is not None:t=t.set_index('indice',drop=False).loc[sub]
    if not len(t):return
    x,good,det=gene_level(a,t)
    h,k,hat=design(t[co])
    if len(t)-k-1<10:return
    g=genes()
    res=h@rank(x[:,good])
    keep=np.linalg.norm(res,axis=0)>1.e-9
    z=g.loc[good,'gen'].to_numpy()[keep]
    return dict(G=standardized(res[:,keep]),col=pd.Index(z),H=h,K=k,rx=x[:,good][:,keep],yy=t[key].to_numpy(float),
            y=rank(t[key].to_numpy(float)),cov=t[co].to_numpy(float),ids=t.indice.to_numpy(),t=t,co=co)
def alignment(q,profile):
    col=q['col']
    selected=col.intersection(profile.index,sort=False)
    assert selected.is_unique
    at=col.get_indexer(selected)
    w=profile.loc[selected].to_numpy(float)
    return selected,at,standardized(w-w.mean())
def scoretest(s,y,cov):
    z=regress(s,y,rank(cov))
    if z is None:return dict(r_score=np.nan,p_score=np.nan,b_min=np.nan,b_max=np.nan)
    return dict(r_score=z['parcial'][0],p_score=z['p'][0],b_min=z['min_sin_una'][0],b_max=z['max_sin_una'][0])
def evaluate(q,profile,base,seed,n=N):
    names,ii,w=alignment(q,profile)
    assert len(names)>100
    g=q['G'][:,ii]
    h=q['H'];y=q['y']
    obs=standardized(h@y)
    center=g-g.mean(axis=1,keepdims=True)
    s=center@w;K=center@center.T
    score=scoretest(s,y,q['cov'])
    actual=float(obs@s/np.sqrt(obs@K@obs))
    r=obs@g
    np.testing.assert_allclose(actual,np.corrcoef(r,w)[0,1],atol=2.e-10)
    np.testing.assert_allclose(np.corrcoef(obs,s)[0,1],score['r_score'],atol=2.e-9)
    rng=np.random.default_rng(seed)
    v=np.empty(n,float)
    for i in range(0,n,4000):
        m=min(4000,n-i)
        # Permutar los residuos de la variable clínica con exactamente el mismo orden para todos los genes.
        u=rng.permuted(np.broadcast_to(obs,(m,len(obs))),axis=1)@h
        num=u@s
        den2=np.sum((u@K)*u,axis=1)
        assert np.all(den2>0)
        v[i:i+m]=num/np.sqrt(den2)
        if i==0:
            checks=standardized(u[:7].T).T@g
            for j,row in enumerate(checks):
                np.testing.assert_allclose(np.corrcoef(row,w)[0,1],v[i+j],atol=1.e-10)
    p=(1.+np.count_nonzero(abs(v)>=abs(actual)-1.e-13))/(n+1)
    return dict(**base,personas=len(y),genes=len(names),gl=len(y)-q['K']-1,perfil=actual,simulaciones=n,semilla=seed,
           q025=np.quantile(v,.025),q975=np.quantile(v,.975),p=p,**score)
def coupled(qs,profile):
    # Comparación de Pvalb con los otros seis subgrupos en los mismos participantes.
    ids=sorted(set.intersection(*(set(qs[g]['ids']) for g in SET.values())))
    if len(ids)<30:
        print('Pocas personas comunes',len(ids));return [dict(n=len(ids),grupos='sin_comunes')]
    data={label:prep(label,sub=ids)for label in SET.values()}
    names=sorted(set.intersection(set(profile.index),*(set(d['col'])for d in data.values())))
    assert len(names)>10
    w=profile.loc[names].to_numpy(float);w=standardized(w-w.mean())
    ref=data['Pvalb']
    scores=[];sz=[];labels=[]
    for group,z in data.items():
        assert np.array_equal(ref['y'],z['y']) and np.array_equal(ref['ids'],z['ids'])
        idx=z['col'].get_indexer(names)
        a=rank(z['rx'][:,idx])
        value=standardized(a-a.mean(0))@w
        sc=standardized(value-value.mean())
        scores.append(sc)
        sz.append(z['t'].UMI.to_numpy(float))
        labels.append(group)
    scores=np.column_stack(scores)
    k=labels.index('Pvalb')
    uq=ref['cov'][:,:-1]
    other=np.delete(scores,k,axis=1)
    umis=np.column_stack(sz)
    dsp=np.log(np.delete(umis,k,axis=1)).mean(1)
    out=[]
    for mode,cov in [('dos_profundidades',np.column_stack([uq,umis[:,k],dsp])),('todas_profundidades',np.column_stack([uq,umis]))]:
        for name,val in [('Pvalb',scores[:,k]),('resto',other.mean(axis=1)),('diferencia',scores[:,k]-other.mean(axis=1)),('junto',scores.mean(axis=1))]:
            out.append(dict(n=len(ids),genes=len(names),grupos=','.join(labels),modelo=mode,serie=name,**scoretest(val,ref['y'],cov)))
    z=pd.DataFrame(out);z['holm_score']=corrected(z.p_score)
    return z
def loo(q,profile):
    names,ii,w=alignment(q,profile)
    x=q['rx'][:,ii];cov=q['cov'];y=q['yy']
    results=[]
    for j in range(len(x)):
        m=np.arange(len(y))!=j
        h,k,hat=design(cov[m])
        a=h@rank(x[m]);b=h@rank(y[m])
        valid=np.linalg.norm(a,axis=0)>1.e-9
        g=standardized(a[:,valid])
        weights=standardized(w[valid]-w[valid].mean())
        cor=standardized(b)@g
        r=np.corrcoef(cor,weights)[0,1]
        s=scoretest(g@weights,rank(y[m]),cov[m])
        results.append([r,s['r_score'],s['p_score'],valid.sum()])
    return [dict(medida=k,minimo=np.min(v),mediana=np.median(v),maximo=np.max(v),negativos=int((np.array(v)<0).sum()),n=len(v))for k,v in zip(['perfil','r_score','p_score','genes'],zip(*results))]
def main():
    w=weights();rows=[];other=[];qs={}
    for i,g in enumerate(GROUPS):
        q=prep(g)
        if q is None:continue
        if g in SET.values():qs[g]=q
        for j,k in enumerate(SET0):
            rows.append(evaluate(q,w[k],dict(Seattle=g,Chicago=k,serie='principal'),861944+i*300+j))
        print(g,rows[-len(SET0)]['perfil'],rows[-len(SET0)]['p'],flush=True)
    a=pd.DataFrame(rows)
    a['holm']=corrected(a.p);a['holm_score']=corrected(a.p_score)
    a['holm_dos']=corrected(np.r_[a.p,a.p_score])[:len(a)]
    emit(OUT,'perfil_cruce',a)
    emit(OUT,'perfil_influencia',loo(qs['Pvalb'],w['Pvalb']))
    emit(OUT,'perfil_diferencia',coupled(qs,w['Pvalb']))
    for j,mode in enumerate(['sin_fallos','memoria','inferior','act_todo']):
        q=prep('Pvalb',mode)
        if q is not None:other.append(evaluate(q,w['Pvalb'],dict(Seattle='Pvalb',Chicago='Pvalb',serie=mode),501944+j))
    u=pd.DataFrame(other);u['holm']=corrected(u.p);u['holm_score']=corrected(u.p_score)
    emit(OUT,'perfil_sensibilidad',u)
if __name__=='__main__':main()
