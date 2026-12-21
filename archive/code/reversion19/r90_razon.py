"""Cambios dentro de las mismas líneas. Prueba exacta sobre líneas, sin sumar donantes de un estudio a otro."""
from r90_comparar import *
def changes(v):
    a=np.asarray(v,float)
    n=len(a)
    if n<1:return dict(n=0)
    assert np.isfinite(a).all()and n<=21
    m=a.mean()
    c=int((a>0).sum())
    d=dict(n=n,suben=c,bajan=int((a<0).sum()),log2=m,mediana=np.median(a),factor=2**m,minimo=a.min(),maximo=a.max())
    if n>1:
        se=a.std(ddof=1)/np.sqrt(n)
        limit=stats.t.ppf(.975,n-1)*se
        loo=(a.sum()-a)/(n-1)
        d.update(se=se,li=m-limit,ls=m+limit,min_sin=loo.min(),max_sin=loo.max())
    sums=np.zeros(1)
    for x in a:sums=np.concatenate([sums+x,sums-x])
    assert len(sums)==2**n
    d['p_signos']=np.mean(abs(sums)>=abs(a.sum())-1.e-10)
    return d
def file4():
    for k in sorted((ROOT90/'136656').glob('*_4G_*GRCh38*DifflExpr.tsv.gz')):
        d=pd.read_csv(k,sep='\t',low_memory=False).set_index('Gene')
        assert d.index.is_unique
        cols=d.columns.to_list()
        t=re.search(r'_KCl-(15m|1hr|2hr|4hr)-vs',k.name)[1]
        g1={};g2={}
        for name in cols:
            if '_KCl-'in name:
                p=name.split('_KCl-')[0]
                z=g1 if '-0hr_'in name else g2
                assert p not in z
                z[p]=name
        keys=sorted(set(g1)&set(g2))
        assert len(keys)==len(g2)and len(g1)==4 and len(keys)in(3,4)
        a=d[[g1[i]for i in keys]].to_numpy(float)
        b=d[[g2[i]for i in keys]].to_numpy(float)
        assert np.isfinite(a+b).all()and np.min([a.min(),b.min()])>=0
        minutes=dict(zip(['15m','1hr','2hr','4hr'],[15,60,120,240]))[t]
        yield '4G','GABA',0,minutes,d.index,a,b,np.arange(len(keys))
def filef():
    f=next((ROOT90/'196855').glob('*fpkm*gz'))
    d=pd.read_csv(f,sep='\t',index_col=0)
    groups=meta(196855)['Sample_title'][0]
    for name in ['GABA','Glu']:
        def select(tm):
            idx=[s.split('[')[1].split(']')[0] for s in groups if '_'+name+'_'+tm+'_'in s]
            assert len(idx)==5
            return d[idx].to_numpy(float)
        a=select('0hr');b=select('45min');c=select('4hr')
        for s,t,x,y in [(0,45,a,b),(0,240,a,c),(45,240,b,c)]:
            yield 'dos_lineas',name,s,t,d.index,x,y,np.array([0,0,0,1,1])
def checks():
    z=changes([1,1,1,1])
    assert z['p_signos']==.125 and z['min_sin']==1
    assert changes([1,-1,1,-1])['p_signos']==1
def ratiotest():
    checks()
    primary,known=gene_set()
    rows=[];extend=[];cov=[]
    for src,kind,start,tm,genes,x,y,code in [*file4(),*filef()]:
        meta0=dict(serie=src,clase=kind,inicio=start,minutos=tm)
        u=genes.get_loc('VGF');v=genes.get_loc('SCG2')
        assert x[u].min()>0 and x[v].min()>0 and y[u].min()>0 and y[v].min()>0
        ok=(np.minimum(x.min(1),y.min(1))>0)
        base=np.exp2(np.log2(np.maximum(x,1.e-20)).mean(1))
        choices=np.where(ok&~genes.isin(['VGF','SCG2']))[0]
        closest=choices[np.argsort(np.abs(np.log2(base[choices]/base[v])),kind='stable')[:200]]
        closest2=choices[np.argsort(np.abs(np.log2(base[choices]/base[u])),kind='stable')[:200]]
        def byline(a):return np.stack([a[:,code==j].mean(1)for j in np.unique(code)],axis=1)
        for fudge in (0.,.5,1.):
            a=np.log2(np.maximum(y+fudge,1.e-20))-np.log2(np.maximum(x+fudge,1.e-20))
            line=byline(a)
            diff=line[u]-line[v]
            raw=np.log2((y[u]+fudge)*(x[v]+fudge)/(y[v]+fudge)/(x[u]+fudge))
            np.testing.assert_allclose(a[u]-a[v],raw,atol=2.e-12)
            rows.append(dict(**meta0,suma=fudge,pares=len(raw),pares_suben=(raw>0).sum(),pares_min=raw.min(),pares_max=raw.max(),sin_ponderar=raw.mean(),
                       **changes(diff)))
            if fudge!=0:continue
            av=line.mean(1)
            for k,pl in [('VGF',closest2),('SCG2',closest)]:
                j=genes.get_loc(k)
                cov.append(dict(**meta0,gen=k,n=len(pl),basal=base[j],min_basal=base[pl].min(),max_basal=base[pl].max(),mayor_igual=(av[pl]>=av[j]).sum(),
                        suben_todas=(line[pl]>0).all(axis=1).sum(),punto=av[j],cambio_medio=av[pl].mean(),cambio_mediano=np.median(av[pl]),
                        diferencia=av[j]-av[pl].mean(),total_validos=ok.sum(),total_ge=((av>=av[j])&ok).sum()))
            for k in sorted(primary-{'VGF'}):
                item=dict(**meta0,gen=k,disponible=k in genes,positivo=bool(ok[genes.get_loc(k)])if k in genes else False)
                if item['positivo']:item.update(changes(line[u]-line[genes.get_loc(k)]))
                extend.append(item)
    res=pd.DataFrame(rows)
    emit90('razon_lineas',res)
    emit90('razon_otros',extend)
    emit90('razon_abundancia',cov)
    print(res[res.suma.eq(0)][['serie','clase','inicio','minutos','n','pares','pares_suben','factor','log2','minimo','maximo','p_signos']].round(5).to_string(index=False),flush=True)
if __name__=='__main__':ratiotest()
