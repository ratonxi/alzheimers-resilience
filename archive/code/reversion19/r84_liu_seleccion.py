"""Muestras de ARN y ATAC de la entrega de Liu. Auditoría de recuperación independiente de la pareja."""
from r84_liu_parejas import *
def dataset(typ,extra=(),refs=False):
    a=typ=='atac'
    xx,pr,u,v=layout()
    cols=list(dict.fromkeys((list(pr.values())if a else G7+G18)+list(extra)+(u+v if a and refs else [])))
    d=clean(typ,pull(typ,covars(typ)+COM+cols))
    key=pull('clave_a'if a else'clave_r')
    np.testing.assert_array_equal(key.fila,d.fila)
    assert d.fila.is_unique and list(set(key.columns)&set(d.columns))==['fila']
    d=pd.concat([d,key.drop(columns='fila')],axis=1)
    d['lib']=d.lid
    assert d.groupby('lib').pid.nunique().max()==1
    d['elegible']=d.multi&d.groupby('lib').par.transform('any')
    d['grupo']=d.G_A if a else d.G_R
    d['clase']=d.Acl if a else d.Rcl
    if refs and a:
        d['ext']=d[u].gt(0).mean(axis=1)
        d['freq']=d[v].gt(0).mean(axis=1)
    assert d.par.sum()==288480 and d[d.par].lib.nunique()==62
    return d.sort_values(['pid','lib']).reset_index(drop=True)
def strata(d,typ):
    return center(d,'ATAC'if typ=='atac'else 'ARN')
def qcols(d,typ,genes=(),quality=True):
    if typ=='atac':
        z=np.log10(np.maximum(np.column_stack([d.F,d.K]),1))
        if quality:z=np.column_stack([z,d.tss,d.doble])
    else:
        x=d[list(genes)].to_numpy(float)
        u=d.U.to_numpy(float)-(x.sum(1)if isumi()else 0)
        g=d.J.to_numpy(float)-(x>0).sum(axis=1)
        z=np.log10(np.maximum(np.column_stack([u,g]),1))
        if quality:z=np.column_stack([z,d.mt])
    return z
def mask(d,group):
    if group=='Exc':return d.clase.eq('Exc')
    return d.grupo.eq(group)
def primary(d,typ):
    xx,pr,_,_=layout()
    atac=typ=='atac'
    rows=[]
    for group in NAMES+['Exc','Exc L6b']:
        f=d[d.elegible&mask(d,group)]
        lab=(list(M18)[:3]if atac else G18)if group.startswith('Exc')else(['VGF']if atac else G7)
        for g in lab:
            x=f[pr[g]if atac else g].gt(0).to_numpy()
            y=f.par.to_numpy(bool)
            meta=dict(tipo=group,modalidad=typ,marcador=g,incluidos=int(y.sum()),excluidos=int((~y).sum()),
                    tasa_x1=y[x].mean()if x.any()else np.nan,tasa_x0=y[~x].mean()if not x.all()else np.nan,
                    tasa_incluidos=x[y].mean(),tasa_excluidos=x[~y].mean())
            for how in ('estrato','profundidad','calidad'):
                adj=qcols(f,typ,[g],how=='calidad') if how!='estrato'else np.empty((len(x),0))
                ok=np.isfinite(adj).all(axis=1)
                r=model(x[ok],y[ok],adj[ok],f.loc[ok,'pid'].to_numpy(),strata(f.loc[ok],typ))[0]
                r['suficiente']=support(r,r['X'],min(r['Y'],r['nucleos']-r['Y']))
                rows.append(dict(**meta,modelo=how,**r))
    return rows
def combine(d):
    rows=[]
    for tag in ['multi','solo_ARN']:
        kinds=['todos','con_par','sin_par'] if tag=='multi'else ['todos']
        for gr in NAMES:
            select0=mask(d,gr)&(d.elegible if tag=='multi'else ~d.multi)
            for gene in ['SCG2','RUNX2']:
                allx=d[select0].copy()
                collectors={}
                for name in kinds:
                    f=allx.loc[(allx.par if name=='con_par'else ~allx.par) if name!='todos'else np.ones(len(allx),bool)]
                    adj=qcols(f,'rna',[gene,'VGF'])
                    ok=np.isfinite(adj).all(axis=1)
                    f=f[ok];adj=adj[ok]
                    x=f[gene].gt(0).to_numpy();y=f.VGF.gt(0).to_numpy()
                    pid=f.pid.to_numpy()
                    q=strata(f,'rna')
                    r=model(x,y,adj,pid,q)[0]
                    r['suficiente']=support(r,r['X'],r['Y'])
                    rows.append(dict(bibliotecas=tag,tipo=gr,gen=gene,subgrupo=name,**r))
                    if tag=='multi'and name!='todos':
                        # Construir ecuaciones por persona con los mismos estratos del subconjunto.
                        data=deme(np.c_[x,y,adj],q)
                        people,idx=np.unique(pid,return_index=True)
                        xx=np.stack([m.T@m for m in np.split(data,idx[1:])])
                        collectors[name]=dict(zip(people,xx,strict=True))
                if tag=='multi':
                    pids=sorted(set(collectors['con_par'])|set(collectors['sin_par']))
                    g1,g2=[loo_group(pids,collectors[z])for z in ('con_par','sin_par')]
                    tmp=infer(g1-g2)
                    if tmp:
                        v1,v2=rows[-2],rows[-1]
                        np.testing.assert_allclose(tmp['b'],v1['b']-v2['b'],atol=1.e-7)
                        rows.append(dict(bibliotecas=tag,tipo=gr,gen=gene,subgrupo='con_menos_sin',personas=len(pids),
                            suficiente=v1['suficiente']and v2['suficiente'],**tmp))
    return pd.DataFrame(rows)
def loo_group(pids,cd):
    filler=np.zeros_like(next(iter(cd.values())))
    mats=np.stack([cd.get(k,filler)for k in pids])
    s=mats.sum(0);ss=np.concatenate([s[None],s[None]-mats])
    # Índices de regresión ajustada de y sobre x
    h=ss[:,2:,2:]
    r=ss[:,:2,:2]-ss[:,:2,2:]@np.linalg.pinv(h,rcond=1.e-11,hermitian=True)@ss[:,2:,:2]
    return np.divide(r[:,0,1]*100,r[:,0,0],out=np.full(len(ss),np.nan),where=r[:,0,0]>1.e-8)
def bound(x,y,j):
    # Diferencia bruta dentro de estrato. Si no se conoce Y para un lado de un estrato,
    # sus límites siguen siendo válidos. La sensibilidad desde lo observado usa solo soporte común.
    m=j.max()+1
    a=x.astype(bool);observed=np.isfinite(y)
    def sums(idx):return np.bincount(j[idx],minlength=m).astype(float)
    one,zero=sums(a),sums(~a)
    pos,neg=sums(a&observed),sums(~a&observed)
    high,low=sums(a&(y>0)),sums(~a&(y>0))
    keep=(one>0)&(zero>0)
    common=keep&(pos>0)&(neg>0)
    if not keep.any():return dict(utiles=0)
    def sub(v):
        if not v.any():return {}
        n1=one[v];n0=zero[v];k1=pos[v];k0=neg[v];y1=high[v];y0=low[v]
        w=n1*n0/(n1+n0);w=w/w.sum()
        base=(y1/n1-y0/n0)@w
        adjpos=(1-k1/n1)@w;adjneg=(1-k0/n0)@w
        result=dict(estratos=int(v.sum()),utiles=int((n1+n0).sum()),vistos=int((k1+k0).sum()),minimo=base-adjneg,maximo=base+adjpos,
              base_ceros=base,peso_faltante_1=adjpos,peso_faltante_0=adjneg)
        if np.all((k1>0)&(k0>0)):
            r1=y1/k1;r0=y0/k0
            naive=(r1-r0)@w
            cap0=(1-k0/n0)@w
            cap1=(1-k1/n1)@w
            result.update(observado=naive,tasa_positivos_1=r1@w,tasa_positivos_0=r0@w,
              tasa_0_que_anula_si_1_igual=(base+((1-k1/n1)*r1)@w)/cap0 if cap0>0 else np.nan,
              tasa_1_que_anula_si_0_igual=(((1-k0/n0)*r0)@w-base)/cap1 if cap1>0 else np.nan)
            assert result['minimo']-1.e-9<=naive<=result['maximo']+1.e-9
        return result
    return sub(keep),sub(common)
def edges(a,r):
    p=pull('pares')
    _,pr,_,_=layout()
    rows=[]
    for typ,src,dst,k1,k2 in [('rna',r,a,'fila_r','fila_a'),('atac',a,r,'fila_a','fila_r')]:
        src=src.set_index('fila',drop=False)
        dst=dst.set_index('fila',drop=False)
        v=dst.loc[p[k2]].copy()
        v.index=p[k1]
        assert v.index.is_unique and v.index.isin(src.index).all()and src.loc[v.index,'par'].all()
        for g in (NAMES if typ=='rna'else ['Exc','Exc L6b']):
            q=src[src.elegible&mask(src,g)]
            tests=[(z,pr['VGF'])for z in G7]if typ=='rna'else list(itertools.product([pr[z]for z in list(M18)[:3]],G18))
            for predictor,target in tests:
                j=strata(q,typ)
                x=q[predictor].gt(0).to_numpy()
                y=v[target].gt(0).astype(float).reindex(q.index).to_numpy(float)
                assert np.array_equal(np.isfinite(y),q.par.to_numpy())
                ab=bound(x,y,j)
                if isinstance(ab,dict):continue
                for suff,dct in zip(['completo','comun'],ab,strict=True):
                    rows.append(dict(modalidad=typ,tipo=g,predictor=predictor,objetivo=target,soporte=suff,n=len(x),**dct))
    return rows
def test_bound():
    a=np.array([0,1,1,0,1,0,1,0,0,0],bool)
    y=np.array([0,1,np.nan,1,0,np.nan,1,np.nan,0,1])
    j=np.repeat(np.arange(2),5)
    z,c=bound(a,y,j)
    values=[]
    for w in itertools.product(range(2),repeat=np.isnan(y).sum()):
        q=y.copy();q[np.isnan(q)]=w
        design=np.c_[a,np.eye(2)[j]]
        values.append(np.linalg.lstsq(design,q,rcond=None)[0][0])
    np.testing.assert_allclose([z['minimo'],z['maximo']],[min(values),max(values)],atol=1.e-10)
    print('Límites comprobados en todas las imputaciones binarias del ejemplo.',flush=True)
def run():
    test_bound()
    a=dataset('atac');r=dataset('rna')
    t=pd.DataFrame(primary(a,'atac')+primary(r,'rna'))
    for tag in t.modelo.unique():
        ix=t.modelo.eq(tag)
        assert ix.sum()==26
        adjust(t,ix,'26',26)
    adjust(t,t.modelo.notna(),'todo',len(t))
    emit(OUT,'liu_entrada_seleccion',t)
    y=combine(r)
    adjust(y,y.gen.notna(),'todo',40)
    emit(OUT,'liu_entrada_arn',y)
    emit(OUT,'liu_entrada_limites',edges(a,r))
    print(t[t.modelo.eq('calidad')][['modalidad','tipo','marcador','b','li','ls','holm_26_soporte']].round(5).to_string(index=False),flush=True)
if __name__=='__main__':run()
