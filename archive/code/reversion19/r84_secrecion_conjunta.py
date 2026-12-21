"""Comparación conjunta fijada en R84_SECRECION. Requiere tablas agregadas de los dos atlas."""
from r84_secrecion import *
def both(root):
    t=dfres(root,'tri_concordancia')
    assert not t.duplicated(['gen','tipo','modelo','resultado']).any()
    ref=t[t.modelo.eq('base')].set_index(['tipo','gen','resultado']).sort_index()
    res=[]
    for cl in SUB:
        for gene in TESTS:
            a=dict(tipo=cl,gen=gene,elegido=gene in FIVE)
            keys=[(cl,gene,r)for r in ['ARN','pico']]
            if any(k not in ref.index for k in keys):
                res.append(dict(**a,estado='falta_soporte',p=1.));continue
            u,v=[ref.loc[k]for k in keys]
            est=[];prob=[]
            for study in ('sea','pfc'):
                for label,row in zip(('ARN','pico'),[u,v]):
                    for attr in ('estimacion','li','ls','p'):
                        a[attr+'_'+label+'_'+study]=row[attr+'_'+study]
                    est.append(row['estimacion_'+study])
                    prob.append(row['p_'+study])
                a['personas_'+study]=u['personas_'+study]
                a['nucleos_'+study]=u['nucleos_'+study]
                a['positivos_'+study]=u['X_'+study]
            common=min(est)>0 or max(est)<0
            a.update(estado='mismo_signo'if common else 'cambio_signo',p=max(prob)if common else 1.)
            res.append(a)
    out=pd.DataFrame(res)
    require(len(out)==152 and out.elegido.sum()==20,'Familias')
    out['holm152']=adjust(out.p,152)
    out.loc[out.elegido,'holm20']=adjust(out.loc[out.elegido,'p'],20)
    # Contraste de la familia de 152 con algoritmo explícito de escalones.
    a=out.sort_values('p')
    q=np.minimum(1,np.maximum.accumulate(a.p.to_numpy()*np.arange(152,0,-1)))
    np.testing.assert_allclose(q,a.holm152)
    emit(root/'res','secrecion_conjunta',out)
    print(out.estado.value_counts().to_dict(),flush=True)
    print(a[['tipo','gen','p','holm20','holm152']].head(6).to_string(index=False),flush=True)
def unit():
    rng=np.random.default_rng(8149)
    n=64*50
    ids=np.repeat(np.arange(64),50)
    group=2*ids+rng.integers(0,2,n)
    genes={'VGF':rng.binomial(1,.17,n),'SCG2':rng.binomial(1,.27,n),'SST':rng.binomial(1,.14,n)}
    d=pd.DataFrame(dict(**genes,f=rng.integers(6210,17000,n),u=rng.integers(5125,10430,n),g=rng.integers(1443,3800,n),
                      picos=rng.integers(1131,5179,n),pid=ids,grupo=group,dbl=rng.random(n),mt=rng.random(n)))
    d['pico']=rng.binomial(1,.12+.03*d.SCG2+.04*d.VGF)
    d['a']=rng.binomial(1,.2,n);d['b']=rng.binomial(1,.18,n);d['ctrl']=(d.a+d.b)/2
    for genes in [['SCG2'],['SCG2','SST']]:
        f=influence(d,genes,extras=True,ctl=['a','b'])
        v=next(r for r in f if r['gen']=='SCG2'and r['medida']=='diferencia')
        z,_,k,y=formulas(d,genes,extras=True,ctl=['a','b'])
        design=np.column_stack([z[:,:k],np.eye(group.max()+1)[group]])
        exact=np.linalg.lstsq(design,y[:,3]*100,rcond=None)[0][0]
        np.testing.assert_allclose(v['b'],exact,atol=1.e-10)
        values=[]
        for i in np.unique(ids):
            ok=ids!=i
            values.append(np.linalg.lstsq(z[ok,:k],z[ok,k+3]*100,rcond=None)[0][0])
        np.testing.assert_allclose([min(values),max(values)],[v['min_sin_una'],v['max_sin_una']],atol=1.e-10)
    print('Estimaciones y omisiones verificadas frente al diseño completo',flush=True)
if __name__=='__main__':
    unit()
    if len(sys.argv)>1:both(Path(sys.argv[1]))
