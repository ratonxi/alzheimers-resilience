"""Lector añadido con memoria leaky. No toca la dinámica ni comparte el reloj de las entradas."""
from r74_subumbral_lectura import read,split,match,evaluate,keys,query,IDEAL,NAMES,Path,np,pd,sys,save,exact
from scipy.signal import lfilter
def response(x,tau=900.,base=16.):
    # Independent histories. Last axis 1 ms. Baseline is updated only after each measurement.
    assert x.shape[-2]==4
    x=x.astype(float)
    alpha=np.exp(-1/base)
    delta=x-x[...,:1]
    HP=lfilter([1,-1],[1,-alpha],delta,axis=-1)
    assert np.array_equal(HP[...,0],np.zeros_like(HP[...,0]))
    # Four unconstrained entries plus diagnostic direct accumulation of the dot product.
    m=HP[...,:2,None,:]*HP[...,None,2:,:]
    u=(HP[...,0,:]-HP[...,1,:])*(HP[...,2,:]-HP[...,3,:])
    decay=np.exp(-1/tau)
    mat=lfilter([1],[1,-decay],m,axis=-1)
    direct=lfilter([1],[1,-decay],u,axis=-1)
    rows=mat[...,0,:]-mat[...,1,:]
    assert np.allclose(rows[...,0,:]-rows[...,1,:],direct,rtol=1.e-10,atol=2.e-10)
    return direct,rows
def by_hand(x):
    obs=x[...,0].astype(float);M=np.zeros((*x.shape[:-2],2,2))
    for k in range(x.shape[-1]):
        h=x[...,k]-obs
        obs+=h*(1-np.exp(-1/16))
        M*=np.exp(-1/900)
        M+=h[...,:2,None]*h[...,None,2:]
    return M[...,0,0]-M[...,1,0]-M[...,0,1]+M[...,1,1]
def answer_row(a,key):
    return np.where(key>0,a[...,0,None],np.where(key<0,a[...,1,None],0.))
def acc(z,keep,details=False):
    a=z*np.array([[1.,-1.],[-1.,1.]])
    sign=np.sign(np.where(abs(a)>1e-10,a,0.))
    b=(sign+1)*.5
    totals=b.mean(-1)
    flag=keep.sum((1,2))
    data=(totals*keep).sum((1,2))/np.maximum(flag,1.)
    data=data[flag>0]
    if not data.size:return dict(redes=0,historias=0,acierto=np.nan,por_historia=np.nan,bien=0,falla=0,empates=0,dos_bien=0,dos_mal=0,fija=0,dos_empates=0),data
    z=sign[keep,:]
    same=(z[:,0]*z[:,1]<0)
    info=dict(redes=len(data),historias=int(keep.sum()),acierto=data.mean(),por_historia=b[keep,:].mean(),
      bien=int((z==1).sum()),falla=int((z==-1).sum()),empates=int((z==0).sum()),dos_bien=int((z==1).all(-1).sum()),
      dos_mal=int((z==-1).all(-1).sum()),fija=int(same.sum()),dos_empates=int((z==0).all(-1).sum()))
    assert info['bien']+info['falla']+info['empates']==info['historias']*2
    if details:
        rng=np.random.default_rng(20261221+len(data))
        info['li'],info['ls']=np.quantile(data[rng.integers(len(data),size=(9999,len(data)))].mean(1),[.025,.975])
    return info,data
def run(root,out):
    tests=[];results=[];times=[];diags=[]
    for seed in [88000,89000]:
        v,pr,nu,_=read(root,seed)
        d=v[...,2,:,:,:]
        prompt=next(keys(t) for name,win,t in query(root,seed) if name=='sola_original' and win=='lectura_tarde')
        ms=d[...,0,:].sum(-2)
        masks={'todos':ms.sum(-1)>=0,'central':ms[...,166:678].sum(-1)==0,'entrada':ms[...,150:694].sum(-1)==0,
               'estricto':ms[...,150:].sum(-1)==0,'completo':ms.sum(-1)==0}
        assert np.array_equal(masks['estricto'],~nu[...,24:].any(axis=(-1,-2)))
        assert np.array_equal(masks['completo'],~(pr[...,24:]|nu[...,24:]).any(axis=(-1,-2)))
        for k in [0,1,3]:
            y=d[...,k,:];label=dict(semilla=seed,senal=NAMES[k])
            aligned=match(split(y,166,678,16,k==0))
            trace,rows=response(y)
            assert np.allclose(trace[...,-1],by_hand(y),rtol=1e-9,atol=1e-9)
            assert np.allclose(response(y[...,:150])[0][...,-1],trace[...,149])
            if k in [1,3]:
                assert int((aligned*np.array([1,-1])>1.e-10).sum())=={(88000,1):197,(89000,1):192,(88000,3):252,(89000,3):251}[seed,k]
            reset,_=response(y[...,694:])
            for title,Q in [('ideal',IDEAL),('observada',prompt)]:
                for method,score in [('alineada',aligned[...,None]*Q),('continua',trace[...,-1,None]*Q),
                         ('solo_fila',answer_row(rows[...,-1],Q)),('antes',trace[...,149,None]*Q),('reinicio',reset[...,-1,None]*Q)]:
                    for mask,keep in masks.items():
                        info,scores=acc(score,keep,True)
                        r=dict(**label,clave=title,metodo=method,seleccion=mask,**info)
                        results.append(r)
                        if mask=='todos':
                            if method=='continua' and title=='observada'and k>0:
                                tests.append(dict(**r,p=exact(2*(scores-.5))))  # 8 preguntas con empates, incrementos de 1/16
                            if method!='solo_fila':
                                h={'alineada':aligned,'continua':trace[...,-1],'antes':trace[...,149],'reinicio':reset[...,-1]}[method]
                                t,c=evaluate(h,Q)
                                assert np.array_equal(t.acierto.to_numpy(),scores)and info['dos_bien']==c['dos_bien']
            for tau in [50,100,200,450,900,1800,3600]:
                a=trace if tau==900 else response(y,tau)[0]
                for end in [150,166,294,358,422,486,550,614,678,694,744,794,894,994,1094,1194,1294]:
                    m,z=acc(a[...,end-1,None]*prompt,masks['todos'])
                    times.append(dict(**label,retencion_ms=tau,hasta_ms=end,**m))
            diags.append(dict(**label,sin_respuesta=int((prompt==0).sum()),error_clave=int((prompt*IDEAL<0).sum()),
                max_error=float(abs(trace[...,-1]-by_hand(y)).max()),n=len(trace)))
    p=pd.DataFrame(tests)
    assert len(p)==4
    a=p.p.to_numpy();ix=np.argsort(a)
    p['holm4']=np.minimum(1,np.maximum.accumulate(a[ix]*(4-np.arange(4)))[np.argsort(ix)])
    for tag,q in [('pruebas',p),('resultados',results),('tiempo',times),('control',diags)]:
        save(out,'sin_disparos_'+tag,q)
    print(p.to_string(index=False),flush=True)
    t=pd.DataFrame(results)
    print(t.query("seleccion=='estricto' and metodo in ['alineada','continua'] and clave=='observada'")[['semilla','senal','metodo','historias','redes','acierto','li','ls','dos_bien','dos_mal']].round(5).to_string(index=False))
if __name__=='__main__':run(*map(Path,sys.argv[1:]))
