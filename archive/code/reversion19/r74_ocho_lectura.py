"""Independent, label-free reconstruction from raw injected intervals of the eight-group task."""
from pathlib import Path
import numpy as np,pandas as pd,sys,itertools
from r74_libre import matrix,selection
from r74_matriz import save
def make_pairs(nodes):
    if not nodes:
        yield ();return
    first=nodes[0]
    for i,second in enumerate(nodes[1:],1):
        for sub in make_pairs(nodes[1:i]+nodes[i+1:]):
            yield ((first,second),)+sub
def choices():
    a=list(make_pairs(tuple(range(8))))
    m=np.zeros((len(a),8,8),float)
    for i,s in enumerate(a):
        for j,k in s:m[i,j,k]=m[i,k,j]=1
    assert len(m)==105 and len(np.unique(m,axis=0))==105
    assert (m.sum(-1)==1).all() and (m.sum(0)==15*(1-np.eye(8))).all()
    return m
PAIRS=choices()
def pair(w,kind):
    if kind=='local':
        a=w.copy()
        a[...,np.arange(8),np.arange(8)]=-np.inf
        return selection(a)
    assert kind=='conjunta'
    d=.5*np.einsum('...ij,kij->...k',w,PAIRS,optimize=False)
    return np.einsum('...k,kij->...ij',selection(d),PAIRS,optimize=False)
def right(bits):
    # No access to expected responses, columns of the latent permutation, or hidden grouping.
    assert bits.shape[1:]==(2,8,544)
    z=bits[...,16:-16].astype(int)
    assert np.array_equal(bits[:,0,:,:80],bits[:,1,:,:80])
    assert np.array_equal(bits[:,0,:,-80:],bits[:,1,:,-80:])
    assert (z.sum(2)==2).all()and(z.sum(3)==128).all()
    q=np.einsum('...it,...jt->...ij',z,z)
    q[...,np.arange(8),np.arange(8)]=0
    assert np.array_equal(q,q.swapaxes(-1,-2))and(q.sum(-1)==128).all()
    p=np.sort(q,axis=-1)
    assert np.all(p[...,-1]>=52) and np.all(p[...,-2]<=40)and (p[...,-4]==0).all()and np.all(p[...,-3]>0)
    y=q.argmax(-1)
    assert np.all(y[:,0]!=y[:,1]) and (np.take_along_axis(y,y,axis=-1)==np.arange(8)).all()
    assert np.array_equal(pair(q.astype(float),'conjunta'),np.eye(8)[y])
    return y
def read(root,seed):
    bag=[]
    for i in [0,1]:
        k=200+(seed-94000)//100+i
        with np.load(root/f'ocho_{seed}_{k}.npz',allow_pickle=False)as v:
            assert np.array_equal(v['semillas']-seed,np.arange(i*32,(i+1)*32))
            assert bool(v['repeticion'])==(i==0)
            bag.append({key:v[key]for key in ('bits','preguntas','objetivos','anchos','respuestas','senales')})
    bits,key,truth,d,answer,trace=[np.concatenate([b[name]for b in bag],axis=0)for name in bag[0]]
    y=right(bits)
    assert np.array_equal(y,truth)and np.all(key[:,0]!=key[:,1])
    assert np.array_equal(np.sort(d,axis=1),np.tile(np.array([8,12,12,16,16,20,20,24]),(64,1)))
    pulse=np.zeros((64,2,8,32),int)
    for i in range(len(d)):
        a=16
        for j,dur in enumerate(np.repeat(d[i],4)):
            seg=bits[i,:,:,a:a+dur]
            assert np.all(seg==seg[...,0,None])
            pulse[i,:,:,j]=seg[...,0]
            a+=dur
        assert a==528 and (pulse[i].reshape(2,8,8,4).sum(-1)==1).all()
    er=pulse@pulse.swapaxes(-2,-1)
    assert (np.sort(er,axis=-1)==[0,0,0,0,2,2,4,8]).all()
    assert np.array_equal(np.argsort(er,axis=-1)[...,-2],truth)
    assert answer.shape==(64,2,2,3,8)and trace.shape==(64,2,8,3,1294)
    assert np.isfinite(trace).all() and np.min(answer)>=0
    return y,key,answer,trace,bits
def stress(v,idx):
    # One side of the query graph is shifted in time for a control. It is not used in the main estimate.
    a=v.copy()
    for i,k in enumerate(idx):
        assert len(k)==4
        a[i][:,k]=np.roll(v[i][:,k],16,axis=-1)
    return a
def metrics(prob,y,key):
    assert np.allclose(prob.sum(-1),1.)and (prob>=0).all()
    assert prob.shape==(64,2,2,8)
    q=np.broadcast_to(key[:,None,:],(64,2,2))
    t=np.take_along_axis(y,q,axis=-1)
    def take(z):return np.take_along_axis(prob,z[...,None],axis=-1)[...,0]
    a=take(t);b=take(t[:,::-1])
    stats=lambda z:z.mean(axis=(1,2))
    delta=stats(a-b);ac=stats(a);both=(a>1-1.e-10).all(-1)
    credited=(a>1e-10)&(a<=1-1.e-10)
    r=dict(acierto=ac.mean(),otro=b.mean(),delta=delta.mean(),aciertos=int((a>1-1.e-10).sum()),parciales=int(credited.sum()),
           fallos=int((a<=1e-10).sum()),dos_bien=int(both.sum()),historias=128,preguntas=256,cuatro_red=int(both.all(-1).sum()))
    assert r['aciertos']+r['parciales']+r['fallos']==256
    rng=np.random.default_rng(551194)
    ix=rng.integers(64,size=(9999,64))
    for label,z in [('acierto',ac),('delta',delta),('dos',both.mean(1))]:
        r['li_'+label],r['ls_'+label]=np.quantile(z[ix].mean(1),[.025,.975])
    return r,delta
def pvalue(d,seed):
    import math,fractions
    vals=[fractions.Fraction(float(x)).limit_denominator(10000)for x in d]
    scale=math.lcm(*[v.denominator for v in vals])
    if scale<=100 and np.allclose(d,np.array(list(map(float,vals))),atol=1.e-12,rtol=0.):
        x=np.rint(d*scale).astype(int);cut=abs(x.sum())
        if cut==0:return 1.,'exacto'
        h=np.ones(1)
        for i in np.abs(x):
            if i:h=.5*(np.pad(h,(2*i,0))+np.pad(h,(0,2*i)))
        return h[np.abs(np.arange(len(h))-len(h)//2)>=cut].sum(),'exacto'
    rng=np.random.default_rng(seed+90423)
    count=1
    for i in range(200):
        b=rng.integers(2,size=(999 if i==0 else 1000,len(d)),dtype='int8')*2-1
        count+=np.count_nonzero(abs((b*d).sum(-1))>=abs(d.sum())-1.e-10)
    return count/200000.,'MC199999'
def analyze(seed,y,key,s,z,bits):
    q=s[:,:,:,2,:].astype(float)
    obs=selection(q)
    ideal=np.broadcast_to(np.eye(8)[key][:,None],obs.shape)
    actual=ideal.astype(bool)
    post=(obs*ideal).sum(-1)
    ctrl=dict(semilla=seed,redes=len(q),preguntas=post.size,clave=post.mean(),estrictas=(post==1).sum(),sin_actividad=(q.max(-1)==0).sum(),
          empates=((q.max(-1,keepdims=True)==q).sum(-1)>1).sum(),previa_centro_sin_disp=(z[...,0,166:678].sum((-1,-2))==0).sum())
    same=(bits[:,0]==bits[:,1]).all(-1)
    assert (same.sum(-1)==4).all()
    fixed=np.where(same)[1].reshape(-1,4)
    other=np.where(~same)[1].reshape(-1,4)
    rows=[];main=[];pairs=[]
    def record(vec,signal,window,method,query,primary=False):
        result,d=metrics(vec,y,key)
        meta=dict(semilla=seed,senal=signal,intervalo=window,metodo=method,consulta=query)
        r=dict(**meta,**result)
        rows.append(r)
        if primary:
            p,kind=pvalue(d,seed)
            main.append(dict(**r,p=p,tipo_p=kind))
    q1=q.copy()
    q1[actual]=-np.inf
    record(selection(q1),'disparos','nativa','excluir_pregunta','ideal')
    record(selection(q),'disparos','nativa','maximo','ninguna')
    r=np.random.default_rng(seed+847787).permutation(8)
    for i,k in enumerate(['disparos','Vd','ga']):
        x=z[:,:,:,i,:].astype(float)
        for label,v in [('completa',x),('previa',x[...,:150]),('previa_comun',x[...,:246]),
                        ('solo_espera',x[...,694:]),('desplazada',stress(x,other)),('entrada',x[...,150:694])]:
            u=matrix(v)[0]
            m=matrix(v[:,:,r])[0]
            assert np.allclose(m,u[:,:,r][:,:,:,r])
            for typ in ['conjunta','local']:
                W=pair(u,typ);P=pair(m,typ)
                assert np.allclose(W[:,:,r][:,:,:,r],P)
                assert np.allclose(W.sum(-1),1)
                score=np.take_along_axis(W,y[...,None],axis=-1)[...,0]
                pairs.append(dict(semilla=seed,senal=k,intervalo=label,metodo=typ,pares_ponderados=score.mean(),
                         correctas_estrictas=int((score==1).sum()),cuatro=int((score==1).all(-1).sum()),total=score.size,historias=128))
                for title,Q in [('observada',obs),('ideal',ideal),('sin_pregunta',np.full_like(obs,1/8))]:
                    record(Q@W,k,label,typ,title,k=='Vd' and label=='completa' and title=='observada')
    return rows,main,pairs,ctrl
def check():
    rng=np.random.default_rng(8152026)
    m=rng.integers(len(PAIRS),size=(64,2))
    t=PAIRS[m]
    for k in ['conjunta','local']:
        assert np.array_equal(pair(t,k),t)
        assert np.allclose(pair(t*0,k),(1-np.eye(8))/7)
    a=np.stack([[PAIRS[0],PAIRS[-1]]]*64)
    assert pvalue(np.ones(64),0)==(2.**-63,'exacto') and pvalue(np.zeros(64),0)==(1.,'exacto')
    q=np.tile([[0,1]],(64,1))
    v,d=metrics(np.eye(8)[q][:,None]@a,a.argmax(-1),q)
    assert v['acierto']==1 and v['dos_bien']==128
    print('Comprobadas 105 posibilidades, empates y regla de contraste.')
def run(root,out):
    tests=[];rows=[];pairs=[];ctrl=[]
    for seed in [94000,95000]:
        v,t,u,w=analyze(seed,*read(root,seed))
        tests+=t;rows+=v;pairs+=u;ctrl.append(w)
    p=pd.DataFrame(tests)
    assert len(p)==4
    a=p.p.to_numpy();ix=np.argsort(a)
    p['holm4']=np.minimum(1,np.maximum.accumulate(a[ix]*(4-np.arange(4)))[np.argsort(ix)])
    for tag,q in [('primarias',p),('resultados',rows),('cuatro',pairs),('control',ctrl)]:
        save(out,'ocho_'+tag,q)
    print(p.round(7).to_string(index=False),flush=True)
    print(pd.DataFrame(ctrl).to_string(index=False))
if __name__=='__main__':
    check()
    if sys.argv[1:]!=['control']:run(*map(Path,sys.argv[1:]))
