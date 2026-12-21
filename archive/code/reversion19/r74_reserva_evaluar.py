"""Uso de las respuestas correctas únicamente después de sellar las predicciones."""
from r74_reserva import np,pd,sys,Path,hash_array,PLAN,BATCH,name,save
from r74_congelar import take,exact
from math import comb
TRIALS=['juntas','directas']
def sign(y):return np.sign(np.where(np.abs(y)<=1e-10,0.,y))
def balanced(k,truth,y):
    # Within each architecture the four possible presentations have two assignments of each class.
    assert truth.shape==y.shape and y.shape[1]==4 and np.all(truth.sum(1)==0)
    s=sign(y)
    d=.5+.5*truth*s
    r=d.mean(1)
    rng=np.random.default_rng(20261221+len(y)+k)
    q=np.quantile(r[rng.integers(len(r),size=(19999,len(r)))].mean(1),[.025,.975])
    # Compute exact permutation distribution over six equally likely ways to place two positive labels.
    perms=np.array([[1 if (i==a or i==b)else -1 for i in range(4)]for a in range(4)for b in range(a+1,4)])
    assert len(perms)==comb(4,2)
    cut=int(abs((truth*s).sum()))
    null=np.ones(1)
    for row in (s@perms.T).astype(int):
        null=np.convolve(null,np.bincount(4+row,minlength=9)/6.)
    x=np.arange(len(null))-len(null)//2
    assert np.isclose(null.sum(),1.)and np.allclose(null,null[::-1])
    pv=float(null[np.abs(x)>=cut].sum())
    order=np.argsort(y,axis=1)
    # Sensibilidad. Usar solo la información de que hay dos positivos por red. El segundo y tercer
    # puesto pueden estar empatados. Dar el crédito esperado a cada uno en ese caso.
    mid=np.take_along_axis(y,order[:,1:2],axis=1)
    upper=(y>mid);same=(y==mid)
    prob=upper+same*((2-upper.sum(1))/same.sum(1))[:,None]
    assert np.allclose(prob.sum(1),2.)and np.min(prob)>=0 and np.max(prob)<=1
    rel=np.where(truth==1,prob,1.-prob)
    return dict(redes=len(y),historias=y.size,bien=(d==1).sum(),mal=(d==0).sum(),empates=(d==.5).sum(),
       acierto=r.mean(),li=q[0],ls=q[1],sobre=(r>.5).sum(),igual=(r==.5).sum(),bajo=(r<.5).sum(),
       p=float(exact(r-.5)),p_perm=min(1.,pv),positivos=(s>0).sum(),restringida=rel.mean(),cuatro=(r==1).sum())
def check():
    t=np.array([[1.,-1.,1.,-1.]])
    for y,acc,res,pv,p in [(t,1.,1.,1./3,1.),(t*0,.5,.5,1.,1.),(-t,0.,0.,1./3,1.),
                         (np.ones_like(t),.5,.5,1.,1.),(t.repeat(2,axis=0),1.,1.,2./36,.5)]:
        v=balanced(2,t.repeat(len(y),axis=0),y)
        assert v['acierto']==acc and np.isclose(v['restringida'],res)and np.isclose(v['p_perm'],pv)and np.isclose(v['p'],p)
    print('Comprobados puntuación, empate, permutación exacta e inversión de signo')
def main(root,out):
    f=root/'confirmacion'
    h=pd.read_csv(out/'r74_reserva_huellas.tsv',sep='\t')
    vals={(r.semilla,r.modelo):r.sha256 for r in h.itertuples()}
    assert len(vals)==len(h)==len(PLAN)*4 and h.n.eq(256).all() and set(vals)=={(s,k)for s in BATCH for k in PLAN}
    yp={}
    for (s,k),sha in vals.items():
        w=np.load(name(f,k,s),allow_pickle=False)
        assert w.shape==(64,4) and hash_array(w)==sha and np.isfinite(w).all()
        yp[s,k]=w
    correct={s:1.-2.*(take(f,s)[1]%2)for s in BATCH}
    r=[]
    for i,k in enumerate(PLAN):
        for s in BATCH+[0]:
            a,b=(correct[s],yp[s,k]) if s else (np.vstack(list(correct.values())),np.vstack([yp[seed,k]for seed in BATCH]))
            r.append(dict(semilla=s or 'conjunto',lector=k,**balanced(i,a,b)))
    t=pd.DataFrame(r)
    p=t[(t.semilla=='conjunto')&t.lector.isin(TRIALS)].copy()
    a=p.p.to_numpy();ix=np.argsort(a)
    p['holm2']=np.minimum(1,np.maximum.accumulate(a[ix]*(2-np.arange(2)))[np.argsort(ix)])
    p['tandas_sobre_azar']=[int((t.loc[t.lector.eq(k)&t.semilla.isin(BATCH),'acierto']>.5).sum())for k in p.lector]
    p['confirma']=(p.acierto>.5)&(p.holm2<.05)&(p.tandas_sobre_azar>=3)
    save(out,'reserva_resultados',t);save(out,'reserva_primarias',p)
    print(p.round(7).to_string(index=False))
if __name__=='__main__':
    check()
    if sys.argv[1:]!=['control']: main(*map(Path,sys.argv[1:]))
