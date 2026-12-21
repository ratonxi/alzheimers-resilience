"""Independent check in physical column order. No sorting using the hidden label."""
from pathlib import Path
import numpy as np,pandas as pd,sys,itertools
def files(root,seed):
    for batch in range(4):
        k=140+(seed-88000)//100+batch
        with np.load(root/'senal'/f'senal_{seed}_{k}.npz',allow_pickle=False)as v:
            assert tuple(v['canales'])==('spikes','Vd','Vs','ga','s_na')
            x=v['datos'][:,:,2,:,:,:]
            ids=np.arange(32)+seed+32*(batch%2)
            assert np.array_equal(v['semillas'],ids)and x.shape==(32,2,4,5,1294)
        checks=[]
        for tag in ('base','q1'):
            data=pd.read_parquet(root/f'{tag}_{seed}_{k}.parquet',columns=['red','serie','ventana','n0','n1','n2','n3'])
            t=data.loc[data.ventana=='lectura_tarde'].sort_values(['red','serie'])
            assert np.array_equal(t.red,np.repeat(ids,2))and np.array_equal(t.serie,np.tile([0,1],32)+2*(batch//2))
            checks.append(t[['n0','n1','n2','n3']].values)
        query=np.stack(checks,1).reshape(32,2,2,4)
        with np.load(root/f'antes_{seed}_{k}.npz',allow_pickle=False)as v:
            bits=v['datos'].transpose(0,3,1,2)>0
        yield ids,x,query,bits
def matrix(v,remove=False):
    # Independent formula via EWMA for each group, then explicit dot product with age weights.
    t=np.arange(v.shape[-1])
    q=np.exp((t-t[-1])/900)
    h=v.reshape(-1,len(t))
    base=pd.DataFrame(h.T).ewm(alpha=1-np.exp(-1/16),adjust=False).mean().to_numpy().T
    dx=np.concatenate((np.zeros((len(h),1)),h[:,1:]-base[:,:-1]),axis=1).reshape(v.shape)
    if remove:dx-=dx.mean(-2,keepdims=True)
    return (dx*q)@dx.swapaxes(-1,-2),dx,q
def normalized(X):
    s=np.sqrt(X.diagonal(axis1=-2,axis2=-1).clip(min=0))
    scale=s[...,None]*s[...,None,:]
    return np.divide(X,scale,out=np.zeros_like(X),where=scale>0)
def selection(t):
    m=t.max(-1,keepdims=True)
    a=t>=m-1e-10
    return a/a.sum(-1,keepdims=True)
def ranked(x,global0):
    # Four unlabeled objects. For each candidate edge add the only remaining edge in the global variant.
    n=x.shape[-1];assert n==4
    q=np.full_like(x,-np.inf)
    for i,j in itertools.combinations(range(4),2):
        a,b=sorted({0,1,2,3}-{i,j})
        q[...,i,j]=q[...,j,i]=x[...,i,j]+x[...,a,b]*int(global0)
    return selection(q)
def reference(U):
    d=U[...,0,2]+U[...,1,3]-U[...,0,3]-U[...,1,2]
    return np.where(abs(d)>1e-10,np.sign(d),0.)
def order0(bits):
    y=bits.astype(int)
    z=y[...,:2,:]@y[...,2:,:].swapaxes(-1,-2)
    assert np.all(np.sort(z,axis=-1)==[6,10])and np.all(z.sum(-2)==16)
    return np.argmax(z,-1)+2
def report(h,idx):
    # Equal weight to each architecture. Each has exactly four histories.
    a,b=np.unique(idx,return_counts=True)
    assert np.array_equal(b,np.full(64,4))
    z=np.array([h[idx==k].mean()for k in a])
    rng=np.random.default_rng(21675)
    lo,hi=np.quantile(z[rng.integers(64,size=(5999,64))].mean(1),[.025,.975])
    good=h>=1-1.e-10
    return dict(acierto=z.mean(),li=lo,ls=hi,correctas=good.sum(),dos=good.all(-1).sum(),sin_credito=(h<1e-10).sum(),
          empates=((h>1e-10)&~good).sum(),n=h.size,historias=len(h))
def run(root,out):
    info=[];controls=[];validation=[]
    for seed in [88000,89000]:
        all_data=list(files(root,seed))
        ids=np.repeat(np.concatenate([t[0]for t in all_data]),2)
        x,asked,stim=(np.concatenate([t[k]for t in all_data]).reshape(-1,*all_data[0][k].shape[2:])for k in (1,2,3))
        assert x.shape==(256,4,5,1294)and asked.shape==(256,2,4) and stim.shape==(256,4,32)
        y_v=x[:,:,1,:].astype(float)
        silent=x[:,:,0,150:694].sum((1,2))==0
        perm=np.random.default_rng(71+seed).permutation(4)
        mats={}
        for i,k in [(0,'disparos'),(1,'Vd'),(3,'ga')]:
            for rem in [False,True]:
                z=x[:,:,i,:].astype(float)
                m,_,_=matrix(z,rem);alt,_,_=matrix(z[:,perm,:],rem)
                assert np.allclose(m[:,perm,:][:,:,perm],alt,atol=1.e-8)
                for norm in [False,True]:
                    u=normalized(m)if norm else m
                    mats[k,rem,norm]=u
        mt=mats['Vd',False,False]
        known=reference(mt)
        q=np.sign(asked[:,:,0]-asked[:,:,1])
        oriented=known[:,None]*q
        Y=order0(stim)
        expected=1-2*(Y-2)
        assert np.all(expected[:,0]==-expected[:,1])
        validate=oriented*expected
        assert np.array_equal(known,expected[:,0])
        assert int((validate>0).sum())=={88000:490,89000:493}[seed]
        validation.append(dict(semilla=seed,correctas=int((validate>0).sum()),erroneas=int((validate<0).sum()),
            empates=int((validate==0).sum()),dos_bien=int((validate>0).all(-1).sum()),origenes_correctos=(known==expected[:,0]).sum(),
            sin_espigas_entrada=int(silent.sum()),sin_espigas_correctas=int((known[silent]==expected[silent,0]).sum()),
            etiqueta_opuesta=(known==-expected[:,0]).sum(),sincronias=int(np.sum(Y>=2))))
        m,h,w=matrix(y_v)
        a=h[:,0]-h[:,1];b=h[:,2]-h[:,3]
        val=np.sum(a*b*w,axis=1)
        assert np.allclose(val,mt[:,0,2]+mt[:,1,3]-mt[:,0,3]-mt[:,1,2])
        for ms in [-128,-73,-16,-8,0,8,16,73,128]:
            # circular shift only the second input of the already detrended trace
            d=(a*np.roll(b,ms,axis=-1)*w).sum(-1)
            controls.append(dict(semilla=seed,version='desfase',milisegundos=ms,acierto=(1+np.sign(d)*expected[:,0]).mean()/2))
        rng=np.random.default_rng(75920116+seed)
        # Cross inputs from different circuits, without carrying forward a column mapping.
        scores=[]
        for _ in range(199):
            donor=rng.permutation(len(ids))
            while np.any(ids==ids[donor]):donor=rng.permutation(len(ids))
            v=(a*b[donor]*w).sum(-1)
            scores.append((1+np.sign(v)*expected[:,0]).mean()/2)
        controls.append(dict(semilla=seed,version='otra_red',acierto=np.mean(scores),p025=np.quantile(scores,.025),p975=np.quantile(scores,.975)))
        for (k,remove,norm),u in mats.items():
            for joint,ideal in itertools.product((False,True),repeat=2):
                answers=ranked(u,joint)
                assert np.array_equal(ranked(u[:,perm,:][:,:,perm],joint),answers[:,perm,:][:,:,perm])
                incoming=selection(asked)if not ideal else np.broadcast_to(np.eye(4)[:2],asked.shape)
                prob=incoming@answers
                assert np.allclose(prob.sum(-1),1)
                credit=np.take_along_axis(prob,Y[...,None],axis=-1)[...,0]
                info.append(dict(semilla=seed,senal=k,restar_comun=remove,normalizar=norm,conjunta=joint,ideal=ideal,
                    **report(credit,ids)))
    t=pd.DataFrame(info)
    assert len(t)==96
    for name,obj in [('libre',t),('independiente',validation),('romper',controls)]:
        path=out/f'r74_{name}.tsv';tmp=path.with_suffix('.nuevo.tsv')
        pd.DataFrame(obj).to_csv(tmp,index=False,sep='\t',lineterminator='\n');tmp.replace(path)
    print(t.query('not ideal and not restar_comun and not normalizar').round(5).to_string(index=False))
    print(pd.DataFrame(validation).to_string(index=False))
if __name__=='__main__':run(*map(Path,sys.argv[1:]))
