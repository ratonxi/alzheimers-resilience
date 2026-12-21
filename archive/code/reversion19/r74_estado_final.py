"""Train only on the first batch. Use just the electrical state at the end of the wait."""
from r74_matriz import query,keys,save,design,Path,np,pd,sys,stats0,eval0,exact,tags
KEYS={'adaptacion':['w_e','d_atp','s_na'],'voltaje':['Vs','Vd'],'entrada':['ga','gn','gpv','gsst','ggirk'],
      'eficacia':['u_ee','x_ee','u_es','x_es']}
E=sum(KEYS.values(),[])
ZONES={'directas':[0],'indirectas':[2],'juntas':[0,1,2],'sondeo':[1]}
def take(folder,seed):
 cells,path=design(seed)
 out=np.zeros((64,4,4,len(E),35),float)
 seen=np.zeros((64,4),int)
 for j,k in enumerate(tags(seed)):
  start=(j%2)*32;ix=slice(start,start+32)
  with np.load(folder/f'antes_{seed}_{k}.npz',allow_pickle=False)as v:
   assert np.array_equal(v['semillas']-seed,np.arange(start,start+32))
   q=np.arange(32)[:,None,None,None];col=2*(j//2)
   assert np.array_equal(path[ix,col:col+2],v['labels'])
   for f,key in enumerate(E):
    val=v[key]
    assert val.shape==(32,400,2)
    out[ix,col:col+2,:,f,:]=val[q,cells[ix,None,:4,:],np.arange(2)[None,:,None,None]]
   seen[ix,col:col+2]+=1
 assert np.isfinite(out).all() and (seen==1).all()
 return out,path

def contrasts(v,precision=None):
    if precision is not None:v=v.round(precision)
    feats=[]
    for z in [slice(None,16),slice(16,24),slice(24,35)]:
        x=v[...,z]
        sub=np.stack([x.mean(-1),x.std(-1),*np.quantile(x,[.10,.5,.90],axis=-1)],axis=-1)
        feats.append(sub)
    f=np.stack(feats,axis=-3)
    # First difference is A-C. Second difference is B-D.
    a=f[:,:,::2,...]-f[:,:,1::2,...]
    assert a.shape==(64,4,2,3,len(E),5)
    return a

def vector(data,ids,selected):
    a=data[:,:,:,ids,:,:]
    b=np.take(a,[E.index(k)for k in selected],axis=4)
    return b.reshape(256,2,-1)
def scaled(a,b):
    s=np.sqrt(np.mean(a*a,axis=(0,1)))
    use=s>=1.e-9
    def transform(x):return np.clip(x[:,:,use]/s[use],-6.,6.)
    return transform(a),transform(b)
def gram(a,b):
    x,y=a[:,0,:],a[:,1,:]
    u,v=b[:,0,:],b[:,1,:]
    return .5*((x@u.T)*(y@v.T)+(x@v.T)*(y@u.T))
def fit(a,y,b):
    x,z=scaled(a,b)
    K=gram(x,x);s=np.trace(K)/len(K)
    assert np.array_equal(K,K.T)or np.allclose(K,K.T)
    if s==0:return np.zeros((64,4)),0
    G=gram(z,x)
    assert np.allclose(gram(z[:,::-1,:],x),G)and np.allclose(gram(z*[[-1],[1]],x),-G)
    assert np.allclose(gram(z*0,x),0.)
    beta=np.linalg.solve(K/s+np.eye(len(K)),y.ravel().astype(float))
    pred=(G/s)@beta
    assert np.isfinite(pred).all()
    return pred.reshape(64,4),x.shape[-1]
def sort_labels(y,path):
    z=np.zeros_like(y)
    z[np.arange(64)[:,None],path]=y
    return z.reshape(64,2,2)
def answers(z,key):
    v,c=eval0(z[...,None]*key)
    return v[['acierto','empates','dos','dos_mal','todas']],c
def summary(pred,truth,ask):
    y=sort_labels(pred,truth)
    ideal=np.broadcast_to([1.,-1.],(64,2,2,2))
    t,c=answers(y,ideal)
    accuracy=(np.sign(np.where(abs(pred)>1.e-10,pred,0.)*(1-2*(truth%2)))+1.)*.5
    assert np.array_equal(t.acierto,accuracy.mean(1))
    flip=.5+.5*np.sign(y[...,0]-y[...,1])
    v=pd.DataFrame(dict(estado=t.acierto,empate=t.empates,cuatro=t.todas,inversion=flip.mean(1)))
    if ask is not None:
        w,r=answers(y,ask)
        v['observada']=w.acierto;v['dos']=w.dos
    return v
def run(folder,out):
    info=[];tests=[];other=[]
    raw={}
    for seed in [88000,89000,86000,87000]:
        p=folder/('coincidencia'if seed>87000 else 'sin_orden')
        v,truth=take(p,seed)
        ask=next((keys(t)for name,w,t in query(p,seed) if name=='sola_original' and w=='lectura_tarde'),None)
        raw[seed]=(v,truth,ask)
    for k in (None,2,4,6):
        x={s:contrasts(u[0],k)for s,u in raw.items()}
        for s,t in [(88000,89000),(89000,88000),(88000,86000),(88000,87000)]:
            if k is not None and (s,t)!=(88000,89000):continue
            y=1-2*(raw[s][1]%2)
            v,truth,ask=raw[t]
            for zone,idx in ZONES.items():
                for family,cols in [('todas',E)]+(list(KEYS.items())if k is None and (s,t)==(88000,89000)else []):
                    z,d=fit(vector(x[s],idx,cols),y,vector(x[t],idx,cols))
                    scores=summary(z,truth,ask)
                    note=dict(aprende=s,evalua=t,zona=zone,familia=family,precision='completa'if k is None else str(k),variables=d)
                    res=dict(**note,**stats0(scores),p=exact(scores.estado-.5))
                    info.append(res)
                    if k is None and (s,t)==(88000,89000) and zone!='sondeo'and family=='todas':
                        tests.append(res)
                        # Fixed independent history permutation is a diagnostic only.
                        rng=np.random.default_rng(s+t+1757)
                        values=[]
                        for _ in range(9999):
                            h=rng.permuted(truth,axis=-1)
                            values.append(.5+.5*np.sign(z*(1-2*(h%2))).mean())
                        a,b=np.quantile(values,[.025,.975])
                        other.append(dict(**note,n=9999,p025=a,p975=b,media=np.mean(values)))
    p=pd.DataFrame(tests)
    assert len(p)==3
    a=p.p.to_numpy();ix=np.argsort(a)
    p['holm3']=np.minimum(1,np.maximum.accumulate(a[ix]*(3-np.arange(3)))[np.argsort(ix)])
    for tag,q in [('primarias',p),('sensibilidad',info),('permutaciones',other)]:
        save(out,'estado_final_'+tag,q)
    print(p[['aprende','evalua','zona','variables','estado','li_estado','ls_estado','inversion','observada','dos','p','holm3']].round(5).to_string(index=False),flush=True)
if __name__=='__main__':run(*map(Path,sys.argv[1:]))
