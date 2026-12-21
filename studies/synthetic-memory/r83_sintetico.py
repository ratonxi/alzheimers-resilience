"""Experimento sintético sobre recuperación de pares. Solo numpy y torch, sin entradas externas."""
import hashlib
from pathlib import Path
import time
import numpy as np
import torch

M = 24
N = 8
H = 16
Q = 8
STEPS = 24
CUE = 12
SG = 1 - 2*((np.arange(H)[:,None]>>np.arange(4)[None,:])&1)
def require(cond, msg):
    if not cond:
        raise ValueError(msg)

def design(seed):
    """El único bloque con identidad de la respuesta es el de construcción de la tarea."""
    r = np.random.default_rng(seed)
    perm = r.permutation(8)
    def flank():
        j = r.permutation(4)
        u = r.choice([-1,1],4)
        v = np.array([1,1,-1,-1])[j]
        s = np.array([1,-1,1,-1])[j]
        return np.stack((u,u*v,u*s,u*v*s),1)
    f, l = flank(), flank()
    u = r.choice([-1,1],8)
    s = r.permutation([1,1,1,1,-1,-1,-1,-1])
    order = np.stack([r.permutation(np.flatnonzero(s==j)) for j in (1,-1)])
    out = []
    for ne in (1,2):
        m = np.ones(8,int)
        m[order[:,:ne].ravel()] = -1
        z = np.stack((u,u*m,u*s,u*m*s),1)
        v = np.empty((16,16,4),int)
        v[:,:4] = f
        v[:,4:12] = SG[:,None,:]*z[None,:,:]
        v[:,12:] = l
        a = (v[:,:,None,:,None]*np.array([1,-1,-1,1])[None,None,:,None,None]*
              np.array([1,-1])[None,None,None,None,:]).reshape(16,64,8)
        out.append((a[:,:,perm]>0).astype(np.int8))
    groups = perm//4
    alt = ((groups[:,None]==groups[None,:])&((perm[:,None]//2)!=(perm[None,:]//2)))
    inv = np.argsort(perm)[perm^1]
    polarity = SG[:,0::2]*SG[:,1::2]
    true = np.argsort(perm)[perm[None,:]^2^(polarity[:,groups]<0).astype(int)]
    rival = inv[true]
    return np.stack(out), alt, true, rival, inv

def certify(z, deep=False):
    a, ab, t, f, iv = z
    require(a.shape==(2,16,64,8) and np.all(a.sum(2)==32) and np.all(a.sum(3)==4),'carga')
    require(np.all(np.arange(64)@a==1008),'centro')
    edge = a[:,:,[*range(16),*range(48,64)]]
    require(np.all(edge==edge[:1,:1]),'bordes')
    g = a.swapaxes(-1,-2)@a
    require(np.all(np.sort(g[0])==[0,12,16,16,16,16,20,32]) and
            np.all(np.sort(g[1])==[0,16,16,16,16,16,16,32]),'solapamiento')
    j,k = np.indices(t.shape)
    require(np.all(g[0,j,k,t]==20) and np.all(g[0,j,k,f]==12) and
            np.all(g[0,j,k,iv[k]]==0) and np.all(t[j,t]==k),'objetivos')
    require(np.all(ab[k,t]) and np.all(ab[k,f]) and np.all(ab.sum(1)==2),'dupla')
    if deep:
        for i in range(8):
            m = np.flatnonzero(ab[i])
            for seq in a:
                rows = [sorted(b.tobytes() for b in seq[t[:,i]==dest,:,i]) for dest in m]
                require(len(rows[0])==8 and rows[0]==rows[1], 'marginal')
    return z


def randoms(seed):
    r = np.random.default_rng(seed+670001)
    def u(*shape):
        return r.random(shape,dtype=np.float32)
    def noise(*shape):
        return r.standard_normal(shape,dtype=np.float32)
    return (.70+.08*(u(8,M)-.5), .60+.08*(u(8,M)-.5),
            u(64,8,M),u(64,8,M),u(8,M,8,M)<.32,
            (.24+.015*noise(1,8,1)+.035*noise(1,8,M)).clip(.08,.40),
            .014*noise(STEPS,8,8,1)+.026*noise(STEPS,8,8,M),u(STEPS,8,8,M))

def convert(arrs,device):
    return [torch.as_tensor(np.stack(k),device=device) for k in zip(*arrs)]

def learn(a,pre,post,aa,bb,links,other=None):
    b=a.shape[0]
    def act(s,p,a):
        p=p[:,None,None,None]
        return ((s[:,None,None]<(.05+a[...,None]*p)).float()-(.05+.5*p)).flatten(-2)
    u=act(aa,pre,a if other is None else other)
    v=act(bb,post,a)
    w=torch.exp(torch.arange(-63,1,dtype=torch.float32,device=a.device)*(16./900.))
    w=w/w.sum()
    # Tensor en orden grupo de entrada, unidad de entrada, grupo de relevo, unidad de relevo
    cov=(u.transpose(-2,-1)@(v*w[:,None])).reshape(b,2,16,8,M,8,M)
    wd=(4.*cov).relu()*links[:,None,None]
    wd=wd.sum(-3)*float(1.70/(M*.32))
    off=(1.-torch.eye(8,device=a.device))[:,:,None]
    return wd*off

MIX=(0.,.125,.25,.375,.5)
PANELS=('pura','mayoria_875','mayoria_750','mayoria_625','ambigua','equilibrada','ortogonal')
def orthogonal(seed,a):
    rng=np.random.default_rng(seed+480000)
    mult=np.stack([rng.permutation([1,-1]*8)for _ in range(8)]).T
    steps=(mult[:,None,:]*np.array([1,1,-1,-1])[None,:,None]).reshape(64,8)
    z=(steps>0).astype(np.int8)
    require(np.all(z.sum(0)==32) and np.all(np.arange(64)@z==1008),'nueva clave')
    require(np.all(z.T@a==16),'ortogonalidad')
    return z
def inputs(seed):
    a,_,t,r,i=certify(design(seed),True)
    require(np.array_equal(t[:,i],r),'opuestas')
    return a,i,orthogonal(seed,a)
def count(seeds,dev):
    a,inv,alt=convert([inputs(int(i))for i in seeds],dev)
    pars=convert([randoms(int(i))for i in seeds],dev)
    F=learn(a,*pars[:5])
    y=F[:,0]
    opposite=y.gather(2,inv[:,None,:,None,None].expand_as(y))
    W=learn(a,*pars[:5],other=alt[:,None,None].expand_as(a))[:,0]
    features=torch.stack([(1.-p)*y+p*opposite for p in MIX]+[F[:,1],W],1)
    co=features[:,4]
    require(bool(torch.equal(co,co.gather(2,inv[:,None,:,None,None].expand_as(co)))),'mezcla simétrica')
    th,eps,u=pars[5:]
    outs=[]
    for j in (0,CUE):
        v=0.
        f=torch.zeros_like(features[...,:1])
        values=0
        for t in range(j,j+CUE):
            drive=features+.36*f-.90*f.mean(-2,keepdim=True)
            v=.65*v+.35*(drive+eps[:,t,None,None])
            x=((v-th[:,None,None])*5.).clamp_(0.,.92)
            values=values+(x>u[:,t,None,None]).sum(-1,dtype=torch.int32)
            f=.45*f+.55*x.mean(-1,keepdim=True)
        outs.append(values)
    arr=torch.stack(outs,2).detach().cpu().numpy()
    require(np.all((arr>=0)&(arr<=CUE*M)),'enteros')
    return arr.astype(np.uint16)

def scores(x):
    first=x[:,:,0].astype(np.int16)
    last=x[:,:,1].astype(np.int16)
    def calc(m):
        best=m.argmax(-1)
        z=np.partition(m,6,axis=-1)
        return best,z[...,-1]-z[...,-2]
    i,a=calc(first)
    j,b=calc(last)
    return (i,a),calc(first+last),(i,(i==j)*np.minimum(a,b))
def select_cuts(x):
    require(len(x)==256 and x.shape[1:]==(7,2,16,8,8),'tanda')
    cut=[]
    # Ambos controles por separado. Igualdad incluida en respuesta. Enteros, sin interpolar cuantiles.
    for _,v in scores(x[:,4:6]):
        level=1
        for m in range(2):
            z=v[:,m].ravel()
            target=int(len(z)//20)
            limit=int(np.partition(z,len(z)-target-1)[len(z)-target-1])+1
            require((z>=limit).sum()<=target and (limit==1 or (z>=limit-1).sum()>target),'nivel')
            level=max(level,limit)
        cut.append(level)
    return cut

def block(path,start,n,dev,step,cuts):
    require(not path.exists(),'ya hay resultados')
    batches=[]
    tic=time.perf_counter()
    for i in range(0,n,step):
        batch=count(range(start+i,start+min(i+step,n)),dev)
        batches.append(batch)
        if i%128==0 or i+step>=n:
            print('Semillas',min(i+step,n),'de',n,'en',round(time.perf_counter()-tic,2),'segundos',flush=True)
    data=np.concatenate(batches,0)
    np.savez_compressed(path,seeds=np.arange(start,start+n),panels=np.array(PANELS),pulses=data,cuts=np.asarray(cuts,int),
                        torch=np.array(str(torch.__version__)),numpy=np.array(str(np.__version__)))
    print(path.name,hashlib.sha256(path.read_bytes()).hexdigest(),path.stat().st_size,flush=True)
    return data
def run(root,dev,step):
    root=Path(root)
    torch.set_num_threads(1)
    torch.set_float32_matmul_precision('highest')
    with torch.inference_mode():
        pa=root/'f1.npz'
        raw=block(pa,161000,256,dev,step,[])
        chosen=select_cuts(raw)
        key=hashlib.sha256(pa.read_bytes()+(' '.join(map(str,chosen))+'\n').encode()).hexdigest()
        print('Umbrales antes de la reserva',chosen,key,flush=True)
        block(root/'f2.npz',171000,1024,dev,step,chosen)
if __name__=='__main__':
    require(torch.cuda.is_available(),'Se requiere CUDA')
    print('GPU',torch.cuda.get_device_name(0),'torch',torch.__version__,'CUDA',torch.version.cuda,'numpy',np.__version__,flush=True)
    run('/content','cuda',16)
    print('Pico MiB',round(torch.cuda.max_memory_allocated()/2**20,2),flush=True)
