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
STEPS = 56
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

def learn(a,pre,post,aa,bb,links):
    b=a.shape[0]
    def act(s,p):
        p=p[:,None,None,None]
        return ((s[:,None,None]<(.05+a[...,None]*p)).float()-(.05+.5*p)).flatten(-2)
    u=act(aa,pre)
    v=act(bb,post)
    w=torch.exp(torch.arange(-63,1,dtype=torch.float32,device=a.device)*(16./900.))
    w=w/w.sum()
    # Tensor en orden grupo de entrada, unidad de entrada, grupo de relevo, unidad de relevo
    cov=(u.transpose(-2,-1)@(v*w[:,None])).reshape(b,2,16,8,M,8,M)
    wd=(4.*cov).relu()*links[:,None,None]
    wd=wd.sum(-3)*float(1.70/(M*.32))
    off=(1.-torch.eye(8,device=a.device))[:,:,None]
    return wd*off

LAGS=(0,4,8,16,32)
PULSE=(0.10,0.18,0.26,0.34,0.50)
KEYS=(0.2,0.4,0.6,0.8,1.0)
GRID=((0.,0.),)+tuple((p,0.)for p in PULSE)+tuple((0.,k)for k in KEYS)+tuple((p,0.2)for p in PULSE)
FAMILIES=((0,1,2,3,4,5),(0,6,7,8,9,10),(6,11,12,13,14,15))
FIXED=[0,3,6,13,10]
NAMES=('bien','error','empate','silencio','rival','fuera','doble','doble_invertida',
       'gemela','gemela_invertida','cualquiera','pulsos','destino','misma_respuesta_gemelas',
       'sin_senal_en_destino')
CATCH=('eleccion','empate','silencio','pulsos')
def twin_data(seed):
    a,b,t,r,iv=certify(design(seed),True)
    h=np.arange(16)[:,None]
    q=np.arange(8)[None,:]
    # Elegir la única columna que hay que invertir para intercambiar la respuesta sin cambiar la pregunta.
    cands=np.array([1,2,4,8])
    bb=a[:,:,16:48]
    changed=(bb[0,cands,0]!=bb[0,0,0])
    dx=changed[:,np.argmax(b,axis=1)]
    require(np.all(dx.sum(0)==1),'una columna')
    twin=h^cands[dx.argmax(0)][None,:]
    require(np.all(twin[twin,q]==h) and np.all(t[twin,q]==r) and np.all(r[twin,q]==t),'involución')
    # Todos los demás trenes idénticos y exactamente los dos de las opciones invertidos.
    for j in range(8):
        require(np.array_equal(bb[:,twin[:,j]],bb^b[j].astype(np.int8)),'intervención en el estudio')
    return a,t,r,twin

def align(v,mate):
    # v: red, aprendizaje, historia, pregunta, relevo, unidad
    i=mate[:,None,:,:,None,None].expand_as(v)
    return torch.gather(v,2,i)

def readout(v):
    # red, modo de estudio, historia, intervención, consulta, destino
    count=v.to(torch.int32)
    count=count*(1-torch.eye(8,device=count.device,dtype=torch.int32))
    mx,ix=torch.max(count,dim=-1)
    one=((count==mx[...,None]).sum(-1)==1)
    empty=mx==0
    return count,ix,one,empty,(~empty&~one)
def answer(v,t,r,mate):
    count,ix,one,empty,tie=readout(v)
    expected=t[:,None,:,None,:].expand_as(ix)
    ok=(ix==expected)&one
    bad=(ix!=expected)&one
    opposite=(ix==r[:,None,:,None,:])&one
    def total(u):return u.sum((2,4),dtype=torch.int32)
    def reciprocal(u):return total(u&u.gather(-1,expected))//2
    m=mate[:,None,:,None,:].expand_as(ix)
    def paired(u):return total(u&u.gather(2,m))//2
    paired_same=total(one&one.gather(2,m)&(ix==ix.gather(2,m)))//2
    dest=count.gather(-1,expected[...,None]).squeeze(-1)
    return torch.stack([total(ok),total(bad),total(tie),total(empty),
                   total(opposite),total(bad&~opposite),reciprocal(ok),reciprocal(opposite),
                   paired(ok),paired(opposite),total(one),total(count.sum(-1)),total(dest),
                   paired_same,total(dest==0)],-1).int()
def catch_result(v):
    count,_,one,empty,tie=readout(v)
    def total(u):return u[:,0,0].sum(-1,dtype=torch.int32)
    return torch.stack([total(one),total(tie),total(empty),total(count.sum(-1))],-1)
def mix_one(seeds,device,which,swaps):
    a,t,r,mate=convert([twin_data(int(i))for i in seeds],device)
    pars=convert([randoms(int(i))for i in seeds],device)
    proj=learn(a,*pars[:5])
    thr,noise,unif=pars[5:]
    bound=thr[:,None,None,None]
    def zeros(w):
        return torch.zeros_like(w),torch.zeros_like(w[...,:1])
    def step(v,rate,t,stim):
        drive=stim+.36*rate-.90*rate.mean(-2,keepdim=True)
        v=.65*v+.35*(drive+noise[:,t,None,None,None])
        x=((v-bound)*5.).clamp_(0.,.92)
        y=(x>unif[:,t,None,None,None]).sum(-1,dtype=torch.int32)
        rate=.45*rate+.55*x.mean(-1,keepdim=True)
        return v,rate,y
    pulse,scale=torch.tensor([GRID[k]for k in which],device=device,dtype=torch.float32).T[...,None,None,None]
    def inspect(state,weights,start):
        v,f=state
        stim=weights.unsqueeze(3)*scale+pulse
        answer_counts=0
        for j in range(CUE):
            v,f,k=step(v,f,start+j,stim if j<4 else 0.)
            answer_counts=answer_counts+k
        return answer_counts
    p=proj.unsqueeze(3)
    v,f=zeros(p)
    u,g=zeros(p[:,:1,:1])
    first=0
    for j in range(CUE):
        v,f,k=step(v,f,j,p)
        u,g,_=step(u,g,j,0.)
        first=first+k
    base=answer(first,t,r,mate).squeeze(2)
    q=0
    figs=[];false=[]
    w=align(proj,mate) if swaps else None
    for lag in LAGS:
        while q<lag:
            v,f,_=step(v,f,CUE+q,0.)
            u,g,_=step(u,g,CUE+q,0.)
            q+=1
        start=CUE+lag
        cc=inspect((u,g),torch.zeros_like(proj[:,:1,:1]),start)
        false.append(catch_result(cc))
        x=(v,f)
        cases=[(x,proj)]
        if swaps:
            other=(align(v.squeeze(3),mate).unsqueeze(3),align(f.squeeze(3),mate).unsqueeze(3))
            cases.extend([(other,proj),(x,w),(other,w)])
        rows=[]
        for state,weights in cases:
            k=inspect(state,weights,start)
            rows.append(answer(k,t,r,mate))
        figs.append(torch.stack(rows,2))
    def take(z):return z.detach().cpu().numpy()
    return dict(raw=take(torch.stack(figs,2)),catch=take(torch.stack(false,1)),first=take(base))
def judge(rec,which,swaps):
    n=len(rec['raw'])
    R=rec['raw'];C=rec['catch']
    require(R.shape==(n,2,len(LAGS),4 if swaps else 1,len(which),len(NAMES)),'forma')
    require(C.shape==(n,len(LAGS),len(which),4),'control')
    for k in ('raw','first'):
        a=rec[k]
        require(a.dtype==np.int32 and (a>=0).all() and (a[...,:4].sum(-1)==128).all(),'resultados')
        require((a[...,4]+a[...,5]==a[...,1]).all(),'errores')
        require((a[...,0]+a[...,1]==a[...,10]).all(),'elecciones')
        require((a[...,11]>=a[...,12]).all(),'pulsos')
        require(np.all(2*a[...,[6,7,8,9]]<=a[...,[0,4,0,4]]) and np.all(a[...,8]+a[...,9]+a[...,13]<=64),'pares')
    require(C.dtype==np.int32 and (C>=0).all() and (C[...,:3].sum(-1)==8).all(),'preguntas ausentes')
    for j,k in enumerate(which):
        for i,k2 in enumerate(which[:j]):
            if GRID[k][0]==GRID[k2][0]:
                require((C[:,:,j]==C[:,:,i]).all(),'invariancia de la pregunta ausente')
            if k==k2:
                require((R[...,j,:]==R[...,i,:]).all(),'repetido')
        if swaps and GRID[k][1]==0.:
            require((R[:,:,:,0,j]==R[:,:,:,2,j]).all()and(R[:,:,:,1,j]==R[:,:,:,3,j]).all(),'sustitución de pesos sin usar')
    if swaps:
        # El intercambio de ambas partes es un mero cambio de etiquetas de las historias, por pregunta.
        for x,y in ((0,3),(1,2)):
            s=R[:,:,:,x];q=R[:,:,:,y]
            require((s[...,[8,9]]==q[...,[9,8]]).all(),'inversión de las gemelas')
            require((s[...,[0,4,2,3,5,10,11,13]]==q[...,[4,0,2,3,5,10,11,13]]).all(),'intercambio por consulta')
def utility(rec):
    a=rec['raw'].astype(np.int64)
    sign=a[...,8]-a[...,9]
    return sign[:,0]-sign[:,1]-8*rec['catch'][:,:,None,:,0].astype(np.int64)
def choose(data):
    u=utility(data)[:,LAGS.index(8),0].sum(0)
    return [int(max(group,key=lambda k:u[k]))for group in FAMILIES]
def run_file(path,lo,n,step,dev,which,swaps):
    require(not path.exists(),'ya hay resultados')
    blocks=[]
    started=time.perf_counter()
    for i in range(0,n,step):
        batch=mix_one(range(lo+i,min(lo+n,lo+i+step)),dev,which,swaps)
        judge(batch,which,swaps)
        blocks.append(batch)
        if i%64==0 or i+step>=n:
            print('Semillas',min(i+step,n),'de',n,'en',round(time.perf_counter()-started,2),'segundos',flush=True)
    data={k:np.concatenate([x[k]for x in blocks])for k in blocks[0]}
    np.savez_compressed(path,seeds=np.arange(lo,lo+n),indices=np.array(which),lags=np.array(LAGS),
           names=np.array(NAMES),alerts=np.array(CATCH),torch=np.array(str(torch.__version__)),numpy=np.array(str(np.__version__)),**data)
    print(path.name,hashlib.sha256(path.read_bytes()).hexdigest(),path.stat().st_size,flush=True)
    return data
def experiment(root,dev,step):
    root=Path(root)
    torch.set_num_threads(1)
    torch.set_float32_matmul_precision('highest')
    with torch.inference_mode():
        pa=root/'e1.npz'
        data=run_file(pa,141000,256,step,dev,list(range(16)),False)
        picked=choose(data)
        key=hashlib.sha256(pa.read_bytes()+(' '.join(map(str,picked))+'\n').encode('ascii')).hexdigest()
        print('Elección antes de la reserva',picked,key,flush=True)
        run_file(root/'e2.npz',151000,1024,step,dev,FIXED+picked,True)
if __name__=='__main__':
    require(torch.cuda.is_available(),'Se requiere CUDA')
    print('GPU',torch.cuda.get_device_name(0),'torch',torch.__version__,'CUDA',torch.version.cuda,'numpy',np.__version__,flush=True)
    experiment('/content','cuda',8)
    print('Pico MiB',round(torch.cuda.max_memory_allocated()/2**20,2),flush=True)
