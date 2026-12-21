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
STEPS = 36
CUE = 12
PICK = (0.035, 0.07, 0.14, 0.28)
ARMS = ('opciones', 'suma', 'amplitud', 'clave', 'internas')
MODES = ('ninguno',) + tuple(a for a in ARMS for _ in PICK)
AMPS = (0.,) + PICK * len(ARMS)
FIELDS = ('bien', 'mal', 'empate', 'silencio', 'rival', 'inverso', 'fuera',
          'dobles', 'inversion_doble', 'total_pulsos', 'pulsos_objetivo', 'sin_respuesta_total')
PHASES = ('durante', 'tardia', 'cola')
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

def options(proj,hidden,ab,mask,schemes):
    weights=torch.zeros((len(schemes),5),device=proj.device)
    for i,ix in enumerate(schemes):
        if ix:
            weights[i,(ix-1)//4]=AMPS[ix]
    unit=weights.T[...,None,None,None]
    # Todas las amplificaciones se aplican al relevo, salvo la que multiplica la entrada
    know=ab[:,None,None,None,...,None].float()
    pulse=(unit[0]*know+(unit[1]*(2./7.)+unit[2])*mask+unit[4]*hidden.unsqueeze(3))
    return pulse, 1.+unit[3]*2.

def gate(proj,ab,mask,schemes):
    # Sin acceso a los nombres de los objetivos. Desempatar solo por el orden físico.
    z=proj.mean(-1).masked_fill(mask[...,0]==0.,-1.)
    order=torch.argsort(z,dim=-1,descending=True,stable=True)
    choice=torch.zeros_like(z).scatter_(-1,order[...,:2],1.).unsqueeze(-1)
    return options(proj,choice,ab,mask,schemes),choice

def retrieve(proj,ab,thr,noise,unif,schemes,skip=False):
    # b, historia real o control, 16 exposiciones, brazo, pregunta, grupo, relevo
    dev=proj.device
    mask=(1.-torch.eye(8,device=dev))[:,:,None]
    (aux,boost),choice=gate(proj,ab,mask,schemes)
    stimulus=proj.unsqueeze(3)*boost
    if skip:
        stimulus=torch.zeros_like(stimulus)
    bound=thr[:,None,None,None]
    def step(v,rate,t,stim,support):
        # El relevo y la lectura son poblaciones distintas. Solo se observan disparos de la segunda.
        drive=stim+support+.36*rate-.90*rate.mean(-2,keepdim=True)
        v=.65*v+.35*(drive+noise[:,t,None,None,None])
        x=((v-bound)*5.).clamp_(0.,.92)
        signal=(x>unif[:,t,None,None,None]).float()
        rate=.45*rate+.55*x.mean(-1,keepdim=True)
        return v,rate,signal.sum(-1)
    v=total=0.
    rate=torch.zeros_like(stimulus[...,:1])
    for t in range(CUE):
        v,rate,c=step(v,rate,t,stimulus,aux)
        total=total+c
    rows=[total]
    for tail in (0.,.10):
        w,f,count=v,rate,0.
        for t in range(CUE,STEPS):
            w,f,c=step(w,f,t,0.,aux*tail)
            if t>=CUE+8:
                count=count+c
        rows.append(count)
    return torch.stack(rows,3),choice

def get_counts(c,truth,rival,inv):
    # b, condición, historia, ventana, brazo, pregunta, candidato
    dev=c.device
    x=c*(1.-torch.eye(8,device=dev))
    z=x.amax(-1)
    choice=(x==z[...,None])&(z[...,None]>0.)
    unique=(choice.sum(-1)==1)
    pred=torch.where(unique,choice.float().argmax(-1),-1)
    target=truth[:,None,:,None,None,:].expand_as(pred)
    yes=(pred==target)
    opp=(pred==rival[:,None,:,None,None,:])
    other=(pred==inv[:,None,None,None,None,:])
    bad=unique & ~yes
    def tally(w):
        return w.int().sum((2,-1))
    def both(w):
        return tally(w&w.gather(-1,target))//2
    ans=x.gather(-1,target[...,None]).squeeze(-1)
    return torch.stack([tally(yes),tally(bad),tally((z>0)&~unique),tally(z==0),
                        tally(opp),tally(other),tally(bad&~opp&~other),both(yes),both(opp),
                        tally(x.sum(-1)),tally(ans),(z==0).all(-1).int().sum(2)],-1).int()

def one(seeds,device,schemes,controls=False,full=False):
    a,ab,truth,rival,inv=convert([certify(design(i)) for i in seeds],device)
    pars=convert([randoms(i) for i in seeds],device)
    proj=learn(a,*pars[:5])
    def run(w,skip=False):
        spikes,active=retrieve(w,ab,*pars[5:],schemes,skip)
        counts=get_counts(spikes,truth,rival,inv)
        if full:
            return counts,active,spikes
        return counts,active,None
    cnt,active,sp=run(proj)
    def ix(t):
        return t[:,None,:,:,None].expand(*proj.shape[:4],1)
    out={}
    def add(key,v):
        out[key]=v.detach().cpu().numpy()
    add('counts',cnt)
    gather=proj.mean(-1)
    mark=active[...,0].gather(-1,ix(truth))
    add('shortlist',mark.int().sum((2,3,4)).int())
    comp=gather.gather(-1,ix(truth))
    add('leader',((comp>=gather.amax(-1,keepdim=True))&
                  ((gather==comp).sum(-1,keepdim=True)==1)).int().sum((2,3,4)).int())
    if controls:
        # El control sin clave conserva el conocimiento de a quién se iba a preguntar en el observador.
        add('no_query',run(proj,True)[0])
        # Media de todas las exposiciones de la misma arquitectura. Ningún acceso a cuál se interroga.
        add('no_history',run(proj.mean(2,keepdim=True).expand_as(proj))[0])
    if full:
        add('projection',proj)
        add('pulses',sp)
    return out

def validate(r):
    for name in ('counts','no_query','no_history'):
        if name not in r:
            continue
        x=r[name]
        require(np.all(x>=0) and np.all(x[...,:4].sum(-1)==128),'denominadores')
        require(np.array_equal(x[...,4:7].sum(-1),x[...,1]),'categorías')
        require(np.all(x[...,7]*2<=x[...,0]) and np.all(x[...,8]*2<=x[...,4]),'pares')
        require(np.all(x[...,10]<=x[...,9]) and np.all(x[...,11]<=16),'pulsos')
        if name=='no_history':
            require(np.all(x[...,0]==x[...,4]),'sin memoria de la historia')
    if 'leader' in r:
        require(np.all(r['leader']<=r['shortlist']) and np.max(r['shortlist'])<=128,'dos mejores')

def batch(lo,n,device,schemes,step,extra):
    bl=[]
    t=time.perf_counter()
    for i in range(lo,lo+n,step):
        batch_ids=list(range(i,min(lo+n,i+step)))
        out=one(batch_ids,device,schemes,controls=extra)
        validate(out)
        bl.append(out)
        if (i-lo)%128==0 or i+step>=lo+n:
            print('Semillas procesadas',i+len(batch_ids)-lo,'de',n,'s',round(time.perf_counter()-t,2),flush=True)
    return {k:np.concatenate([x[k] for x in bl])for k in bl[0]}

def run_part(path,lo,n,device,schemes,step=8,extra=False):
    path=Path(path)
    require(not path.exists(),'ya existe '+str(path))
    t=batch(int(lo),int(n),device,schemes,step,extra)
    kw=dict(seeds=np.arange(lo,lo+n),indices=np.array(schemes),metrics=np.array(FIELDS),
            phases=np.array(PHASES),numpy=np.array(str(np.__version__)),torch=np.array(str(torch.__version__)))
    np.savez_compressed(path,**kw,**t)
    print(path.name,hashlib.sha256(path.read_bytes()).hexdigest(),path.stat().st_size,flush=True)

def campaign(stage,selected=()):
    require(torch.cuda.is_available(),'Se requiere CUDA para la tanda principal')
    print('GPU',torch.cuda.get_device_name(0),'torch',torch.__version__,'CUDA',torch.version.cuda,'numpy',np.__version__,flush=True)
    torch.set_float32_matmul_precision('highest')
    torch.set_num_threads(1)
    with torch.inference_mode():
        if stage==1:
            run_part('/content/g1.npz',121000,512,'cuda',list(range(21)),8,True)
        elif stage==2:
            require(len(selected)==5 and all(int(v)==0 or MODES[v]==a for a,v in zip(ARMS,selected)),'selección')
            run_part('/content/g2.npz',131000,2048,'cuda',[0,*selected],16,True)
        else:
            raise ValueError('etapa')
        print('Pico MiB',round(torch.cuda.max_memory_allocated()/2**20,2),flush=True)

def select(path):
    with np.load(path,allow_pickle=False)as f:
        require(np.array_equal(f['seeds'],np.arange(121000,121512)) and np.array_equal(f['indices'],np.arange(21)),'entrada del selector')
        n=f['counts'][:,:,1].astype(np.int64)
    k=(n[...,0]-n[...,1]).sum(0)
    s=k[0]-k[1]
    sel=[]
    for i in range(5):
        allowed=[0,*range(1+i*4,5+i*4)]
        sel.append(int(max(allowed,key=lambda j:s[j])))
    return sel

def both_parts():
    campaign(1)
    path=Path('/content/g1.npz')
    chosen=select(path)
    line=' '.join(map(str,chosen))+'\n'
    key=hashlib.sha256(path.read_bytes()+line.encode('ascii')).hexdigest()
    print('Elección prefijada antes de la parte reservada',line.strip(),key,flush=True)
    campaign(2,chosen)

if __name__=='__main__':
    both_parts()

