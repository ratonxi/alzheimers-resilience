"""Prueba de signos simultánea. Solo requiere NumPy. Una fila por gen, una columna por par.
Hipótesis nula estricta de invariancia respecto del cambio de signo de cada columna.
El parámetro límite se expresa en unidades enteras de 2^(-n), con dos colas incluidas.
"""
import numpy as np
from itertools import combinations
from functools import lru_cache
from math import comb
from collections import Counter

@lru_cache(None)
def limites(n):
    assert 2<=n<=30
    q=np.full((n+1,n+1),1<<n,dtype=np.uint32)
    for m in range(1,n+1):
        s=0
        for k in range(m//2+1):
            s+=comb(m,k)
            q[m,k]=min(1<<n, s<<(1+n-m))
    return q
@lru_cache(None)
def bits(n):
    return np.uint32(1)<<np.arange(n,dtype=np.uint32)
POP=np.array([i.bit_count()for i in range(256)],dtype=np.uint8)
def pop(x):
    x=np.ascontiguousarray(x,dtype=np.uint32)
    if hasattr(np,'bitwise_count'):return np.bitwise_count(x)
    return POP[x.view(np.uint8).reshape(-1,4)].sum(axis=1,dtype=np.uint8).reshape(x.shape)
def encode(a,eps=1.e-10):
    assert a.ndim==2 and np.isfinite(a).all() and a.shape[1]<=30
    s=bits(a.shape[1])
    return ((a>eps).astype(np.uint32)@s),((np.abs(a)>eps).astype(np.uint32)@s)
def score(s,m,n,flips=0):
    v=pop(m)
    k=pop((s^flips)&m)
    return limites(n)[v,np.minimum(k,v-k)]
def guess(w,n):
    # La inversión total no afecta a la prueba bilateral. Guardar un solo representante.
    return np.minimum(w,w^np.uint32((1<<n)-1))
def around(x,mask,n,lim):
    """Generar, para cada fila, los escenarios compatibles con la cola exigida.
    Se ordena primero por patrón de disponibilidad. El orden de los bits es irrelevante.
    """
    assert lim<(1<<n)
    eligible=limites(n)[pop(mask),0]<=lim
    for m in np.unique(mask[eligible]):
        m=int(m)
        t=m.bit_count()
        pos=np.flatnonzero(limites(n)[t]<=lim)
        if not len(pos):continue
        c=int(pos.max())
        rows=np.flatnonzero(mask==m)
        ran=bits(n)
        used=ran[ran&m>0]; free=ran[ran&m==0]
        rot=np.array([sum(v) for j in range(c+1)for v in combinations([int(i)for i in used],j)],np.uint32)
        freecomb=np.array([0],np.uint32)
        for e in free:freecomb=np.r_[freecomb,freecomb^e]
        change=(rot[:,None]^freecomb[None,:]).ravel()
        yield np.repeat(rows,len(change)),guess((x[rows,None]^change[None,:]).ravel(),n)
def collect(x,mask,n,lim,reduce=False):
    if reduce:
        code=np.unique((mask.astype(np.uint64)<<32)|x.astype(np.uint64))
        mask=(code>>32).astype(np.uint32);x=code.astype(np.uint32)
    pts=list(around(x,mask,n,lim))
    if not pts:return np.empty(0,np.int64),np.empty(0,np.uint32)
    return tuple(np.concatenate(a)for a in zip(*pts))
def sign_proofs(data,n,lim,show=False):
    """Cada entrada es una tupla (signo,disponibilidad), las filas conservan el orden entre entradas.
    Cuenta cualquiera y todas (para un mismo gen). La primera es el cálculo principal.
    """
    points=np.zeros(1<<(n-1),bool)
    ov=np.zeros(1<<(n-1),bool)
    allgenes=set()
    counts=Counter()
    for i,(x,mask)in enumerate(data):
        if i==0:
            row,w=collect(x,mask,n,lim)
            assert np.all(score(x[row],mask[row],n,w)<=lim)
            points[w]=True
            primary=int(points.sum())*2
        else:
            assert len(x)==nx
            valid=score(x[row],mask[row],n,w)<=lim
            row,w=row[valid],w[valid]
            _,z=collect(x,mask,n,lim,True)
            points[z]=True
        nx=len(x)
        pv=score(x,mask,n)
        ids=np.flatnonzero(pv<=lim)
        if i==0:allgenes=set(ids)
        else:allgenes.intersection_update(ids)
        counts.update(ids)
        if show and i%30==0:print(i,len(w),flush=True)
    ov[w]=True
    assert set(row[w==0])==allgenes
    return dict(principal=primary,alguna=int(points.sum())*2,todas=int(ov.sum())*2),allgenes,counts
def tests(seed=7296):
    rng=np.random.default_rng(seed)
    tt=0
    for n in range(4,11):
        for i in range(5):
            mats=[rng.choice([-1,0,1],(13,n),p=[.44,.12,.44])for _ in range(3)]
            enc=[encode(b) for b in mats]
            for l in [2,4,2*(n+1)]:
                t,_,c=sign_proofs(enc,n,l)
                b=1-2*((np.arange(1<<n)[:,None]>>np.arange(n))&1)
                def simple(a):
                    m=(a!=0).sum(axis=1)
                    k=(m[:,None]-np.abs(a@b.T))//2
                    return limites(n)[m[:,None],k]<=l
                ok=np.stack([simple(a) for a in mats])
                assert (ok[0].any(0).sum(),ok.any((0,1)).sum(),ok.all(0).any(0).sum())==tuple(t.values())
                assert Counter(np.where(ok[:,:,0])[1])==c
                tt+=1
    print('pruebas frente a enumeracion',tt,flush=True)
    return tt
if __name__=='__main__':tests()
