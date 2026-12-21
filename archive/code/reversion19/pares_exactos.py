"""Conteo exacto de coincidencias de al menos n−1 signos para todos los cocientes.
No se cuentan los cambios de orientación entre métodos ni los valores sin medición a ambos lados.
"""
import numpy as np
from signos_exactos import bits,guess,pop
from itertools import combinations
def supported(mask):
    return (mask&(mask-np.uint32(1)))==0
def scan(x,ok,step=36,verbose=False):
    """x es una lista de n arreglos de mediciones por método (columnas de genes).
    ok es la matriz booleana n x genes de observación de ambos lados en cada procesamiento.
    Se descarta una combinación solo si ya es imposible alcanzar n−1 signos.
    """
    n,g=ok.shape
    assert 4<=n<=30 and all(w.ndim==2 and w.shape[1]==g and len(w)>0 and np.isfinite(w).all()for w in x)
    pow2=bits(n)
    missing=(~ok.T).astype(np.uint32)@pow2
    keep=np.flatnonzero(supported(missing)).astype(np.int32)
    full=missing==0
    levels=[k for k,w in enumerate(x) if len(w)>1]
    trivial=[k for k,w in enumerate(x) if len(w)==1]
    order=sorted(levels,key=lambda k:-len(x[k]))
    x=[np.asarray(z,order='C')for z in x]
    nbasal=0;good=0
    for j in range(0,len(keep),step):
        left=keep[j:j+step];right=keep[j:]
        i1,i2=np.nonzero(left[:,None]<right[None,:])
        a,b=left[i1],right[i2]
        miss=missing[a]|missing[b]
        allow=supported(miss)
        nbasal+=len(a);good+=int(allow.sum())
        a,b,miss=a[allow],b[allow],miss[allow]
        word=np.zeros(len(a),np.uint32)
        for t,k in enumerate(order+trivial):
            bit=pow2[k]
            # Todos los métodos de un par deben asignar el mismo signo y superar la tolerancia.
            for j0,s in enumerate(x[k]):
                d=s[a]-s[b]
                if j0==0:
                    up=d>1.e-10
                    low=d< -1.e-10
                else:
                    up&=d>1.e-10;low&=d< -1.e-10
            miss|=bit*(~(up|low))
            word|=bit*up
            if (t<len(order)and t%3==2) or t==len(order)-1 or t==n-1:
                take=supported(miss)
                if not take.all():a,b,miss,word=a[take],b[take],miss[take],word[take]
                if not len(a):break
        if verbose and j%(step*50)==0:print('avance',j,len(keep),nbasal,good,flush=True)
        if len(a):yield a,b,miss,word&~miss,full[a]&full[b]
    assert nbasal==len(keep)*(len(keep)-1)//2
def allpairs(x,ok,step=36,verbose=False):
    n,g=ok.shape
    total=1<<n;size=total//2
    codefull=np.zeros(size,bool)
    onemiss=np.zeros(size,np.uint8)
    # Marca 1 para una comparación válida con un solo desacuerdo o dato ausente.
    # Marca 2 adicional si los dos genes tienen cobertura estricta completa.
    evidence=[];possible=0;perfect=0
    for a,b,miss,word,both in scan(x,ok,step,verbose):
        perfect+=int((miss==0).sum())
        possible+=len(miss)
        mask=miss==0
        assert np.all(both[mask])
        codefull[guess(word[mask],n)]=True
        vac=~mask
        for w in [word[vac],word[vac]^miss[vac]]:
            idx=guess(w,n)
            onemiss[idx]|=1
            onemiss[idx[both[vac]]]|=2
        k=pop(word)
        rev=n-vac.astype(np.uint8)-k
        for i in np.flatnonzero(np.maximum(k,rev)>=n-1):
            # Se orienta el cociente para que disminuya.
            left,right=(b[i],a[i]) if k[i]>rev[i] else (a[i],b[i])
            evidence.append((int(left),int(right),int(max(k[i],rev[i])),bool(both[i])))
    # Un signo fijo equivale, por simetría bilateral, a su complementario.
    fixed=np.flatnonzero(codefull).astype(np.uint32)
    ok28=len(fixed)*2
    onemiss[fixed]=3
    for val in bits(n):onemiss[guess(fixed^val,n)]=3
    tally=(np.bincount(onemiss,minlength=4)*2).tolist()
    assert sum(tally)==total and tally[2]==0
    eligible=int(ok.all(axis=0).sum())
    counts=dict(genes=g,pares=g*(g-1)//2,genes_ambos=eligible,pares_ambos=eligible*(eligible-1)//2,informativos27=possible,informativos28=perfect,
                nulos28=ok28,nulos27=total-tally[0],nulos27_ambos=tally[3],total=total)
    return counts,sorted(evidence)
def brute(x,ok):
    n,g=ok.shape;total=1<<n
    orient=(np.arange(total)[:,None]&bits(n)[None,:])>0
    seen=np.zeros((total,3),bool)
    possible=perfect=0
    evidence=[]
    for i,j in combinations(range(g),2):
        hit=np.zeros(n,int)
        for k,r in enumerate(x):
            if ok[k,i]and ok[k,j]:
                if np.all(r[:,i]-r[:,j]>1.e-10):hit[k]=1
                if np.all(r[:,i]-r[:,j]< -1.e-10):hit[k]=-1
        strict=bool(ok[:,[i,j]].all())
        possible+=int(np.sum(hit!=0)>=n-1);perfect+=int(np.sum(hit!=0)==n)
        e=(2*orient-1)*hit
        pos=np.sum(e>0,axis=1);neg=np.sum(e<0,axis=1)
        high=np.maximum(pos,neg)
        seen[:,0]|=high==n
        seen[:,1]|=high>=n-1
        if strict:seen[:,2]|=high>=n-1
        if high[0]>=n-1:
            a,b=(i,j)if pos[0]>neg[0]else(j,i)
            evidence.append((a,b,int(high[0]),strict))
    return (possible,perfect,*seen.sum(axis=0).tolist()),sorted(evidence)
def proofs():
    rng=np.random.default_rng(385443)
    tested=0
    for n in range(4,11):
        for j in range(10):
            g=14
            m=rng.normal(size=(n,g))
            x=[u+rng.normal(scale=.21,size=(1+(i+j)%3,g))for i,u in enumerate(m)]
            if j%2==0:x=[np.round(a*2)for a in x]
            if j%3==1:x[-1]=x[-1][:1]
            ok=rng.random((n,g))>(j%3)*.06
            c,e=allpairs(x,ok,step=5)
            b,z=brute(x,ok)
            assert e==z and b==tuple(c[w]for w in ['informativos27','informativos28','nulos28','nulos27','nulos27_ambos'])
            tested+=1
    print('pruebas pares',tested,flush=True)
if __name__=='__main__':proofs()
