"""Segundo verificador de cargas, parejas, invariancias y concordancia GPU-CPU."""
from pathlib import Path
import hashlib,sys
import numpy as np,pandas as pd
import torch
import r8_gpu as exp
from r8_gpu_analisis import open_part
from r8_base import emit

def verify_design(d):
    # Recodificar cada tren como un entero. No usar el producto matricial original.
    act,ab,truth,rival,inv=d
    words=np.packbits(np.moveaxis(act,2,-1),-1,bitorder="little").copy().view('<u8')[...,0].tolist()
    lo=(1<<16)-1
    flank=lo|(lo<<48)
    first=[x&flank for x in words[0][0]]
    positions=list(range(8))
    if act.shape!=(2,16,64,8) or int((act.sum(-1)!=4).sum()):raise ValueError("estímulo")
    for mode,s in enumerate(words):
        for h,row in enumerate(s):
            for i,x in enumerate(row):
                if x.bit_count()!=32 or x&flank !=first[i] or sum(k for k in range(64)if x>>k&1)!=1008:
                    raise ValueError("carga o tiempos")
                cnt=[(x&v).bit_count()for v in row]
                hist=[0,12,16,16,16,16,20,32] if mode==0 else [0]+[16]*6+[32]
                if sorted(cnt)!=hist or inv[i]!=cnt.index(0):raise ValueError("pares")
                if not mode:
                    j=cnt.index(20);k=cnt.index(12)
                    if j!=truth[h,i] or k!=rival[h,i] or truth[h,j]!=i or rival[h,k]!=i:
                        raise ValueError("clave")
                    if [a for a in positions if ab[i,a]]!=sorted([j,k]):raise ValueError("opciones")
        # Para todos los ocho trenes, igualdad del multiconjunto condicionado a cada pareja del grupo.
        for i in positions:
            left,right=np.nonzero(ab[i])[0].tolist()
            for g in positions:
                # Ambas orientaciones posibles de la pareja de i. Aquí se cotejan también los trenes de terceros.
                def hist(a):return sorted(row[g] for row,dest in zip(s,truth[:,i].tolist())if dest==a)
                a=hist(left)
                if len(a)!=8 or a!=hist(right):raise ValueError("etiquetas marginales")
    return np.ascontiguousarray(act).tobytes()

def all_design(root,dest):
    rec=[]
    for part in (1,2):
        t,_=open_part(root,part)
        dig=hashlib.sha256()
        for seed in t["seeds"]:
            dig.update(verify_design(exp.design(int(seed))))
        n=len(t["seeds"])
        rec.append(dict(parte=part,arquitecturas=n,exposiciones=n*32,series=n*32*8,
            pares_dirigidos=n*32*8*7,histogramas=n*2*8*8,sha256_act=dig.hexdigest()))
        print(rec[-1],flush=True)
    emit(pd.DataFrame(rec),dest,"gpu_entradas")

def tally_np(count,truth,riv,inv):
    # count: dos tipos de estudio × 16 × 3 × brazos × 8 × 8.
    idx=np.arange(8)
    spikes=count.copy().astype(np.int64)
    spikes[...,idx,idx]=0
    truth=truth[None,:,None,None,:]
    rival=riv[None,:,None,None,:]
    maxs=spikes.max(-1)
    empty=maxs==0
    tie=(np.sort(spikes,axis=-1)[...,-2]==maxs)&~empty
    rank=np.argmax(spikes,axis=-1)
    rank[tie|empty]=-5
    ok=(rank==truth);bad=(rank!=-5)&~ok
    rev=(rank==rival);opp=(rank==inv)
    def total(t):return t.sum((1,-1))
    def double(x):
        return total(x&np.take_along_axis(x,truth,axis=-1)&(truth>idx))
    return np.stack((total(ok),total(bad),total(tie),total(empty),
            total(rev),total(opp),total(bad&~rev&~opp),double(ok),double(rev),
            total(spikes.sum(-1)),total(np.take_along_axis(spikes,truth[...,None],axis=-1)[...,0]),
            empty.all(-1).sum(1)),axis=-1)

def check_permutation(dest):
    torch.set_num_threads(1)
    rec=[]
    for seed in (121012,121455,131701,132000,133012,133047):
        rng=np.random.default_rng(seed+5555555)
        perm=rng.permutation(8);ip=np.argsort(perm)
        a,b,t,r,i=exp.design(seed)
        u,v,m,n,w,h,z,y=exp.randoms(seed)
        p0=(a[:,:,:,perm],b[perm][:,perm],ip[t[:,perm]],ip[r[:,perm]],ip[i[perm]])
        p1=(u[perm],v[perm],m[:,perm],n[:,perm],w[perm][:,:,perm],
             h[:,perm],z[:,perm][:,:,perm],y[:,perm][:,:,perm])
        verify_design(p0)
        jobs=list(range(21))
        with torch.inference_mode():
            f=exp.one([seed],'cpu',jobs,True,True)
            aa,ab,tt,rr,ii=exp.convert([p0],'cpu')
            par=exp.convert([p1],'cpu')
            pr=exp.learn(aa,*par[:5])
            sp,_=exp.retrieve(pr,ab,*par[5:],jobs)
            cnt=exp.get_counts(sp,tt,rr,ii)[0].numpy()
        orig=f['pulses'][0]
        np.testing.assert_array_equal(tally_np(orig,t,r,i),f["counts"][0])
        np.testing.assert_array_equal(tally_np(sp[0].numpy(),*p0[2:]),cnt)
        dp=np.abs(pr[0].numpy()-f['projection'][0][:,:,perm][:,:,:,perm])
        ds=np.abs(sp[0].numpy()-orig[...,perm,:][...,perm])
        dc=np.abs(cnt-f['counts'][0])
        rec.append(dict(semilla=seed,brazos=len(jobs),numeros=cnt.size,max_proyeccion=dp.max(),
             pulsos_cambiados=(ds!=0).sum(),max_pulsos=ds.max(),resumenes_cambiados=(dc!=0).sum(),max_resumen=dc.max()))
    emit(pd.DataFrame(rec),dest,'gpu_permutaciones')
    print(pd.DataFrame(rec).to_string(index=False),flush=True)

def full_compare(root,dest,cpu):
    rec=[]
    for j in (1,2):
        a,_=open_part(root,j)
        b,bh=open_part(cpu,j)
        for k in ['seeds','indices','phases','metrics']:
            np.testing.assert_array_equal(a[k],b[k])
        for k in ('counts','no_query','no_history','leader','shortlist'):
            df=a[k].astype(np.int64)-b[k]
            affected=np.any(df.reshape(len(df),-1),1)
            rec.append(dict(parte=j,control=k,entradas=df.size,diferencias=np.count_nonzero(df),
                redes=affected.sum(),error_maximo=abs(df).max(),diferencias_tardias=np.count_nonzero(df[:,:,1])if df.ndim==5 else 0,
                diferencias_de_categorias=np.count_nonzero(df[...,:4])if df.ndim==5 else 0,
                suma_absoluta=abs(df).sum(),cpu_npz=bh))
    print(pd.DataFrame(rec).drop(columns=['cpu_npz']).to_string(index=False),flush=True)
    emit(pd.DataFrame(rec),dest,'gpu_completa')

if __name__=="__main__":
    root,dest=map(Path,sys.argv[1:3])
    if len(sys.argv)>3: full_compare(root,dest,Path(sys.argv[3]))
    else:
        check_permutation(dest)
        all_design(root,dest)

