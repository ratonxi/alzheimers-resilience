"""Cotejar y agregar el experimento de relectura. Sin entradas humanas o químicas."""
import sys
import pandas as pd
from r82_sintetico import *
from r8_gpu_analisis import uncertainty
from r8_base import emit
LABELS=('sin','global_fijo','debil','combinado_fijo','completa','global','repetida','combinado')
MODES=('intacta','actividad','pesos','ambos')
def area(t):return t[...,8]-t[...,9]
def refit(a):
    indices=[]
    for opts in FAMILIES:
        scores=[]
        for i in opts:
            v=a['raw'][:,:,2,0,i]
            correct=v[:,0,8].sum()-v[:,1,8].sum()
            wrong=v[:,0,9].sum()-v[:,1,9].sum()
            cost=8*a['catch'][:,2,i,0].sum()
            scores.append(correct-wrong-cost)
        j=opts[np.argmax(scores)]
        indices.append(j)
    require(choose(a)==indices,'selección')
    return indices
def verify(folder):
    nms=['e1.npz','e2.npz']
    hs=[]
    picks=[]
    key=None
    for j in (1,2):
        f=folder/nms[j-1]
        h=hashlib.sha256(f.read_bytes()).hexdigest()
        with np.load(f,allow_pickle=False)as v:
            a={k:v[k]for k in v.files}
        lo,n=(141000,256)if j==1 else (151000,1024)
        ix=list(range(16))if j==1 else FIXED+picks
        np.testing.assert_array_equal(a['seeds'],np.arange(lo,lo+n))
        for k,r in [('lags',LAGS),('names',NAMES),('alerts',CATCH),('indices',ix)]:
            np.testing.assert_array_equal(a[k],r)
        judge(a,ix,j==2)
        if j==1:
            picks=refit(a)
            key=hashlib.sha256(f.read_bytes()+(' '.join(map(str,picks))+'\n').encode()).hexdigest()
        print(f.name,h,picks,key,flush=True)
        meta=dict(parte=j,redes=n,sha256=h,seleccion=key,tanda=' '.join(map(str,picks)),torch=str(a['torch']),numpy=str(a['numpy']))
        yield j,n,ix,a,meta
def trials(arr):
    nr=len(arr);z=arr.sum(0)
    return dict(**dict(zip(NAMES,z)),consultas=nr*128,pares=nr*64,tasa_aciertos=z[0]/(128*nr),tasa_error=z[1]/(128*nr),
        tasa_doble=z[6]/(64*nr),sensibilidad=z[8]/(64*nr),inversion=z[9]/(64*nr),D=area(z)/(64*nr))
def summarize(root,dest):
    rec=[];util=[];primary=[];init=[];checks=[];al=[];selec=[];picks=None
    for j,n,ix,a,meta in verify(root):
        checks.append(meta)
        labels=['c'+str(i)for i in ix]if j==1 else LABELS
        raw=a['raw'];c=a['catch']
        q=utility(a)
        for t,k in enumerate(('estructura','equilibrada')):
            init.append(dict(parte=j,estudio=k,redes=n,**trials(a['first'][:,t])))
        for d,lag in enumerate(LAGS):
            for m,(label,k)in enumerate(zip(labels,ix)):
                data=dict(parte=j,espera=lag*16,metodo=label,indice=k,global_p=GRID[k][0],pista=GRID[k][1],redes=n)
                u=c[:,d,m].sum(0)
                c0=u[0]/(n*8)
                al.append(dict(**data,pruebas=n*8,**dict(zip(CATCH,u)),alarma=c0))
                for l in range(raw.shape[3]):
                    mk=dict(**data,intercambio=MODES[l])
                    prop=[]
                    for t,z in enumerate(('estructura','equilibrada')):
                        r=trials(raw[:,t,d,l,m])
                        rec.append(dict(**mk,estudio=z,**r))
                        prop.append(r['D'])
                    eff=q[:,d,l,m].mean()/64
                    require(abs(eff-(prop[0]-prop[1]-c0))<1e-10,'utilidad')
                    util.append(dict(**mk,discriminacion=prop[0],base=prop[1],falsas=c0,
                            diferencia=prop[0]-prop[1],U=eff))
        if j==1:
            picked=refit(a)
            for label,group,jx in zip(LABELS[-3:],FAMILIES,picked):
                for i in group:
                    selec.append(dict(metodo=label,indice=i,global_p=GRID[i][0],pista=GRID[i][1],
                                U=q[:,2,0,i].mean()/64,elegida=(i==jx)))
            continue
        Q=q[:,2,0]
        X=area(raw[:,0,2])
        M=[];calc=[]
        for i,b in [(5,0),(6,0),(7,2),(1,0),(2,0),(3,2)]:
            calc.append(dict(efecto='U',modo=LABELS[i],comparador=LABELS[b],indice=ix[i],indice_base=ix[b]))
            M.append(Q[:,i]-Q[:,b])
        for i in (1,3):
            for d in (1,2):
                calc.append(dict(efecto='D',modo=LABELS[i],comparador='cambio_'+MODES[d],indice=ix[i],indice_base=ix[i]))
                M.append(X[:,0,i]-X[:,d,i])
        M=np.stack(M,axis=1)
        p,adj,ci=uncertainty(M)
        for t,row in enumerate(calc):
            z=M[:,t]
            primary.append(dict(**row,redes=n,cambio=z.mean()/64,li=ci[0,t]/64,ls=ci[1,t]/64,
                                positiva=(z>0).sum(),nula=(z==0).sum(),negativa=(z<0).sum(),p=p[t],holm=adj[t]))
    print(pd.DataFrame(primary).to_string(index=False),flush=True)
    for k,data in [('huellas',checks),('primera',init),('respuestas',rec),('alertas',al),('seleccion',selec),('utilidad',util),('contrastes',primary)]:
        emit(pd.DataFrame(data),dest,'leer_'+k)
def sample(root,dest):
    rec=[]
    torch.set_num_threads(1)
    with torch.inference_mode():
        for j,n,ix,a,meta in verify(root):
            for i in [0,1,7,8,121,n-1]:
                seed=int(a['seeds'][i])
                out=mix_one([seed],'cpu',ix,j==2)
                judge(out,ix,j==2)
                for k,s in out.items():
                    delta=s[0].astype(int)-a[k][i].astype(int)
                    rec.append(dict(parte=j,semilla=seed,control=k,entradas=delta.size,
                             diferencias=np.count_nonzero(delta),peor=abs(delta).max()))
                diff=utility(out)[0]-utility(a)[i]
                print('CPU',seed,'diferencias en U',int(np.count_nonzero(diff)),flush=True)
                rec.append(dict(parte=j,semilla=seed,control='U',entradas=diff.size,
                        diferencias=np.count_nonzero(diff),peor=abs(diff).max()/64))
    emit(pd.DataFrame(rec),dest,'leer_CPU')
if __name__=='__main__':
    root,dest=map(Path,sys.argv[1:3])
    summarize(root,dest)
    if '--cpu' in sys.argv:sample(root,dest)

