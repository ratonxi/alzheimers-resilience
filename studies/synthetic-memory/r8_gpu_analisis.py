"""Control reproducible con descargas anónimas. Verifica recuentos en CPU y lee decisiones prefijadas."""
from pathlib import Path
import hashlib,sys
import numpy as np,pandas as pd
from r8_gpu import *
from r8_base import emit
def open_part(folder,j):
    p=folder/f'g{j}.npz'
    dig=hashlib.sha256(p.read_bytes()).hexdigest()
    with np.load(p,allow_pickle=False)as f:
        t={k:f[k] for k in f.files}
    require(t['metrics'].tolist()==list(FIELDS) and t['phases'].tolist()==list(PHASES),'campos')
    n=121000 if j==1 else 131000
    require(np.array_equal(t['seeds'],np.arange(n,n+(512 if j==1 else 2048))),'semillas')
    expected=list(range(21)) if j==1 else [0,*select(folder/'g1.npz')]
    require(t['indices'].tolist()==expected,'decisión')
    for key in ('counts','no_query','no_history'):
        require(t[key].shape==(len(t['seeds']),2,3,len(expected),len(FIELDS)) and t[key].dtype==np.int32,'dimensiones')
    validate(t)
    print(p.name,dig,str(t['numpy']),str(t['torch']),flush=True)
    return t,dig
def check_cpu(folder,dest):
    rec=[]
    torch.set_num_threads(1)
    for j in (1,2):
        t,_=open_part(folder,j)
        ix=[0,1,7,8,15,37,44,174,397,len(t['seeds'])-1]
        schemes=t['indices'].tolist()
        with torch.inference_mode():
            for jx in ix:
                seed=int(t['seeds'][jx])
                a=one([seed],'cpu',schemes,True)
                validate(a)
                for k,v in a.items():
                    x=t[k][jx:jx+1]
                    rec.append(dict(parte=j,semilla=seed,control=k,entradas=v.size,
                            diferencias=np.count_nonzero(v!=x),max_error=abs(v-x).max()))
    emit(pd.DataFrame(rec),dest,'gpu_CPU')
def adjust(p):
    p=np.asarray(p)
    j=np.argsort(p)
    out=np.zeros_like(p)
    out[j]=np.minimum(1,np.maximum.accumulate((len(p)-np.arange(len(p)))*p[j]))
    return out
def uncertainty(a,ns=49999):
    # Sin inferencia en un contraste que quedó anulado a priori por elegir la intensidad 0.
    p=a.shape[1];m=a.shape[0]
    delta=a.sum(0)
    rng=np.random.default_rng(2160003)
    hits=np.zeros(p,int)
    if a.dtype.kind=='f':
        require(np.array_equal(a,np.rint(a)),'entero')
    v=np.ascontiguousarray(a,dtype=np.float64)
    for j in range(0,ns,128):
        r=rng.integers(0,2,size=(min(128,ns-j),m),dtype=np.int8).astype(float)*2.-1.
        hits+=np.sum(abs(r@v)>=abs(delta),0)
    prob=(hits+1)/(ns+1)
    sim=[]
    for j in range(0,9999,128):
        freq=rng.multinomial(m,np.full(m,1./m),size=min(128,9999-j))
        sim.append(freq@v/m)
    bounds=np.quantile(np.vstack(sim),[.025,.975],axis=0)
    return prob,adjust(prob),bounds
def process(folder,dest):
    rec=[];valid=[];checks=[];selection=[];contr=[];secondary=[];lt=[]
    chosen=select(folder/'g1.npz')
    qline=' '.join(map(str,chosen))+'\n'
    key=hashlib.sha256((folder/'g1.npz').read_bytes()+qline.encode('ascii')).hexdigest()
    print('Llave',key,'elección',chosen,flush=True)
    for j in (1,2):
        t,dig=open_part(folder,j)
        ix=t['indices'].tolist()
        nn=len(t['seeds'])
        checks.append(dict(parte=j,redes=nn,sha256=dig,seleccion=key,numpy=str(t['numpy']),torch=str(t['torch'])))
        for b in (0,1):
            lt.append(dict(parte=j,experiencia=b,redes=nn,consultas=nn*128,
                       objetivo_entre_dos=t['shortlist'][:,b].mean()/128,primero=t['leader'][:,b].mean()/128))
        for ck in ('counts','no_query','no_history'):
            z=t[ck].astype(np.int64)
            for p,phase in enumerate(PHASES):
                for i,k in enumerate(ix):
                    meta=dict(parte=j,brazo=MODES[k] if j==1 else ('ninguno',*ARMS)[i],indice=k,
                         intensidad=AMPS[k],ventana=phase,condicion=ck,redes=nn)
                    for b,name in enumerate(('estructura','equilibrada')):
                        v=z[:,b,p,i]
                        s=dict(zip(FIELDS,v.sum(0)))
                        score=(v[:,0]-v[:,1])/128
                        net=(z[:,0,p,i,0]-z[:,0,p,i,1]-z[:,1,p,i,0]+z[:,1,p,i,1])/128
                        rec.append(dict(**meta,historia=name,consultas=nn*128,**s,
                            tasa=s['bien']/(nn*128),error=s['mal']/(nn*128),
                            condicional=s['bien']/(s['bien']+s['mal'])if s['bien']+s['mal']else np.nan,
                            dos=s['dobles']/(nn*64),margen=score.mean(),
                            ajustado=net.mean(),redes_positivas=(net>0).sum()))
        if j==1:
            h=t['counts'][:,:,1].astype(np.int64)
            scores=(h[:,0,:,0]-h[:,0,:,1]-h[:,1,:,0]+h[:,1,:,1])
            for i,a in enumerate(ARMS):
                group=[0]+[k for k,m in enumerate(MODES)if m==a]
                preferred=group[int(np.argmax(scores[:,group].mean(0)))]
                require(chosen[i]==preferred,'selección de intensidades')
                for k in group:
                    selection.append(dict(ayuda=a,indice=k,intensidad=AMPS[k],elegida=k==preferred,puntuacion=scores[:,k].mean()/128))
        else:
            labels=['ninguno',*ARMS]
            z=t['counts'][:,:,1].astype(np.int64)
            h=z[...,0]-z[...,1]
            score=h[:,0]-h[:,1]
            co=[(i,0)for i in range(1,6)]+[(i,1)for i in range(2,6)]+[(0,-1)]
            mat=np.stack([score[:,a]-(score[:,b]if b>=0 else 0)for a,b in co],1)
            p,adj,ci=uncertainty(mat)
            for i,(a,b)in enumerate(co):
                meta=dict(consulta=labels[a],comparador=labels[b]if b>=0 else 'equilibrada',elegido=ix[a],base=ix[b]if b>=0 else -1,redes=nn)
                delta=mat[:,i]/128
                contr.append(dict(**meta,cambio=delta.mean(),li=ci[0,i]/128,ls=ci[1,i]/128,p=p[i],holm=adj[i],
                         mejores=(delta>0).sum(),sin_cambio=(delta==0).sum(),peores=(delta<0).sum()))
                for k,div in [('bien',128),('mal',128),('silencio',128),('dobles',64),('empate',128)]:
                    w=z[...,FIELDS.index(k)]
                    effect=(w[:,0,a]-(w[:,0,b] if b>=0 else w[:,1,a]))/div
                    rng=np.random.default_rng(2160004)
                    boot=np.concatenate([effect[rng.integers(0,nn,(100,nn))].mean(1)for _ in range(50)])
                    l,u=np.quantile(boot,[.025,.975])
                    secondary.append(dict(**meta,variable=k,cambio=effect.mean(),li=l,ls=u))
    for k,data in [('huellas',checks),('seleccion',selection),('resumen',rec),('contrastes',contr),('desglose',secondary),('senales',lt)]:
        emit(pd.DataFrame(data),dest,'gpu_'+k)
if __name__=='__main__':
    folder,dest=map(Path,sys.argv[1:3])
    process(folder,dest)
    check_cpu(folder,dest)

