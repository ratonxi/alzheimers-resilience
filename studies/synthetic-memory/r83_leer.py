"""Señal y falsas elecciones. Recuento alternativo y validación de la tercera T4."""
from pathlib import Path
import sys
import pandas as pd
import r83_sintetico as m
from r83_sintetico import *
from r8_base import emit
from r8_gpu_analisis import uncertainty
from r82_sintetico import twin_data
RULE=('maximo','una','suma','acuerdo')
def independent(data):
    a=data[:,:,0].astype(int)
    b=data[:,:,1].astype(int)
    def lead(v):
        # Estadístico alternativo sin partición. En empate el índice nunca se usa.
        pred=v.argmax(-1)
        high=np.take_along_axis(v,pred[...,None],-1)[...,0]
        second=np.where(np.arange(8)==pred[...,None],-1,v).max(-1)
        return pred,high-second,high==0
    i,x,l=lead(a);j,y,r=lead(b);k,z,u=lead(a+b)
    return (i,x,l),(k,z,u),(i,np.where(i==j,np.minimum(x,y),0),l&r)
def files(root):
    key=[];selected=''
    for j in (1,2):
        p=root/('f%d.npz'%j)
        h=hashlib.sha256(p.read_bytes()).hexdigest()
        with np.load(p,allow_pickle=False)as v:
            seq=v['seeds'];q=v['pulses']
            require(v['cuts'].tolist()==key and v['panels'].tolist()==list(PANELS),'casos')
            versions=[str(v[k])for k in ('torch','numpy')]
        lo,n=(161000,256)if j==1 else (171000,1024)
        np.testing.assert_array_equal(seq,np.arange(lo,lo+n))
        require(q.shape==(n,7,2,16,8,8)and q.dtype==np.uint16 and q.max()<=288,'pulsos')
        if j==1:
            key=select_cuts(q)
            for x,(_,gap,_) in zip(key,independent(q)):
                f=gap[:,4:6]
                chk=next(i for i in range(1,578)if np.mean(f>=i,axis=(0,2,3)).max()<=.05)
                require(x==chk,'corte')
            selected=hashlib.sha256(p.read_bytes()+(' '.join(map(str,key))+'\n').encode()).hexdigest()
        print(p.name,h,key,selected,flush=True)
        meta=dict(parte=j,redes=n,sha256=h,umbrales=' '.join(map(str,key)),seleccion=selected,torch=versions[0],numpy=versions[1])
        yield j,seq,q,key,meta
def levels(arr):
    vals=independent(arr)
    for (i,d),(k,e,sl)in zip(scores(arr),vals):
        np.testing.assert_array_equal(i,k)
        np.testing.assert_array_equal(d,e)
    return (vals[0],*vals)
def design_info(seeds):
    designs=[twin_data(int(s))for s in seeds]
    t,r,idx=[np.stack(x)for x in list(zip(*designs))[1:]]
    return t,r,idx
def tabulate(yes,pred,t,r,ix):
    good=yes&(pred==t)
    bad=yes&~good
    flip=yes&(pred==r)
    def total(z):return z.sum((1,2))
    def both(z):return total(z&np.take_along_axis(z,ix,1))//2
    matched=both(good);inv=both(flip)
    return dict(aciertos=total(good),errores=total(bad),rival=total(flip),gemelas=matched,invertidas=inv,
         D=(matched-inv)/64)
def run_read(root,dest):
    rec=[];checks=[];stat=[];rep=[]
    for j,seeds,arr,key,meta in files(root):
        checks.append(meta);n=len(seeds);ix=design_info(seeds)
        rules=levels(arr)
        # Repetir la misma respuesta requiere dos máximos únicos.
        for h,panel in enumerate(PANELS):
            first=arr[:,h,0];second=arr[:,h,1]
            def top(u):
                ok=(u==u.max(-1,keepdims=True)).sum(-1)==1
                return ok,u.argmax(-1)
            x,a=top(first);y,b=top(second)
            repeat=x&y&(a==b)
            rep.append(dict(parte=j,condicion=panel,redes=n,consultas=n*128,primera=x.sum(),segunda=y.sum(),
                           ambas=(x&y).sum(),misma=repeat.sum(),distinta=(x&y&~repeat).sum(),tasa=repeat.mean()))
        scores_j={}
        for name,c,(idx,value,silent) in zip(RULE,[1,*key],rules):
            for h,panel in enumerate(PANELS):
                valid=value[:,h]>=c
                abstain=~valid
                empty=silent[:,h]
                clear=value[:,h]>0
                decide=valid.mean((1,2))
                rec0=dict(parte=j,condicion=panel,lector=name,umbral=c,redes=n,consultas=n*128,
                   decisiones=valid.sum(),abstenciones=abstain.sum(),silencios=empty.sum(),
                   empate_o_desacuerdo=(~clear&~empty).sum(),sin_margen=(clear&abstain).sum(),
                   fraccion=decide.mean())
                require(rec0['abstenciones']==sum(rec0[k]for k in ('silencios','empate_o_desacuerdo','sin_margen')),'cierre')
                scores_j[name,h]=decide
                if h<4:
                    z=tabulate(valid,idx[:,h],*ix)
                    require(np.array_equal(z['aciertos']+z['errores'],valid.sum((1,2))),'totales')
                    rec0.update({a:b.sum()for a,b in z.items()if a!='D'})
                    rec0.update(D=z['D'].mean(),sensibilidad=z['aciertos'].mean()/128,
                        error=z['errores'].mean()/128,condicional=z['aciertos'].sum()/valid.sum()if valid.sum()else np.nan)
                    scores_j[name,h]=z['D']
                rec.append(rec0)
        if j==1:continue
        vs=[];info=[]
        for name in RULE[1:]:
            for h in (0,4,5,6):
                a=scores_j[name,h];b=scores_j['maximo',h]
                v=(a-b)*128
                info.append(dict(lector=name,condicion=PANELS[h],desenlace='D'if h==0 else 'eleccion',
                                 redes=n,media=a.mean(),referencia=b.mean()))
                vs.append(v)
        vs=np.stack(vs,1)
        p,adj,ci=uncertainty(vs)
        for i,k in enumerate(info):
            s=vs[:,i]/128
            stat.append(dict(**k,cambio=s.mean(),li=ci[0,i]/128,ls=ci[1,i]/128,
                             sube=(s>0).sum(),igual=(s==0).sum(),baja=(s<0).sum(),p=p[i],holm=adj[i]))
    for key,rows in [('huellas',checks),('resultados',rec),('repeticion',rep),('contrastes',stat)]:
        emit(pd.DataFrame(rows),dest,'umbral_'+key)
    print(pd.DataFrame(stat)[['lector','condicion','media','referencia','cambio','li','ls','holm']].to_string(index=False),flush=True)
def cpu_check(root,dest):
    rows=[]
    torch.set_num_threads(1)
    with torch.inference_mode():
        for j,seq,arr,key,mta in files(root):
            for i in (0,1,7,8,52,71,121,len(seq)-1):
                seed=int(seq[i]);actual=count([seed],'cpu')
                expect=arr[i:i+1]
                err=actual.astype(int)-expect.astype(int)
                dif=0
                for (u,y),(k,z),c in zip(scores(actual),scores(expect),key):
                    dif+=np.count_nonzero(np.where(y>=c,u,-1)!=np.where(z>=c,k,-1))
                rows.append(dict(parte=j,semilla=seed,entradas=err.size,diferencias=np.count_nonzero(err),peor=abs(err).max(),decisiones_distintas=dif))
    emit(pd.DataFrame(rows),dest,'umbral_CPU')
    print(pd.DataFrame(rows)[['entradas','diferencias','decisiones_distintas']].sum(),flush=True)
if __name__=='__main__':
    root,dest=map(Path,sys.argv[1:3])
    run_read(root,dest)
    if '--cpu'in sys.argv:cpu_check(root,dest)

