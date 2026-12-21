"""Separación exacta de covarianzas en el atlas de Seattle y la colección prefrontal."""
from pathlib import Path
import numpy as np,pandas as pd,sys,time
from scipy import stats
from r84_secrecion_sensibilidad import loadstudy
from r84_pfc_edad import regress,fields,require,dfres,emit,holm
GENES=['RUNX2','VGF','SCG2']
CLASSES=['Pvalb','Sst','Lamp5','Vip']
SCALES=['det','umi','cada10k']
PRIMARY=['pico','media50','pico_media50','ARN_VGF']
def avg(x,w):
    return w@x/w.sum()
def gids(d,keys):
    q=pd.factorize(pd.MultiIndex.from_frame(d[keys]),sort=False)[0]
    assert q.min()>=0 and len(q)==len(d)
    return q
def sums(a,g,n=None):
    if n is None:n=g.max()+1
    if a.ndim==1:return np.bincount(g,weights=a,minlength=n)
    return np.array([np.bincount(g,weights=v,minlength=n)for v in a.T]).T
def mean(a,g):
    return sums(a,g)/np.bincount(g).reshape((-1,)+(1,)*(a.ndim-1))
def scaled(x,y,xx,yy,xy,total):
    vr=xx[x];vs=yy[y];cov=xy[x,y]
    a=total[x]
    return dict(varx=vr,vary=vs,cov=cov,r=cov/np.sqrt(vr*vs)if min(vr,vs)>1.e-16 else np.nan,
        pendiente=cov/vr if vr>1.e-16 else np.nan,aporte=cov/a if a>1.e-16 else np.nan,parte_x=vr/a if a>1.e-16 else np.nan)
def moments(x,y,w):
    return w@(x*x),w@(y*y),x.T@(w[:,None]*y)
def components(x,y,p,g,person):
    # Tanto la ponderación por núcleo como por persona es constante dentro de cada participante.
    n=np.bincount(p)
    w=1/n[p] if person else np.ones(len(x))
    w/=w.sum()
    a=x-avg(x,w);b=y-avg(y,w)
    A=mean(a,p)[p];B=mean(b,p)[p]
    U=mean(a,g)[g];V=mean(b,g)[g]
    parts={'total':moments(a,b,w),'persona':moments(A,B,w),'mezcla':moments(U-A,V-B,w),'interior':moments(a-U,b-V,w)}
    for t,u,v,m in zip(*parts.values(),strict=True):
        np.testing.assert_allclose(t,u+v+m,rtol=2.e-9,atol=2.e-11)
    return parts
def residual(a,h):
    z=np.column_stack([np.ones(len(h)),h-h.mean(0)])
    return a-z@np.linalg.lstsq(z,a,rcond=1.e-11)[0]
def measures(d,ctrl):
    x=d[GENES].to_numpy(float)
    cols=[(lab,unit)for unit in SCALES for lab in GENES]
    u=d.u.to_numpy(float)
    a=np.column_stack([x>0,x,1.e4*x/u[:,None]])
    b=d[ctrl].gt(0).to_numpy(float)
    y=np.column_stack([d.pico,d.ctrl,d.pico-d.ctrl,d.VGF.gt(0),b])
    np.testing.assert_allclose(y[:,1],b.mean(axis=1),rtol=0.,atol=1.e-12)
    return a,y,cols,PRIMARY+list(ctrl)
def quality(d,gene,key,controls):
    remove=list(dict.fromkeys(['RUNX2','VGF',gene]))
    z=d[remove].to_numpy(float)
    if key=='media50':omit=d[controls].gt(0).sum(axis=1).to_numpy(float)
    elif key=='pico_media50':omit=d[controls].gt(0).sum(axis=1).to_numpy(float)+d.pico.to_numpy()
    elif key in ('pico','ARN_VGF'):omit=d.pico.to_numpy()
    else:omit=d[key].gt(0).to_numpy(float)
    a=np.column_stack([d.u-z.sum(1),d.g-(z>0).sum(1),d.f,d.picos-omit])
    require(np.isfinite(a).all()and(a>0).all(),'Profundidad')
    return np.log(a)
def analyze_scale(d,p,g,x,y,names,labels,tags,mode):
    for pc in (False,True):
        v=components(x,y,p,g,pc)
        for i,(gene,unit)in enumerate(names):
            for j,label in enumerate(labels):
                if gene=='VGF'and label=='ARN_VGF':continue
                for level,(xx,yy,xy) in v.items():
                    yield dict(**tags,peso='persona'if pc else'nucleo',ajuste=mode,predictor=gene,unidad=unit,Y=label,nivel=level,
                         **scaled(i,j,xx,yy,xy,v['total'][0]))
def partition(d,ctrl,a,y,names,labels,tags,focus):
    p=gids(d,['pid'])
    g=gids(d,['pid','sub'])
    gs=[('sub',g)]
    if tags['estudio']=='sea':gs.append(('sub_lote',gids(d,['pid','sub','load'])))
    for kind,h in gs:
        key=dict(tags,estrato=kind,grupos=int(h.max()+1),n=len(d),personas=d.pid.nunique())
        stop=len(labels)if focus else len(PRIMARY)
        yield from analyze_scale(d,p,h,a,y[:,:stop],names,labels[:stop],key,'crudo')
        for gene in GENES:
            idx=[i for i,(g0,unit)in enumerate(names)if g0==gene]
            for j,lab in enumerate(labels[:stop]):
                if gene=='VGF'and lab=='ARN_VGF':continue
                q=quality(d,gene,lab,ctrl)
                m=residual(np.column_stack([a[:,idx],y[:,j]]),q)
                yield from analyze_scale(d,p,h,m[:,:-1],m[:,-1:],[(gene,unit)for unit in SCALES],[lab],key,'tecnico')
def refmix(x,p,g):
    # La media de referencia es la media de todas las demás personas que tienen ese subtipo.
    # El residuo a nivel de persona se promedia exclusivamente sobre los núcleos con soporte externo.
    n=p.max()+1;k=g.max()+1
    groups,cell=np.unique(p*k+g,return_inverse=True)
    typ=groups%k
    u=mean(x,cell)
    total=sums(u,typ)[typ]
    count=np.bincount(typ)[typ]-1
    good=count>0
    ref=(total-u)/np.maximum(count,1)[:,None]
    ok=good[cell]
    diff=x[ok]-ref[cell[ok]]
    size=np.bincount(p[ok],minlength=n)
    result=sums(diff,p[ok],n)/np.maximum(size,1)[:,None]
    return result,size
def slopes(x,y,h):
    z=regress(x,y,h)
    if z is None:return
    for j in range(y.shape[1]):
        rec=fields(z,j)
        if rec['hc3']<=1.e-13 or rec['max_hat']>=1-1.e-10:continue
        yield j,rec
def makeqc(d,p,study):
    n=np.bincount(p)
    qc=np.column_stack([np.log(n),np.log(mean(d.u.to_numpy(float),p)),np.log(mean(d.f.to_numpy(float),p))])
    if study=='sea':q=np.column_stack([qc,mean(d.alto.to_numpy(float),p)])
    else:
        q=np.column_stack([qc,mean(d.Age.to_numpy(float),p),mean(d.PMI.to_numpy(float),p),mean(pd.get_dummies(d.BrainBank,drop_first=True).to_numpy(float),p)])
    return q
def between(d,ctrl,a,y,names,labels,tags,focus,ref):
    p=gids(d,['pid']);g=gids(d,['sub'])
    n=np.bincount(p)
    simple=np.empty((len(n),0))
    q=makeqc(d,p,tags['estudio'])
    obs=mean(a,p);rate=sums(a[:,3:6],p)/sums(d.u.to_numpy(float),p)[:,None]
    x=np.column_stack([obs,np.log2(.5+1.e6*rate)])
    nm=names+[(gene,'logCPM')for gene in GENES]
    targets=mean(y,p)
    tests=[('simple',x,targets,simple),('calidad',x,targets,q)]
    if tags['estudio']=='sea':
        ss=np.bincount(p*(g.max()+1)+g,minlength=len(n)*(g.max()+1)).reshape(len(n),-1)
        u=np.sqrt(ss/n[:,None])
        v=u-u.mean(0);left,s,_=np.linalg.svd(v,full_matrices=False)
        pc=left[:,s>1.e-10][:,:3]
        tests.extend([('mezcla3',x,targets,pc),('calidad_mezcla3',x,targets,np.column_stack([q,pc]))])
        # El desvío de subtipo usa las tres medidas por núcleo. No se asigna un logCPM por célula.
        z,covered=refmix(np.column_stack([a,y]),p,g)
        good=covered>0
        z1=z[good,:a.shape[1]];z2=z[good,a.shape[1]:]
        tests.extend([('desvio',z1,z2,simple[good]),('calidad_desvio',z1,z2,q[good])])
    else:covered=n
    for kind,values,out,adj in tests:
        for i,(gene,unit)in enumerate(nm[:values.shape[1]]):
            # Para todas las regiones se mantienen los controles individuales en los modelos principales.
            lab=labels if focus or (unit in ('det','logCPM')and kind in ('simple','calidad'))else PRIMARY
            for j,res in slopes(values[:,i],out[:,:len(lab)],adj):
                if lab[j]=='ARN_VGF'and gene=='VGF':continue
                if unit=='logCPM'and gene!='SCG2'and lab[j]=='pico'and kind in ('simple','calidad')and tags['estudio']=='sea':
                    m=ref[ref.tipo.eq(tags['tipo'])&ref.region.eq(tags['region'])&ref.minimo.eq(tags['minimo'])&ref.predictor.eq(gene)&ref.modelo.eq('simple'if kind=='simple'else'ajuste')]
                    require(len(m)==1,'Referencia previa')
                    np.testing.assert_allclose([100*res['beta'],res['parcial'],res['p']],[m.beta.iat[0],m.parcial.iat[0],m.p.iat[0]],atol=5.e-9)
                yield dict(**tags,predictor=gene,unidad=unit,Y=lab[j],modelo=kind,nucleos=n.sum(),sin_referencia=int((n-covered).sum()),
                       cobertura_min=(covered/n).min(),personas_sin_referencia=(covered==0).sum(),**res)
def splithalves(d,a,y,names,labels,tags,focus,seed,reps=100):
    p=gids(d,['pid']);g=gids(d,['pid','sub'])
    stop=len(labels)if focus else len(PRIMARY)
    n=np.bincount(g)
    start=np.repeat(n.cumsum()-n,n)
    rng=np.random.default_rng(seed)
    q=makeqc(d,p,tags['estudio'])
    # Eliminar el efecto de calidad en ambos lados después del reparto. Variables de control fijadas con la muestra completa.
    z=np.column_stack([np.ones(len(q)),q-q.mean(0)])
    u,s,_=np.linalg.svd(z,full_matrices=False)
    qr=u[:,s>s[0]*1.e-10]
    labelsx=names+[(gene,'logCPM')for gene in GENES]
    base=np.column_stack([a,y[:,:stop],d.u])
    all_sum=sums(base,p)
    nt=np.bincount(p)[:,None]
    res=[];avail=[];worst=[]
    for rep in range(reps):
        order=np.argsort(g+rng.random(len(g)),kind='stable')
        flag=np.empty(len(g),bool)
        flag[order]=((np.arange(len(start))-start+rng.integers(2,size=len(n))[g[order]])%2).astype(bool)
        if rep==0:assert np.max(np.abs(np.bincount(g,weights=flag)*2-n))<=1
        left=sums(base[flag],p[flag],len(nt))
        ln=np.bincount(p[flag],minlength=len(nt))[:,None]
        if min(ln.min(),(nt-ln).min())<1:continue
        worst.append(min(ln.min(),(nt-ln).min()))
        mats=[]
        for data,den in [(left,ln),(all_sum-left,nt-ln)]:
            v=data/den
            x=np.column_stack([v[:,:9],np.log2(.5+1.e6*data[:,3:6]/data[:,-1:])])
            b=v[:,9:-1]
            h=np.column_stack([x,b])
            mats.append(np.stack([h-h.mean(0),h-qr@(qr.T@h)]))
        m,b=mats
        def unit(v):
            norm=np.linalg.norm(v,axis=1,keepdims=True)
            return v/np.where(norm>1.e-10,norm,np.nan)
        i=len(labelsx)
        m1=unit(m);b1=unit(b)
        s1=m1[:,:,:i].transpose(0,2,1)@b1[:,:,i:]
        s2=b1[:,:,:i].transpose(0,2,1)@m1[:,:,i:]
        res.append((s1+s2)*.5)
        avail.append((m1*b1).sum(axis=1))
    require(len(res)>=90,'Mitades válidas')
    arr=np.array(res);rel=np.array(avail)
    for k,key in enumerate(['simple','calidad']):
        for i,(gene,unit)in enumerate(labelsx):
            for j,lab in enumerate(labels[:stop]):
                if gene=='VGF'and lab=='ARN_VGF':continue
                xx=arr[:,k,i,j];v=xx[np.isfinite(xx)]
                z=rel[:,k,i];r=rel[:,k,j+len(labelsx)]
                ok=np.isfinite(z)&np.isfinite(r)
                if len(v)<10 or ok.sum()<10:continue
                lo,med,hi=np.quantile(v,[.025,.5,.975])
                yield dict(**tags,predictor=gene,unidad=unit,Y=lab,modelo=key,n=len(nt),mitad_min=min(worst),particiones=reps,validas=len(v),
                  r_mediana=med,p025=lo,p975=hi,negativas=(v<0).sum(),estabilidad_x=np.median(z[ok]),estabilidad_y=np.median(r[ok]))
def scope(root,study,cl):
    out={k:[]for k in ['capas','personas','mitades']}
    d,ctrl=loadstudy(root,study,cl)
    ref=dfres(root,'sea_epigen_entre')
    regions=[('PFC',d)]if study=='pfc'else sorted(d.groupby('r',observed=True),key=lambda a:a[0])
    for i,(reg,a)in enumerate(regions):
        for m in [30,50]:
            z=a[a.groupby('pid').pid.transform('size')>=m].reset_index(drop=True)
            if z.pid.nunique()<15:continue
            if study=='sea':require(z.assay.nunique()==1,'Técnica')
            tags=dict(estudio=study,tipo=cl,region=reg,minimo=m)
            focus=study=='sea'and cl=='Pvalb'and reg=='AnG'
            if focus:require(z.pid.nunique()==(40 if m==30 else 37),'Soporte previo')
            w=measures(z,ctrl)
            out['capas'].extend(partition(z,ctrl,*w,tags,focus))
            out['personas'].extend(between(z,ctrl,*w,tags,focus,ref))
            out['mitades'].extend(splithalves(z,*w,tags,focus,882367+CLASSES.index(cl)*710+i*100+m))
            print(study,cl,reg,m,z.pid.nunique(),len(z),flush=True)
    for key,rows in out.items():
        emit(root/'res','escalas_'+key+'_'+study+'_'+cl,rows)
def merge(root):
    for k in ['capas','personas','mitades']:
        t=pd.concat([dfres(root,'escalas_'+k+'_'+u+'_'+c)for u in ['sea','pfc']for c in CLASSES],ignore_index=True)
        if k=='personas':
            m=t.Y.isin(PRIMARY)
            t['holm_total']=holm(t.p.fillna(1.))
            t.loc[m,'holm_resumen']=holm(t.loc[m,'p'].fillna(1.))
            mask=t.Y.eq('pico')&t.modelo.eq('simple')&t.unidad.eq('det')
            t.loc[mask,'holm_det_pico']=holm(t.loc[mask,'p'].fillna(1.))
            ctrl=t.loc[~m].groupby(['estudio','tipo','region','minimo','predictor','unidad','modelo'],observed=True)
            records=[]
            tar=t[t.Y.eq('pico')].set_index(['estudio','tipo','region','minimo','predictor','unidad','modelo'])
            for idx,a in ctrl:
                if idx not in tar.index:continue
                obs=tar.loc[idx]
                b=a.parcial.to_numpy()
                records.append(dict(zip(tar.index.names,idx),pico=obs.parcial,n=obs.n,externos=len(b),r_min=np.nanmin(b),r_max=np.nanmax(b),
                         r_mediana=np.nanmedian(b),menores=(b<=obs.parcial).sum(),mayores=(b>=obs.parcial).sum(),mayor_abs=(abs(b)>=abs(obs.parcial)).sum()))
            emit(root/'res','escalas_controles',records)
            emit(root/'res','escalas_personas_externos',t.loc[~m])
            t=t.loc[m]
        emit(root/'res','escalas_'+k,t)
        if k=='capas':
            s=t[t.tipo.eq('Pvalb')&t.region.eq('AnG')&t.minimo.eq(50)&t.Y.eq('pico')&t.estrato.eq('sub')&t.unidad.eq('det')&t.peso.eq('persona')&t.predictor.eq('RUNX2')]
            print(s[['ajuste','nivel','r','pendiente','aporte','parte_x']].round(6).to_string(index=False),flush=True)
def unit_test():
    rng=np.random.default_rng(744992)
    p=np.repeat(np.arange(47),rng.integers(15,100,47))
    sub=rng.integers(0,5,len(p));g=pd.factorize(p*5+sub)[0]
    x=rng.normal(size=len(p))+p*.1
    y=x-p*.2
    for person in (False,True):
        ans=components(x[:,None],y[:,None],p,g,person)
        assert ans['persona'][2][0,0]<-.8
        for key in ('mezcla','interior'):
            np.testing.assert_allclose(ans[key][2].ravel(),ans[key][0])
        if person:np.testing.assert_allclose(ans['persona'][2][0,0],np.cov(mean(x,p),mean(y,p),ddof=0)[0,1],atol=2.e-10)
    mixed=np.c_[x,y]
    a,size=refmix(mixed,p,sub)
    for j in [0,1,18,40]:
        v=[]
        for b in np.unique(sub[p==j]):
            sel=(p!=j)&(sub==b)
            alt=mean(mixed[sel],pd.factorize(p[sel])[0]).mean(0)
            v.extend(mixed[(sub==b)&(p==j)]-alt)
        np.testing.assert_allclose(np.mean(v,0),a[j],atol=1.e-12)
    print('Covarianza total, inversión simulada y reajuste por composición verificados',flush=True)
if __name__=='__main__':
    unit_test()
    root=Path(sys.argv[1])
    for arg in sys.argv[2:]:
        if arg=='juntar':merge(root)
        else:
            study,cl=arg.split('_')
            scope(root,study,cl)
