"""Lectores de orientación con validación por bloques. Las etiquetas de acierto nunca entran en el ajuste."""
from mem81_ensayos import *
from scipy.linalg import solve
from scipy import stats
FAMILIES=['early','pre','post','encode']
MODES=['completo','voltaje','alfa','local']
def mklabels(angles):
    return np.stack((np.cos(angles*2.),np.sin(angles*2.)),axis=2)
def side_data(v,ex,side):
    r=v['response']
    which=(r[:,2]==side) if ex==1 else np.ones(len(r),dtype=bool)
    z={k:a[which] for k,a in v.items()}
    y=z['response'][:,:2].copy()
    need(np.isfinite(y).all(),'Ángulos ausentes')
    if ex==1 and side==2:y=y[:,::-1]
    return z,mklabels(y)
def feats(v,mode):
    d={}
    for k in FAMILIES:
        a=v['adjacent']if mode=='local'and k=='post'else v[k]
        b=v[k+'_alpha']
        d[k]={'completo':np.hstack([a,b]),'voltaje':a,'alfa':b,'local':a}[mode]
    return d

def ridge(x,y,train,test):
    a=x[train]
    mu=a.mean(0)
    sd=a.std(0)
    sd=np.where(sd>1.e-10,sd,1.)
    a=(a-mu)/sd
    target=y[train]
    c=target.mean(0)
    b=a.T@a
    b.flat[::len(b)+1]+=len(a)
    coef=solve(b,a.T@(target-c),assume_a='pos',check_finite=False)
    return ((x[test]-mu)/sd)@coef+c

def meta_predict(q,y,training,testing,features):
    # La capa de combinación utiliza exclusivamente predicciones internas de ensayos excluidos.
    pred=np.zeros((testing.sum(),2,2))
    for j in range(2):
        ins=np.stack([q[k][training,j,:]for k in features],axis=-1).reshape(-1,len(features))
        target=y[training,j].ravel()
        co=np.linalg.lstsq(ins,target,rcond=1.e-10)[0]
        hold=np.stack([q[k][testing,j,:]for k in features],axis=-1)
        pred[:,j,:]=hold@co
    return pred

def train(x,y,block):
    need(np.array_equal(np.unique(block),np.arange(8)),'Bloques')
    shp=y.shape
    f=list(x)
    flat=y.reshape(len(y),-1)
    groups=[('pre_c',['pre']),('temprano_c',['early','pre']),('tarde_c',['pre','post'])]
    out={k:np.full(shp,np.nan) for k in f+[g for g,_ in groups]}
    folds={}
    for a in range(8):
        mask=block==a
        need(mask.sum()>4,'Bloque demasiado pequeño')
        for k in f:
            out[k][mask]=ridge(x[k],flat,~mask,mask).reshape(-1,2,2)
        for b in range(a+1,8):
            test=mask|(block==b)
            inds=np.flatnonzero(test)
            for k in ('early','pre','post'):
                pred=ridge(x[k],flat,~test,test).reshape(-1,2,2)
                folds[a,b,k]=(inds,pred)
    for a in range(8):
        test=block==a
        q={k:np.full(shp,np.nan)for k in ('early','pre','post')}
        for k in q:q[k][test]=out[k][test]
        for b in range(8):
            if a==b:continue
            for k in q:
                ind,p=folds[min(a,b),max(a,b),k]
                sel=block[ind]==b
                q[k][ind[sel]]=p[sel]
        need(all(np.isfinite(z).all()for z in q.values()),'Entrenamiento incompleto')
        for name,features in groups:
            out[name][test]=meta_predict(q,y,~test,test,features)
    need(all(np.isfinite(w).all()for w in out.values()),'Predicciones incompletas')
    return out

def norm(v):
    x=np.linalg.norm(v,axis=-1,keepdims=True)
    return np.divide(v,x,out=np.zeros_like(v),where=x>1.e-12)
def congruence(y,pred,block):
    y=y.copy()
    p=pred.copy()
    r=np.empty_like(y)
    for i in np.unique(block):
        m=np.flatnonzero(block==i)
        y[m]-=y[m].mean(0)
        p[m]-=p[m].mean(0)
        r[m]=np.roll(y[m],len(m)//2,axis=0)
    return (p*y).sum(-1),(norm(p)*y).sum(-1),(p*r).sum(-1)

def measures(v,y,p):
    z={};trials={}
    for k,x in p.items():
        score,angular,null=congruence(y,x,v['block'])
        z['e_'+k]=score.mean(0)
        z['cos_'+k]=angular.mean(0)
        z['giro_'+k]=null.mean(0)
        z['loss_'+k]=np.mean(np.sum((y-x)**2,axis=2),axis=0)
        trials[k]=score
    z['dif']=z['e_post']-z['e_pre']
    z['ganancia']=z['loss_pre_c']-z['loss_tarde_c']
    z['anterior']=z['loss_pre_c']-z['loss_temprano_c']
    z['frente_anterior']=z['ganancia']-z['anterior']
    z['dif_giro']=z['giro_post']-z['giro_pre']
    z['dif_cos']=z['cos_post']-z['cos_pre']
    return z,trials
def coef(y,score,base):
    x=(score-score.mean())/score.std()
    h=np.linalg.lstsq(base,x,rcond=1.e-10)[0]
    u=x-base@h
    demand=u@u
    need(demand>1.e-5,'No queda variación de evidencia')
    return float(100.*(u@y)/demand)
def behavior(t,ex,task):
    # task 0, un solo informe en el experimento 1 o giro de la primera pregunta.
    # task 1 en el experimento 2, giro y acierto de la segunda.
    g=t.groupby('lado',observed=True).ngroups
    need(g==(2 if ex==1 else 1),'Ambos lados o una sesión')
    response='acierto'+str(task)
    mod='giro'+str(task)
    d=t[t[response].isin([0,1])&t[mod].notna()].reset_index(drop=True)
    # Efectos de bloque por lado o sesión y de la dificultad de la pregunta.
    n=len(d)
    cats=pd.get_dummies(d[['estrato',mod]].astype(str),drop_first=True,dtype=float)
    a=np.column_stack([np.ones(n),cats.to_numpy(dtype=float),d[['c0','s0','c1','s1']]])
    y=d[response].to_numpy(dtype=float)
    pack=dict(n=n,acierto=y.mean())
    for i in (0,1):
        early=d['encode'+str(i)].to_numpy()
        pre=d['pre'+str(i)].to_numpy()
        post=d['post'+str(i)].to_numpy()
        pack['previo'+str(i)]=coef(y,pre,np.column_stack([a,early]))
        pack['posterior'+str(i)]=coef(y,post,np.column_stack([a,early,pre]))
        pack['posterior_simple'+str(i)]=coef(y,post,a)
    pack['diferencia']=pack['posterior0']-pack['posterior1']
    return pack
def columns(z,y,side,ex,trial):
    r=z['response']
    data={'lado':np.full(len(r),side),'estrato':z['block']+side*8,
          'c0':y[:,0,0],'s0':y[:,0,1],'c1':y[:,1,0],'s1':y[:,1,1],
          'acierto0':r[:,4 if ex==1 else 5],'giro0':r[:,3]}
    if ex==2:
        data.update(acierto1=r[:,6],giro1=r[:,4])
    for key in ('pre','post','encode'):
        for i in [0,1]:data[key+str(i)]=trial[key][:,i]
    return pd.DataFrame(data)
def run_subject(root,subject,ex,mode):
    measurements=[];traces=[]
    for side in [1,2]:
        a=load(root,ex,subject,side if ex==2 else 1)
        v,y=side_data(a,ex,side)
        x=feats(v,mode)
        out=train(x,y,v['block'])
        values,tr=measures(v,y,out)
        measurements.append(values)
        traces.append(columns(v,y,side,ex,tr))
    terms={k:np.mean([s[k]for s in measurements],axis=0)for k in measurements[0]}
    obs=[]
    for i in range(2):
        extra={}
        if ex==1:
            val=behavior(pd.concat(traces,ignore_index=True),ex,0)
            extra.update({k:val[k+str(i)]for k in ('previo','posterior','posterior_simple')})
            extra.update(respuestas=val['n'],acierto=val['acierto'])
        else:
            val=[behavior(s,ex,i)for s in traces]
            extra.update({k:np.mean([v[k+str(i)] for v in val])for k in ('previo','posterior','posterior_simple')})
            extra.update(respuestas=sum(v['n']for v in val),acierto=np.mean([v['acierto']for v in val]))
        obs.append(dict(individuo=subject,modo=mode,experimento=ex,objeto=i,incluidos=sum(len(t)for t in traces),
                      **{k:arr[i]for k,arr in terms.items()},**extra))
    return pd.DataFrame(obs)
def control():
    # Una etiqueta modificada nunca puede cambiar su propia predicción ni la de su bloque.
    rng=np.random.default_rng(2168072);n=224
    y=mklabels(rng.uniform(0,np.pi,(n,2)))
    b=np.repeat(np.arange(8),28)
    x={k:rng.standard_normal((n,19))for k in FAMILIES}
    a=train(x,y,b)
    for i in (0,3,7):
        z=y.copy();z[b==i]*=-1.
        t=train(x,z,b)
        for k in a:np.testing.assert_allclose(t[k][b==i],a[k][b==i],rtol=0.,atol=1.e-13)
    # La señal con codificación explícita debe dar puntuación positiva en el conjunto reservado.
    x['post']=np.hstack([x['post'],y.reshape(n,4)])
    t=train(x,y,b);ans,_=measures({'block':b},y,t)
    need(np.all(ans['ganancia']>.3)and np.all(ans['e_post']>.3),'Control positivo insuficiente')
    print('Prueba de fuga y positivo superada',flush=True)
def run_decoder(root,ex,subset=False):
    control()
    loc=root/'lectura'
    loc.mkdir(exist_ok=True,parents=True)
    for mode in MODES:
        for i in range(1,31 if ex==1 else 20):
            if subset and not cache_name(root,ex,i,1 if ex==1 else 2).exists():continue
            p=loc/f'dec_{ex}_{mode}_{i}.parquet'
            if p.exists():continue
            t0=time.monotonic()
            q=run_subject(root,i,ex,mode)
            need(np.isfinite(q.select_dtypes(include=np.number)).all().all(),'Estimación no finita')
            tmp=p.with_suffix('.nuevo.parquet')
            q.to_parquet(tmp,index=False)
            os.replace(tmp,p)
            if i%4==0 or i==1:print(ex,mode,i,round(time.monotonic()-t0,2),'s',flush=True)
if __name__=='__main__':run_decoder(Path(sys.argv[1]),int(sys.argv[2]),'--parcial'in sys.argv)
