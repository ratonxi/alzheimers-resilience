"""Pruebas por persona con signos exactos y calibración anidada del lector."""
from mem81_lector import *
def sign(v):
    x=np.abs(np.asarray(v,float));x=x[x>0]
    target=abs(np.sum(v))
    if target<=np.sum(x)*1.e-12 or not len(x):return 1.
    def sums(x):
        a=np.array([0.])
        for z in x:a=np.r_[a-z,a+z]
        return a
    x1,x2=np.array_split(x,2)
    a=sums(x1);b=np.sort(sums(x2))
    t=target-np.sum(x)*1.e-12
    hit=np.searchsorted(b,-t-a,'right').sum()+(len(b)-np.searchsorted(b,t-a,'left')).sum()
    return float(hit)/(len(a)*len(b))
def holm(p):
    p=np.asarray(p,float)
    ix=p.argsort()
    b=np.zeros_like(p)
    b[ix]=np.minimum(1,np.maximum.accumulate((len(p)-np.arange(len(p)))*p[ix]))
    return b
def evaluate(x,seed):
    x=np.array(x,float)
    n=len(x)
    need(np.isfinite(x).all() and n in (19,30),'Personas')
    rng=np.random.default_rng(seed+n)
    boot=x[rng.integers(0,n,(19999,n))].mean(1)
    lo,hi=np.quantile(boot,[.025,.975])
    loo=(x.sum()-x)/(n-1)
    return dict(n=n,media=x.mean(),mediana=np.median(x),min_sin_una=loo.min(),max_sin_una=loo.max(),
         li=lo,ls=hi,positivos=(x>0).sum(),p=sign(x))
main=['e_pre','e_post','dif','ganancia','frente_anterior','posterior']
controlvars=['e_early','e_encode','anterior','giro_pre','giro_post','dif_giro','cos_pre','cos_post','dif_cos','previo','posterior_simple',
        'loss_pre','loss_post','loss_pre_c','loss_tarde_c','loss_temprano_c','acierto']
def collect(root,ex,mode):
    n=30 if ex==1 else 19
    x=pd.concat([pd.read_parquet(root/'lectura'/f'dec_{ex}_{mode}_{i}.parquet')for i in range(1,n+1)],ignore_index=True)
    need(len(x)==2*n and x.individuo.nunique()==n and x.modo.eq(mode).all()and x.experimento.eq(ex).all()and not x.duplicated(['individuo','objeto']).any(),'Integridad')
    a=x[x.objeto==0].set_index('individuo');b=x[x.objeto==1].set_index('individuo')
    need(a.index.equals(b.index),'Orden')
    return a,b

def summarize(root,ex,prelim=False):
    for y in [[1.,1.,-.6],[.1,0.,-.1],[.2]*6+[-.2]*3,[-.5,0.,.5,0.,.5]]:
        check=np.mean([abs(np.dot(y,r))>=abs(sum(y))-1.e-10 for r in itertools.product([-1,1],repeat=len(y))])
        need(abs(sign(y)-check)<1.e-12,'Cambio de signo')
    results=[];nobs=[]
    modes=['completo']if prelim else MODES
    for mode in modes:
        a,b=collect(root,ex,mode)
        for k,t in [('senalado'if ex==1 else 'primero',a),('descartado'if ex==1 else 'segundo',b),('diferencia',None)]:
            if t is not None:
                nobs.append(dict(experimento=ex,metodo=mode,estimando=k,personas=len(t),incluidos=t.incluidos.sum(),
                     respuestas=t.respuestas.sum(),sin_respuesta=t.incluidos.sum()-t.respuestas.sum()))
            for feature in main+controlvars:
                if k=='diferencia' and ex==1 and feature=='acierto':continue
                values=(a[feature]-b[feature]) if k=='diferencia' else t[feature]
                primary=(feature in main and (k=='senalado'if ex==1 else k!='diferencia')) or (ex==1 and k=='diferencia' and feature in ('ganancia','posterior'))
                z=dict(experimento=ex,metodo=mode,estimando=k,variable=feature,familia='principal' if primary else 'sensible',**evaluate(values,61045))
                results.append(z)
    screen=pd.DataFrame(results)
    screen['holm']=screen.groupby(['metodo','familia']).p.transform(holm)
    primary=screen[screen.metodo.eq('completo')&screen.familia.eq('principal')].copy()
    need(len(primary)==(8 if ex==1 else 12),'Familia principal')
    print(primary[['estimando','variable','media','li','ls','positivos','p','holm']].to_string(index=False),flush=True)
    output(root/'res',f'principal{ex}',primary)
    if not prelim:
        output(root/'res',f'resultados{ex}',screen)
        output(root/'res',f'decisiones{ex}',nobs)
if __name__=='__main__':summarize(Path(sys.argv[1]),int(sys.argv[2]),'--principal'in sys.argv)
