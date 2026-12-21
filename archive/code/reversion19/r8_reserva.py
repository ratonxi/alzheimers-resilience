"""Prueba emparejada de reserva. Cada arquitectura aporta una sola observación al contraste."""
from r8_respuesta import *
from scipy import stats
WINS=dict(sp_cue='Cue_0_220ms',sp_early='Secondary_Early_0_200ms',sp_late='Primary_200_600ms')
CURRENTS=('original','reducida')
HELP=('sin_apoyo','con_apoyo')
def loadjob(root,job,starts=(88000,89000),nper=16,keys=None):
    raw=[];meta=None
    for start in starts:
        for i in range(0,64,nper):
            h=min(i+nper,64)
            p=root/'simulacion'/f'{job}_{start}_{i}_{h}.npz'
            with np.load(p,allow_pickle=False) as u:
                curr=u['meta'].item()
                if meta is None:meta=curr
                need(curr==meta,'Cambió el modelo en la simulación de '+job)
                np.testing.assert_array_equal(u['seeds'],np.arange(start+i,start+h))
                raw.append({k:u[k]for k in u.files if k!='meta'and (keys is None or k in keys)})
    v={k:np.concatenate([a[k]for a in raw]) for k in raw[0]}
    prm,op,mode,module=json.loads(meta)
    need(module=='r8_calc_d5586930519a6275','Motor inesperado')
    return v,prm,op,mode

def maskwin(v,window='sp_late'):
    s,t=replay(v[window])
    return {(c,i):score(s[:,c,:,i],t[:,c,:,i])for c in range(2)for i in range(2)}

def paired(d):
    return (d.Ambas-d.Ambas_invertidas).to_numpy(int)
def exact_sign(x):
    """Prueba bilateral por programación dinámica. Sumas exactas incluso con 128 redes."""
    x=np.abs(np.asarray(x,dtype=np.int64))
    counts=[1]
    for k in x[x>0]:
        k=int(k)
        add=[0]*k
        counts=[a+b for a,b in zip(counts+add,add+counts)]
    mass=sum(counts)
    need(mass==1<<int(np.count_nonzero(x)),'Masa')
    return np.array(counts,dtype=object),mass
def pexact(v):
    count,mass=exact_sign(v)
    offset=len(count)-1
    return sum(int(z)for i,z in enumerate(count)if abs(2*i-offset)>=abs(v.sum()))/mass

def holm8(z):
    p=np.asarray(z)
    order=np.argsort(p)
    prob=np.empty_like(p)
    prob[order]=np.minimum(1.,np.maximum.accumulate((len(p)-np.arange(len(p)))*p[order]))
    return prob
def detail(x,den=4.,integer=True):
    n=len(x);x=np.asarray(x)
    w=x/den
    rng=np.random.default_rng(8150021)
    b=rng.multinomial(n,np.full(n,1./n),size=9999)
    l,u=np.quantile(b@w/n,[.025,.975])
    if integer:
        need(np.array_equal(x,x.astype(np.int64)),'Prueba entera')
        p=pexact(x.astype(np.int64))
    else:
        hit=0
        for i in range(0,99999,256):
            sg=rng.integers(0,2,size=(min(256,99999-i),n),dtype=np.int8).astype(float)*2.-1.
            hit+=int((np.abs(sg@w)>=abs(w.sum())-max(1.e-14,abs(w).sum()*1.e-12)).sum())
        p=(hit+1)/100000
    return dict(redes=n,diferencia=w.mean(),suma=x.sum(),divisor=den,li=l,ls=u,p=p,suben=(x>0).sum(),bajan=(x<0).sum(),
              iguales=(x==0).sum(),minimo_sin_una=(w.sum()-w.max())/(n-1),maximo_sin_una=(w.sum()-w.min())/(n-1))

def reserved(root,out,check=False):
    data={}
    rows=[];tests=[];verify=[]
    starts=(98000,99000)
    for job in ['prueba_dura','control_duro','prueba_dura_fija']+(['equilibrada','nula']if check else []):
        v,prm,op,mode=loadjob(root,job,starts)
        checks(v['inputs'],mode)
        if job not in ['equilibrada','nula']:
            need(op==1 and prm['ibd_post_frac']==0 and np.all(v['audit'][:,:,:3]==0.),'Condición de reserva')
            need((prm['eta_plast']==0)==(job=='prueba_dura_fija'),'Plasticidad')
        if job=='prueba_dura':sig=v['inputs']
        if job=='prueba_dura_fija':np.testing.assert_array_equal(sig,v['inputs'])
        for window,name in WINS.items():
            m=maskwin(v,window)
            if window=='sp_late':data[job]=m
            for (c,i),d in m.items():
                for label,a in [('todos',d),('98000',d.iloc[:64]),('99000',d.iloc[64:])]:
                    rows.append(dict(red=job,ventana=name,corriente=CURRENTS[c],pregunta=HELP[i],lote=label,**des(a)))
    for (c,i),s in data['prueba_dura'].items():
        for other in ['control_duro','prueba_dura_fija']:
            u=data[other][c,i]
            v=paired(s)-paired(u)
            tests.append(dict(corriente=CURRENTS[c],pregunta=HELP[i],referencia=other,
                   aciertos=int(s.Ambas.sum()),inversion=int(s.Ambas_invertidas.sum()),base_bien=int(u.Ambas.sum()),
                   base_invertida=int(u.Ambas_invertidas.sum()),**detail(v)))
    k=pd.DataFrame(tests)
    need(len(k)==8,'Familia')
    k['holm8']=holm8(k.p)
    print(k[['corriente','pregunta','referencia','aciertos','inversion','base_bien','base_invertida','diferencia','li','ls','p','holm8']].to_string(index=False),flush=True)
    emit(k,out,'reserva_efectos')
    emit(pd.DataFrame(rows),out,'reserva_ventanas' if check else 'reserva_base')
def examples():
    import itertools
    for v in [np.array([0,2,1,-1]),np.array([0,0,0]),np.array([-2,2,1,1]),np.array([1]*8)]:
        q=[np.dot(x,v)for x in itertools.product([-1,1],repeat=len(v))]
        need(pexact(v)==np.mean(np.abs(q)>=abs(v.sum())),'Contraste bilateral')
if __name__=='__main__':
    examples()
    reserved(*map(Path,sys.argv[1:3]),'--extender'in sys.argv)
