"""Lectura de los ensayos y ajuste por solapamiento, antes de decodificar. Archivos locales."""
import numpy as np,pandas as pd
from scipy.io import loadmat
from pathlib import Path
import itertools,sys,hashlib,time,os,re
from mem81_origen import get,read,sha,need
def output(out,k,x):
    if not isinstance(x,pd.DataFrame):x=pd.DataFrame(x)
    need(not any(col.lower() in {'subject','subject_id','participant','person','id','code','trial','answers','name'} for col in x),'Solo resultados resumidos')
    b=x.to_csv(sep='\t',index=False,lineterminator='\n',float_format='%.13g').encode('utf-8')
    path=out/('mem81_'+k+'.tsv')
    out.mkdir(exist_ok=True,parents=True)
    if path.exists():need(path.read_bytes()==b,'Verificar '+path.name)
    else:path.write_bytes(b)
    print(path.name,len(x),'filas',flush=True)

def valid(a):
    bad=np.asarray(a['bad_trials']).astype(int).reshape(-1)
    n=len(a['trial'])
    need(np.all((bad>=1)&(bad<=n)),'Índice de exclusión')
    need(a['fsample']==500 and a['trial'].shape[1]==17,'Muestreo')
    np.testing.assert_allclose(a['time'],np.arange(a['trial'].shape[-1])*.002-.1,atol=1.e-6)
    return ~np.isin(np.arange(1,n+1),bad)
def find_shift(a,b):
    # Dos verificaciones independientes. 20 muestras para buscar originalmente.
    # Exigir concordancia con 40 sobre la misma señal y después cotejar cada canal solapado.
    n=len(a);base=a.shape[2]-50
    need(a.shape[:2]==b.shape[:2] and a.shape[1]==17,'Formas del EEG')
    candidates=base+np.arange(-7,8)
    def search(w):
        d=np.diff(b[:,:4,:w],axis=2)
        losses=[]
        for start in candidates:
            error=np.diff(a[:,:4,start:start+w],axis=2)-d
            losses.append(np.max(np.abs(error),axis=(1,2)))
        losses=np.asarray(losses)
        need(np.isfinite(losses).all(),'Lectura dentro de 7 muestras')
        return candidates[losses.argmin(0)],*np.sort(losses,axis=0)[:2]
    shift,smallest,second=search(20)
    j40,e40,b40=search(40)
    fail=(e40>=1.e-7)|(b40<=1.e-6)
    need(np.array_equal(fail,(smallest>=1.e-7)|(second<=1.e-6)),'Ventanas de enlace')
    np.testing.assert_array_equal(j40[~fail],shift[~fail])
    if fail.any():
        need(fail.sum()==1 and a.shape[2]==650,'Revisar el único enlace extendido')
        full=np.array([np.max(abs(np.diff(a[fail,:,j:j+12],axis=2)-np.diff(b[fail,:,:12],axis=2)))for j in range(a.shape[2]-11)])
        long=int(full.argmin())
        need(long-base==34 and full.min()<1.e-7 and np.sort(full)[1]>1.e-6 and np.isfinite(full).all(),'Caso excepcional')
        shift[fail]=long
    off=np.empty_like(a[:,:,:1])
    maxerr=0.
    for j in np.unique(shift):
        m=shift==j
        z=a[m,:,j:]-b[m,:,:a.shape[2]-j]
        off[m]=z[:,:,:20].mean(axis=-1,keepdims=True)
        maxerr=max(maxerr,float(abs(z-off[m]).max()))
    need(maxerr<1.e-7,'Las referencias no difieren solo en una constante')
    return shift,off,maxerr,float(second[~fail].min()),float(e40[~fail].max()),float(b40[~fail].min()),int(fail.sum())

def window(e,start,j=None):
    if j is None:return e[:,:,start:start+180]
    idx=np.arange(len(e))
    q=e[idx[:,None,None],np.arange(e.shape[1])[None,:,None],j[:,None,None]+np.arange(start,start+180)[None,None,:]]
    need(q.shape==(len(e),17,180),'Ventana')
    return q
def features(raw):
    need(raw.shape[1:]==(17,180),'Ventana de lectura')
    x=raw-raw.mean(axis=1,keepdims=True)
    voltage=x.reshape(len(x),17,9,20).mean(axis=-1).reshape(len(x),-1)
    f=np.arange(8,13)
    y=x-x.mean(axis=2,keepdims=True)
    t=np.arange(180)/500.
    basis=np.hanning(180)[:,None]*np.exp(-2j*np.pi*t[:,None]*f[None,:])
    proj=y.reshape(-1,180)@basis
    power=np.log(np.maximum(np.mean(abs(proj)**2,axis=1),1.e-24)).reshape(len(x),17)
    return voltage,power
def join_epochs(a,b,phase):
    x=a['trial'];y=b['trial']
    s,o,e,m,e40,m40,n40=find_shift(x,y)
    base=x.shape[2]-50
    return s,o,dict(fase=phase,n=len(s),cero=int(np.sum(s==base)),mas_uno=int(np.sum(s==base+1)),
                 menos_uno=int(np.sum(s==base-1)),otros=int((abs(s-base)>1).sum()),error_maximo=e,segundo_error_minimo=m,error40=e40,margen40=m40,largos=n40)
def compute(raw,ex,ss,long_keep=False):
    if ex==1:
        enc=raw['EEG_mem_items'];cue=raw['EEG_cue'];pulse=raw['EEG_impulse']
        r=raw['Results']
        events=[enc,cue,pulse]
    else:
        enc=raw['EEG_mem_items_sess'+str(ss)]
        cue=enc;pulse=raw['EEG_impulse1_sess'+str(ss)]
        r=raw['Results_sess'+str(ss)]
        events=[enc,pulse]
    n=len(r)
    ok=np.ones(n,dtype=bool)
    stats=[]
    for e in events:
        need(len(e['trial'])==n and np.array_equal(e['label'],enc['label']),'Ensayos o canales')
        ok&=valid(e)
    if ex==1:
        _,offset,d=join_epochs(enc,cue,'estimulo_clave')
        stats.append(d)
    else:
        offset=0.
    j,o,d=join_epochs(cue,pulse,'clave_destello'if ex==1 else 'estimulo_destello')
    stats.append(d)
    # Índice de inicio del destello en la época anterior, marcado por el inicio del solapamiento + 50 muestras.
    if not long_keep:ok&=(abs(j-(cue["trial"].shape[2]-50))<=7)
    anchor=j+50
    need(np.all(anchor-420>=0) and np.all(anchor-50<=cue['trial'].shape[-1]),'Ventanas previas')
    block=np.floor(8*np.arange(n)/n).astype(np.int8)
    result={'block':block[ok],'response':r[ok].astype(float)}
    for k,start in [('early',-420),('pre',-230)]:
        w=window(cue['trial'],start,anchor)
        result[k],result[k+'_alpha']=features((w+offset)[ok])
    z=window(pulse['trial'],100)
    result['post'],result['post_alpha']=features((z+o+offset)[ok])
    result['adjacent'],pa=features(z[ok])
    np.testing.assert_allclose(pa,result['post_alpha'],rtol=0.,atol=3.e-9)
    result['encode'],result['encode_alpha']=features(window(enc['trial'],100)[ok])
    result['shift']=j[ok]-(cue['trial'].shape[2]-50)
    for k,v in result.items():
        if k not in ('response',):need(np.isfinite(v).all(),'Entradas no finitas en '+k)
    return result,stats,dict(ensayos=n,incluidos=int(ok.sum()),solo_impulso=int(valid(pulse).sum()),
            reduccion=int(valid(pulse).sum()-ok.sum()),excluidos=int((~ok).sum()))
def cache_name(root,ex,s,ss):
    return root/'local'/f'e{ex}_s{s}_bloque{ss}.npz'
def load(root,ex,s,ss):
    with np.load(cache_name(root,ex,s,ss),allow_pickle=False)as v:
        return {k:v[k] for k in v.files}
def run(root,experiment,partial=False,long_keep=False):
    orig=root
    if long_keep:
        need(experiment==2,"Solo segundo experimento")
        root=root/"largo"
    (root/'local').mkdir(exist_ok=True,parents=True)
    stats=[];support=[]
    for row in read():
        name=row['archivo']
        if not name.startswith('Dynamic_hidden_states_exp'+str(experiment)+'_'):continue
        s=int(name.split('_')[-1].split('.')[0])
        if not (orig/name).exists() and partial:continue
        p=get(orig,row,True)
        data=loadmat(p,simplify_cells=True)[f'exp{experiment}_data']
        if s==1:print(list(data),[v.tolist() for k,v in data.items() if 'header'in k and hasattr(v,'tolist')],flush=True)
        for ss in ((1,)if experiment==1 else (1,2)):
            x,st,sv=compute(data,experiment,ss,long_keep)
            path=cache_name(root,experiment,s,ss)
            if path.exists():
                y=load(root,experiment,s,ss)
                for k,v in x.items():np.testing.assert_array_equal(y[k],v)
            else:
                if long_keep:
                    y=load(orig,experiment,s,ss)
                    if len(y['block'])==len(x['block']):
                        for k,v in x.items():np.testing.assert_array_equal(y[k],v)
                    else:
                        need(len(y['block'])+1==len(x['block']),'Exclusión extendida')
                        for k,v in x.items():np.testing.assert_allclose(y[k],v[abs(x['shift'])<=7],rtol=0.,atol=2.e-10,equal_nan=True)
                tmp=path.with_suffix('.nuevo.npz')
                np.savez(tmp,**x);os.replace(tmp,path)
            stats.extend(st);support.append(sv)
        del data
        print('Archivo verificado',name,flush=True)
    if partial:return
    q=pd.DataFrame(stats).groupby('fase').agg(sesiones=('n','size'),ensayos=('n','sum'),cero=('cero','sum'),mas_uno=('mas_uno','sum'),
        menos_uno=('menos_uno','sum'),otros=('otros','sum'),error_maximo=('error_maximo','max'),segundo_error_minimo=('segundo_error_minimo','min')).reset_index()
    v=pd.DataFrame(stats).groupby('fase').agg(sesiones=('n','size'),ensayos=('n','sum'),error_maximo_40=('error40','max'),segundo_error_minimo_40=('margen40','min'),excepcionales=('largos','sum')).reset_index()
    need(v.excepcionales.sum()==experiment-1,'Ensayos fuera de 7 muestras')
    v['incluye_excepcion']=long_keep
    output(root/'res',f'cuarenta{experiment}',v)
    u=pd.DataFrame(support)
    need(len(u)==(30 if experiment==1 else 38),'Sesiones faltantes')
    output(root/'res',f'enlace{experiment}',q)
    output(root/'res',f'muestras{experiment}',[dict(sesiones=len(u),**u.sum().to_dict(),minimo=u.incluidos.min(),maximo=u.incluidos.max())])
if __name__=='__main__':run(Path(sys.argv[1]),int(sys.argv[2]),'--parcial'in sys.argv,'--amplio'in sys.argv)
