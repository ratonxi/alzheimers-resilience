"""R89. Comprobación por extremos, contrastes de las dos ramas y efecto de los centros de cálculo."""
import sys,json,hashlib
import numpy as np,pandas as pd
from pathlib import Path
from r89_ramas import BATCHES,BASE,NAMES,paths,choose,conditions,module,generate,target,options,checks,EXPECTED
from r8_reserva import maskwin,replay,des,score,detail,paired,holm8,loadjob,pexact,HELP,CURRENTS
import itertools
from functools import reduce
from math import gcd
ROOT=Path('linux89')
PREV=Path('verif8')
FIX=Path('red/fijado')
DEST=ROOT/'res'
WIN=['sp_late','sp_early','sp_cue']
KMAIN=['post','pre','interaccion']
def store(key,rows):
    f=DEST/('r89_'+key+'.tsv')
    t=pd.DataFrame(rows)
    text=t.to_csv(sep='\t',index=False,float_format='%.14g',lineterminator='\n')
    if not f.exists():
        temp=f.with_suffix('.nuevo.tsv');temp.write_text(text);temp.rename(f)
    assert f.read_text()==text
    print(f.name,len(t),flush=True)
def original(m):
    return conditions(m)
def all_present(s,mask):
    return all(paths(ROOT,s,mask,p,i,k).is_file()for p in range(4)for i in BATCHES[s]for k in range(0,64,16))
def verify_local():
    ctr=pd.read_csv(DEST/'r89_control.tsv',sep='\t')
    assert set(ctr.fase)=={0,3}and ctr.iguales.all()and not ctr.duplicated(['fase','campo']).any()
    for p in (0,3):
        f=ROOT/'control'/('control_'+NAMES[p]+'.npz')
        g=paths(ROOT,'exigente',27,p,98000,0)
        with np.load(f,allow_pickle=False)as v,np.load(g,allow_pickle=False)as w:
            x=ctr[ctr.fase==p]
            assert set(x.campo)==set(v.files)-{'meta'}==set(w.files)-{'meta'}
            assert json.loads(v['meta'].item())[-1]==EXPECTED
            for r in x.itertuples():
                u=v[r.campo];z=w[r.campo]
                assert u.shape==z.shape and u.dtype==z.dtype and u.tobytes()==z.tobytes()
                assert u.size==r.elements and hashlib.sha256(u.tobytes()).hexdigest()==r.sha256
    print('Comprobado control bit a bit',len(ctr),flush=True)
def read_r89(m,settings,s,mask,p):
    prm,op,mode=choose(settings,s,mask,p)
    meta=json.dumps([prm,op,mode,m.__name__],sort_keys=True)
    results=[]
    for i in BATCHES[s]:
        for j in range(0,64,16):
            path=paths(ROOT,s,mask,p,i,j)
            with np.load(path,allow_pickle=False) as t:
                assert t['meta'].item()==meta
                np.testing.assert_array_equal(t['seeds'],np.arange(i+j,i+j+16))
                results.append({k:t[k]for k in t.files if k!='meta'})
    out={k:np.concatenate([v[k]for v in results])for k in results[0]}
    assert all(np.isfinite(v).all()for v in out.values())
    checks(out['inputs'],mode)
    if op:assert not np.any(out['audit'][:,:,:3])
    return out
def compare(m,settings,d,s,mask,p,ratios,measures):
    if s=='nueva'or p not in [0,3]:return
    bit=mask+4*int(p==3)
    v,x,o,c=loadjob(PREV,target(s,bit),BATCHES[s])
    assert (x,o,c)==options(settings,s,bit)
    assert set(v)==set(d)
    row=dict(serie=s,mascara=mask,nivel=NAMES[p],equivalente=bit)
    for k in v:
        a=v[k];b=d[k]
        assert a.shape==b.shape and a.dtype==b.dtype
        diff=abs(a.astype(float)-b.astype(float))
        if k in ['inputs','seeds']:assert not np.any(diff)
        ratios.append(dict(**row,campo=k,n=diff.size,diferentes=(diff>0).sum(),maximo=diff.max(),media=diff.mean(),bytes_iguales=a.tobytes()==b.tobytes()))
    for interval in WIN:
        aa=maskwin(v,interval);bb=maskwin(d,interval)
        for c,h in aa:
            a=aa[c,h];b=bb[c,h]
            for name in ['Aciertos','Fallos','Ambas','Ambas_invertidas','Silencios','Empates','margen_doble']:
                wx=paired(a)if name=='margen_doble' else a[name].to_numpy(int)
                lx=paired(b)if name=='margen_doble' else b[name].to_numpy(int)
                measures.append(dict(**row,ventana=interval,corriente=CURRENTS[c],pregunta=HELP[h],medida=name,redes=len(a),
                       maquina8=wx.sum(),maquina89=lx.sum(),cambio=(lx-wx).sum(),cambian=(wx!=lx).sum(),abs_total=abs(wx-lx).sum(),maximo=abs(wx-lx).max()))
def effects(t):
    # Todas las tasas vienen sumadas sobre máscaras por red. El segundo valor almacena el divisor adicional.
    assert t.shape[0]==4
    a,b,c,d=t
    post_low=b-a;post_high=d-c;pre_low=c-a;pre_high=d-b
    po=post_low+post_high;pr=pre_low+pre_high
    np.testing.assert_array_equal(po+pr,2*(d-a))
    np.testing.assert_array_equal(post_high-post_low,pre_high-pre_low)
    np.testing.assert_array_equal(po-pr,2*(b-c))
    return dict(post=(po,2),pre=(pr,2),interaccion=(post_high-post_low,1),post_bajo=(post_low,1),post_alto=(post_high,1),
                pre_bajo=(pre_low,1),pre_alto=(pre_high,1),post_menos_pre=(b-c,1),conjunto=(d-a,1))
def metrics(d,window,c,h):
    s,t=replay(d[window]);s=s[:,c,:,h];t=t[:,c,:,h]
    a=score(s,t)
    ans=dict(margen_doble=(paired(a),4),doble=(a.Ambas.to_numpy(int),4),doble_invertida=(a.Ambas_invertidas.to_numpy(int),4),
       aciertos=(a.Aciertos.to_numpy(int),8),fallos=(a.Fallos.to_numpy(int),8),silencios=(a.Silencios.to_numpy(int),8),
       empates=(a.Empates.to_numpy(int),8),descargas=(a.Descargas.to_numpy(int),8),dos_respuestas=((t>0).all(2).sum(1),4))
    for j,key in enumerate(['A','C']):
        ans['aciertos_'+key]=((s[:,:,j]>0).sum(1),4)
        ans['fallos_'+key]=((s[:,:,j]<0).sum(1),4)
    np.testing.assert_array_equal(ans['aciertos_A'][0]+ans['aciertos_C'][0],ans['aciertos'][0])
    return a,ans
def check():
    rng=np.random.default_rng(413899)
    raw=rng.integers(-4,5,size=(4,9))
    w=effects(raw)
    for i in range(raw.shape[1]):
        z=np.array([[1.,a-.5,b-.5,(a-.5)*(b-.5)] for b,a in itertools.product(range(2),repeat=2)])
        fit=np.linalg.solve(z,raw[:,i])
        for k,r in zip(KMAIN,fit[1:],strict=True):np.testing.assert_allclose(w[k][0][i]/w[k][1],r)
    v=np.array([0,2,7,-4,-1])
    signs=np.array(list(itertools.product([-1,1],repeat=len(v))))
    assert np.mean(abs(signs@v)>=abs(v.sum()))==pexact(v)
    print('Contrastes comprobados por regresión y signos por enumeración.',flush=True)
def contrast_data(table,main_only=False):
    tests=[];single=[];contributions=[]
    for s in BATCHES:
        units=[('cuatro',BASE)]+([('alterada',[0])]if s!='origen'else[])
        for name,ids in units:
            for win,c,h in itertools.product(WIN,range(2),range(2)):
                row=dict(serie=s,estado=name,ventana=win,corriente=CURRENTS[c],pregunta=HELP[h])
                cols=table[s,ids[0],0,win,c,h].keys()
                for lab in cols:
                    mat=[]
                    for mask in ids:
                        e=[table[s,mask,p,win,c,h][lab]for p in range(4)]
                        den=e[0][1]
                        assert all(w==den for a,w in e)
                        y=np.stack([a for a,_ in e]).astype(np.int64)
                        mat.append(y)
                        if lab in ['margen_doble','aciertos','fallos','silencios']:
                            for k,(v,n)in effects(y).items():
                                single.append(dict(**row,medida=lab,mascara=mask,contraste=k,estimacion=v.mean()/(n*den),suben=(v>0).sum(),bajan=(v<0).sum()))
                    whole=np.stack(mat).sum(0)
                    for key,(z,scale)in effects(whole).items():
                        divisor=den*scale*len(ids)
                        header=dict(**row,medida=lab,contraste=key)
                        v=z/divisor
                        stats=dict(estimacion=v.mean(),redes=len(v),suben=(v>0).sum(),bajan=(v<0).sum(),iguales=(v==0).sum())
                        contributions.append(dict(**header,**stats))
                        if win!='sp_late' or lab!='margen_doble':continue
                        major=s!='origen'and name=='cuatro'and key in KMAIN
                        div=reduce(gcd,np.abs(z),divisor)
                        vv=detail(z//div,divisor//div)
                        np.testing.assert_allclose(vv['diferencia'],stats['estimacion'])
                        tests.append(dict(**header,principal=major,**vv))
    t=pd.DataFrame(tests)
    assert t.principal.sum()==24 and len(t)==180
    t.loc[t.principal,'holm24']=holm8(t.loc[t.principal,'p'])
    t['holm180']=holm8(t.p)
    return t,single,contributions
def main(complete=True):
    check();verify_local()
    model=module(generate(FIX),ROOT/'ecuaciones')
    settings=original(model)
    assert model.__name__=='r89_b02e03dc216aff92'
    idx=[];ratios=[];measures=[];slots=[];raw={};inputs={}
    for s in BATCHES:
        for mask in (BASE if s=='origen'else BASE+[0]):
            if not all_present(s,mask):
                if complete:raise ValueError((s,mask,'pendiente'))
                continue
            idx.append((s,mask))
            for p in range(4):
                z=read_r89(model,settings,s,mask,p)
                compare(model,settings,z,s,mask,p,ratios,measures)
                if s not in inputs:inputs[s]=z['inputs']
                np.testing.assert_array_equal(z['inputs'],inputs[s])
                for win,c,h in itertools.product(WIN,range(2),range(2)):
                    a,values=metrics(z,win,c,h)
                    raw[s,mask,p,win,c,h]=values
                    slots.append(dict(serie=s,mascara=mask,nivel=NAMES[p],ventana=win,corriente=CURRENTS[c],pregunta=HELP[h],**des(a)))
            print('Conjunto comprobado',s,mask,flush=True)
    print('Completos',len(idx),'de 14',flush=True)
    if not complete:
        print('Diagnóstico provisional. No se estiman contrastes.',len(ratios),len(measures),len(slots),flush=True)
        return
    assert len(idx)==14 and len(slots)==14*4*12
    t,one,profiles=contrast_data(raw)
    store('diagonales',ratios)
    store('portabilidad',measures)
    store('esquinas',slots)
    store('contrastes',t)
    store('por_estado',one)
    store('perfiles',profiles)
    print(t[t.principal][['serie','corriente','pregunta','contraste','diferencia','li','ls','holm24','holm180']].round(5).to_string(index=False),flush=True)
if __name__=='__main__':main('--completo'in sys.argv)
