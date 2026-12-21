"""Intercambios posteriores al intervalo. Se cuenta cada red una sola vez en cada contraste."""
from r8_intercambio import *
from r8_reserva import *
SERIES={'inicial':(98000,99000),'nueva':(101000,102000)}
HOLD='r8_swap_0d724661ab9b2eda'
ORIG=dict(margen='prueba_dura',nula='control_duro',fija='prueba_dura_fija')
def recover(root,t,series):
    merged=[]; meta=None;s,e,g=t
    for sb in SERIES[series]:
        for lo in range(0,64,16):
            p=root/'intercambio'/f'{identifier(t)}_{sb}_{lo}_{lo+16}.npz'
            with np.load(p,allow_pickle=False)as f:
                msg=f['meta'].item()
                if meta is None:meta=msg
                need(msg==meta,'Mismo modelo y plantilla')
                np.testing.assert_array_equal(f['seeds'],np.arange(sb+lo,sb+lo+16))
                merged.append({k:f[k]for k in f.files if k!='meta'})
    v={k:np.concatenate([z[k]for z in merged])for k in merged[0]}
    prm,op,mode,module,group,repl,gate=json.loads(meta)
    need((group,repl,gate)==t and module==HOLD and op==1 and prm['ibd_post_frac']==0,'Versión o parámetros')
    need(mode==('nula'if s=='nula'else 'margen')and (prm['eta_plast']==0)==(s=='fija'),'Historia')
    checks(v['inputs'],mode)
    verify_swap(v,e)
    return v,prm

def third(y):
    # Pregunta 0, A. Pregunta 1, C. La otra clave es la tercera candidata en cada pregunta.
    n=len(y)
    z=y.astype(np.int64).reshape(n,4,2,4,2,2)
    s,t=replay(y)
    a=(t+s)//2;b=(t-s)//2
    d=np.stack([z[:,2,...,0],z[:,0,...,1]],axis=-1)
    target=np.array([[1,3],[1,3],[3,1],[3,1]])
    need(np.all(y>=0),'Recuentos negativos')
    for j in range(4):
        for q in range(2):
            np.testing.assert_array_equal(a[:,:,j,:,q],z[:,target[j,q],:,j,:,q])
            np.testing.assert_array_equal(b[:,:,j,:,q],z[:,4-target[j,q],:,j,:,q])
    out={}
    for c in range(2):
        for h in range(2):
            alpha,beta,other=(u[:,c,:,h]for u in (a,b,d))
            total=alpha+beta+other
            hit=(alpha>beta)&(alpha>other)
            inv=(beta>alpha)&(beta>other)
            dist=(other>alpha)&(other>beta)
            miss=inv|dist
            tie=~(hit|miss)&(total>0)
            top_wrong_tie=tie&(beta==other)&(alpha<other)
            def cnt(w):return w.sum((1,2))
            def pair(w):return w.all(2).sum(1)
            cols=[np.full(n,8),cnt(total>0),cnt(hit),cnt(miss),cnt(tie),cnt(total==0),pair(hit),pair(inv),cnt(total)]
            u=pd.DataFrame(dict(zip(names,cols,strict=True)))
            u['Otra_pareja']=cnt(inv)
            u['Distractor']=cnt(dist)
            u['Dos_fallos']=pair(miss)
            u['Dos_distractores']=pair(dist)
            u['Alguna_equivocada']=miss.any(2).sum(1)
            u['Empate_fallos']=cnt(top_wrong_tie)
            need((u[['Aciertos','Fallos','Empates','Silencios']].sum(axis=1)==8).all(),'Cierre')
            need((u.Otra_pareja+u.Distractor==u.Fallos).all(),'Opciones')
            out[c,h]=u
    return out

def savedesc(v,t,series):
    s,e,g=t
    rows=[]
    for win in ('sp_cue','sp_early','sp_late'):
        for k,r in [(2,maskwin(v,win)),(3,third(v[win]))]:
            for (c,h),u in r.items():
                a=des(u)
                if k==3:
                    a['condicion_red']=None
                    a['condicion_conjunto']=None
                rows.append(dict(serie=series,estado=s,cambio=EXTRA[e],ayuda=GATES[g],opciones=k,ventana=win,corriente=CURRENTS[c],pregunta=HELP[h],**a))
    return rows
def family(df,n):
    t=pd.DataFrame(df)
    need(len(t)==n,'Tamaño de la familia')
    t['holm']=holm8(t.p)
    return t
def swap(root,out,series):
    full=[];audit=[];tests=[];scoremap={}
    base=None
    for t in suite('pesos'):
        s,e,g=t;v,prm=recover(root,t,series)
        if base is None:
            base=v;prem=prm
            if series=='inicial':
                ref,old,op,mode=loadjob(root,'prueba_dura',SERIES[series])
                need(old==prm,'Parámetros de consulta')
                for k in ref:np.testing.assert_array_equal(ref[k],v[k],err_msg=k)
        equal_early(v,base,t)
        need(prem==prm,'Cambio de parámetros')
        full+=savedesc(v,t,series)
        scoremap[e]=maskwin(v)
        r=v['changes']
        for c in range(2):
            m=r[:,4*c:4*c+4].sum((0,1))
            audit.append(dict(serie=series,cambio=EXTRA[e],corriente=CURRENTS[c],original=m[0],tras_cambio=m[4],distintos=m[5],borrados=m[6],realces=m[8],depresiones=m[9]))
    for c,h in scoremap[0]:
        w=np.stack([paired(scoremap[k][c,h])for k in range(5)])
        for k,raw,den in [('pesos',w[0]+w[1]-w[2]-w[3],16.),('estado',w[0]+w[1]+w[2]+w[3],16.),
                          ('borrar_frente_intacto',w[4]-w[0],4.)]:
            tests.append(dict(serie=series,corriente=CURRENTS[c],pregunta=HELP[h],efecto=k,**detail(raw,den)))
        np.testing.assert_array_equal((w[0]+w[1]-w[2]-w[3])+(w[0]+w[1]+w[2]+w[3]),2*(w[0]+w[1]))
    a=family(tests,12)
    print(a[['serie','corriente','pregunta','efecto','diferencia','li','ls','holm']].round(6).to_string(index=False),flush=True)
    for k,b in [('pesos',a),('consultas',pd.DataFrame(full)),('enlaces',pd.DataFrame(audit))]:
        emit(b,out,'intercambio_'+series+'_'+k)
if __name__=='__main__':
    args=list(map(Path,sys.argv[1:3]))
    for series in SERIES:swap(*args,series)
