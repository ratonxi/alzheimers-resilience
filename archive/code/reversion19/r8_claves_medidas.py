"""Por qué cambia la elección cuando se da apoyo a la otra pista."""
from r8_claves import *
HOLD3='r8_keys_700bb755a1f5fd6b'
def reassemble(root,series,block):
    ref,prm=recover(root,('margen',0,0),series)
    stamp=json.dumps([prm,1,'margen',HOLD3,series,block,SETS[block]],sort_keys=True)
    parts=[]
    for sb in SERIES[series]:
        for lo in range(0,64,16):
            hi=lo+16
            p=root/'tercera'/f'set{block}_{sb}_{lo}_{hi}.npz'
            with np.load(p,allow_pickle=False)as f:
                need(f['meta'].item()==stamp,'Metadatos incompatibles')
                r={k:f[k]for k in f.files if k!='meta'}
            np.testing.assert_array_equal(r['seeds'],np.arange(sb+lo,sb+hi))
            validate(root,block,series,sb,lo,hi,r)
            parts.append(r)
    v={k:np.concatenate([x[k]for x in parts])for k in parts[0]}
    np.testing.assert_array_equal(v['seeds'],ref['seeds'])
    return v
def summaries(root,series,blocks=5):
    rows=[];stats0={};swaps=[];anchor=None
    for block in range(blocks):
        v=reassemble(root,series,block)
        total=v['routes']
        check_routes(v,block)
        if anchor is None:anchor=total.copy()
        else:np.testing.assert_array_equal(total[...,[0,2]],anchor[...,[0,2]])
        for c in range(2):
            u=total[:,4*c:4*c+4,:,:]
            linked,distinct,initial,final,bad0,bad1=u.sum((0,1,2))
            need(bad0+bad1==0 and initial==final,'Prueba de enlace')
            swaps.append(dict(serie=series,corriente=CURRENTS[c],par=block,preguntas=128*4*2,enlaces=linked,
                       cambiados=distinct,no_nulos_origen=initial,no_nulos_final=final,
                       incorrectos=bad0,inesperados=bad1,fraccion=distinct/linked))
        for win in WINS:
            for k,tree in [(2,maskwin(v,win)),(3,third(v[win]))]:
                for (c,h),t in tree.items():
                    key=SETS[block][h]
                    a=des(t)
                    if k==3:a.update(condicion_red=None,condicion_conjunto=None)
                    rows.append(dict(serie=series,par=block,intervencion=key,opciones=k,ventana=win,corriente=CURRENTS[c],**a))
                    stats0[win,k,c,key]=t
    for key in list(stats0):
        win,k,c,label=key
        if k!=3:continue
        b=stats0[win,2,c,label];t=stats0[key]
        for col in ('Aciertos','Ambas','Ambas_invertidas'):need((t[col]<=b[col]).all(),'Candidata adicional')
    return pd.DataFrame(rows),pd.DataFrame(swaps),stats0
def contrasts(x):
    full,noisy,more,low,same,studied,off1,on1,off2,on2=[x[k]for t in SETS for k in t]
    n=len(full)
    need(n==128,'Arquitecturas')
    principal={'reducir_dos':low-full,'tercera_baja':noisy-low,'tercera_alta':more-full,
               'interaccion_tercera_alta_menos_baja':(more-full)-(noisy-low),
               'propia_frente_tercera':same-noisy,'estudiada_frente_tercera':studied-noisy,
               'cambio_por_activar_opuesta':(on2-on1)-(off2-off1)}
    control={'sin_estimulo_X1':off1-low,'sin_estimulo_X2':off2-low,'con_estimulo_X1':on1-noisy,
          'con_estimulo_X2':on2-noisy,'X2_menos_X1_sin':off2-off1,'X2_menos_X1_con':on2-on1,'total':noisy-full}
    np.testing.assert_array_equal(principal['reducir_dos']+principal['tercera_baja'],control['total'])
    np.testing.assert_array_equal(principal['cambio_por_activar_opuesta'],control['X2_menos_X1_con']-control['X2_menos_X1_sin'])
    return principal,control
def infer_series(root,out,series):
    df,links,s=summaries(root,series)
    main=[];ctrl=[];secondary=[];counts=[]
    for k in (3,2):
        for c in range(2):
            z={name:s['sp_late',k,c,name] for pair in SETS for name in pair}
            first,second=contrasts({key:paired(t) for key,t in z.items()})
            base=dict(serie=series,corriente=CURRENTS[c],opciones=k)
            for ls,record in [(first,main if k==3 else secondary),(second,ctrl)]:
                for name,raw in ls.items():
                    record.append(dict(**base,prueba=name,**detail(raw)))
            if k!=3:continue
            for field in ('Aciertos','Fallos','Empates','Silencios','Distractor','Otra_pareja','Ambas','Ambas_invertidas','Dos_fallos'):
                div=4. if field in ('Ambas','Ambas_invertidas','Dos_fallos')else 8.
                values,_=contrasts({key:t[field].to_numpy(np.int64)for key,t in z.items()})
                for name,raw in values.items():counts.append(dict(**base,prueba=name,variable=field,**detail(raw,div)))
    tests=family(main,14)
    for k,t in [('efectos',tests),('controles',family(ctrl,28)),('binarias',family(secondary,14)),('medidas',family(counts,14*9)),('decisiones',df),('enlaces',links)]:
        emit(t,out,'claves_'+series+'_'+k)
    show=df[(df.ventana=='sp_late')&(df.opciones==3)&(df.corriente=='original')]
    print(show[['intervencion','Aciertos','Fallos','Empates','Silencios','Ambas','Ambas_invertidas','Distractor','Otra_pareja']].to_string(index=False),flush=True)
    print(tests.loc[tests.corriente.eq('original'),['prueba','diferencia','li','ls','holm']].round(5).to_string(index=False),flush=True)
def unit():
    rng=np.random.default_rng(8648)
    d={k:rng.integers(-4,5,size=128)for s in SETS for k in s}
    a,b=contrasts(d)
    need(len(a)==len(b)==7,'Número de contrastes')
    for s in SETS:
        d0={k:np.ones(128,dtype=int)for t in SETS for k in t}
        for tests in contrasts(d0):
            for u in tests.values():need(not u.any(),'Efecto espurio')
    r=np.zeros((16,8,2,6),int)
    r[:,:,:,2]=np.broadcast_to(np.arange(8)[None,:,None]+30,(16,8,2))
    r[...,0]=60
    for op in range(5):
        r[...,1]=int(op>=3)
        for j in range(8):r[:,j,:,3]=r[:,j^(op-2 if op>=3 else 0),:,2]
        check_routes(dict(routes=r,seeds=np.arange(16)),op)
    print('Pruebas de contraste y ejes correctas',flush=True)
if __name__=='__main__':
    unit()
    for series in sys.argv[3:]:infer_series(Path(sys.argv[1]),Path(sys.argv[2]),series)
