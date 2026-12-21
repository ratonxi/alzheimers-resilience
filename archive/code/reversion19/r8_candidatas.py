"""Prueba de las tres lecturas de la asociación y de la retirada de cambios aprendidos."""
from r8_intercambio_medidas import *
def collected(root,series,groups):
    records=[];scores={};v0={}
    for s in STORIES:
        for g in groups:
            key=(s,0,g)
            v,prm=recover(root,key,series)
            if g==0:v0[s]=(v,prm)
            need(v0[s][1]==prm,'Solo se puede cambiar la ayuda')
            equal_early(v,v0[s][0],key)
            if g==3:
                np.testing.assert_array_equal(v['sp_cue'],v0[s][0]['sp_cue'].reshape(128,4,8,2,2)[:,:,:,0:1,:].repeat(2,axis=3).reshape(128,4,32))
            if s!='margen':
                np.testing.assert_array_equal(v['seeds'],v0['margen'][0]['seeds'])
                if s=='fija':
                    np.testing.assert_array_equal(v['inputs'],v0['margen'][0]['inputs'])
                    need(not v['changes'][...,0].any(),'Pesos congelados')
            if series=='inicial'and g==0:
                prev,p,_,_=loadjob(root,ORIG[s],SERIES[series])
                need(p==prm,'Modelo de origen')
                for k,arr in prev.items():np.testing.assert_array_equal(arr,v[k],err_msg=k)
            records+=savedesc(v,key,series)
            for win in WINS:
                d=third(v[win]);b=maskwin(v,win)
                for k,x in d.items():
                    c,h=k;y=b[k]
                    need((x.Aciertos<=y.Aciertos).all() and (x.Ambas<=y.Ambas).all(),'Candidata adicional')
                    need((x.Ambas_invertidas<=y.Ambas_invertidas).all(),'Inversiones')
                    if g and not h:
                        pd.testing.assert_frame_equal(x,scores[s,0,win,c,h])
                    scores[s,g,win,c,h]=x
    return records,scores
def policies(root,out,series,late=False):
    if late:need(series=='inicial','Sonda tardía')
    groups=[0,1,2]+([3]if late else[])
    desc,s=collected(root,series,groups)
    tests=[];ctrl=[];others=[]
    for c in range(2):
        def readscore(story,g,h=1):return s[story,g,'sp_late',c,h]
        for g in ([3]if late else[1,2]):
            row=readscore('margen',g)
            for b in [0,1]:
                ref=readscore('margen',0,b)
                key=dict(serie=series,corriente=CURRENTS[c],ayuda=GATES[g],comparador='binario'if b else'sin_apoyo')
                tests.append(dict(**key,**detail(paired(row)-paired(ref))))
                for label in ('Aciertos','Fallos','Empates','Silencios','Distractor','Otra_pareja','Ambas','Ambas_invertidas','Dos_fallos'):
                    den=4. if label in ('Ambas','Ambas_invertidas','Dos_fallos')else 8.
                    d=(row[label]-ref[label]).to_numpy(np.int64)
                    others.append(dict(**key,variable=label,**detail(d,den)))
        for g,h in ([(3,1)] if late else[(0,0),(0,1),(1,1),(2,1)]):
            row=readscore('margen',g,h)
            for name in ['nula','fija']:
                ref=readscore(name,g,h)
                key=dict(serie=series,corriente=CURRENTS[c],ayuda=GATES[g]if h else'sin_apoyo',comparador=name)
                ctrl.append(dict(**key,**detail(paired(row)-paired(ref))))
    x=family(tests,4 if late else 8)
    d=pd.DataFrame(desc)
    if late:d=d[d.ayuda.eq('posterior')]
    y=family(ctrl,4 if late else 16)
    z=family(others,len(tests)*9)
    pre='posterior_' if late else'candidatas_'+series+'_'
    for k,t in [('efectos',x),('controles',y),('componentes',z),('decisiones',d)]:emit(t,out,pre+k)
    print(x[['serie','corriente','ayuda','comparador','diferencia','li','ls','holm']].round(6).to_string(index=False),flush=True)
    mask=d.estado.eq('margen')&d.opciones.eq(3)&d.ventana.eq('sp_late')&d.corriente.eq('original')
    print(d.loc[mask,['ayuda','pregunta','Aciertos','Fallos','Distractor','Empates','Silencios','Ambas','Ambas_invertidas','Dos_fallos']].to_string(index=False),flush=True)
def components(root,out):
    base,p=recover(root,('margen',0,0),'inicial')
    rows=[];stats0=[];checks0=[];deletions=[]
    for key in suite('especial'):
        s,e,g=key
        v,prm=recover(root,key,'inicial')
        need(p==prm,'Parámetros')
        equal_early(v,base,key)
        counts=v['changes']
        deletions.append(counts[...,6])
        for c in range(2):
            u=counts[:,4*c:4*c+4]
            checks0.append(dict(cambio=EXTRA[e],corriente=CURRENTS[c],total=u[...,0].sum(),borrados=u[...,6].sum(),
             fraccion=u[...,6].sum()/u[...,0].sum(),tras_cambio=u[...,4].sum(),realce=u[...,8].sum(),depresion=u[...,9].sum()))
        rows+=savedesc(v,key,'inicial')
        for k,r,ref in [(2,maskwin(v),maskwin(base)),(3,third(v['sp_late']),third(base['sp_late']))]:
            for (c,h),t in r.items():
                label=dict(opciones=k,corriente=CURRENTS[c],pregunta=HELP[h],cambio=EXTRA[e])
                stats0.append(dict(**label,**detail(paired(t)-paired(ref[c,h]))))
    for j in (0,2,4):np.testing.assert_array_equal(deletions[j]+deletions[j+1],base['changes'][...,0])
    x=family(stats0,48)
    for k,j in [('enlaces',checks0),('efectos',x),('decisiones',rows)]:emit(pd.DataFrame(j),out,'mecanismo_'+k)
    print(x[(x.opciones==2)&x.pregunta.eq('con_apoyo')][['cambio','corriente','diferencia','li','ls','holm']].round(6).to_string(index=False),flush=True)
if __name__=='__main__':
    root,out=map(Path,sys.argv[1:3])
    for key in sys.argv[3:]:
        if key in SERIES:policies(root,out,key)
        elif key=='posterior':policies(root,out,'inicial',True)
        elif key=='mecanismo':components(root,out)
        else:raise ValueError(key)
