"""R8. ¿Qué ocurre con cada pregunta y con su pareja cuando cambian los parámetros?"""
from r8_cinco_medidas import *
from pathlib import Path
import sys
TRANS=((0,31),(0,4),(0,16),(0,20),(0,24),(4,20),(16,20),(20,28),(24,28),(28,31))
LABELS=['silencio','acierto','fallo','empate']
DUOS=['+'.join(k)for k in itertools.product(LABELS,repeat=2)]
def category(s,t):
    assert s.shape==t.shape==(128,2,4,2,2) and np.all(abs(s)<=t),(s.shape,t.shape,s.dtype,t.dtype)
    return np.select([t==0,s>0,s<0],[0,1,2],default=3).astype(np.int16)
def both(x):return x[:,:,0]*4+x[:,:,1]
def labels(x):
    assert x.shape==(128,4,2)
    duo=both(x)
    w=(x==1)
    u=w[:,:,0].sum(axis=1)
    v=w[:,:,1].sum(axis=1)
    same=(duo==5).sum(axis=1)
    # Todas las cantidades enteras se dividen por 16. A y C reciben las mismas cuatro historias.
    tab=dict(aciertos=(u+v)*2,errores=(x==2).sum((1,2))*2,silencios=(x==0).sum((1,2))*2,
        empates=(x==3).sum((1,2))*2,doble=same*4,doble_inversion=(duo==10).sum(1)*4,
        dos_respuestas=(x>0).all(2).sum(1)*4,acierto_A=u*4,acierto_C=v*4,diferencia_A_C=(u-v)*4,
        esperable=u*v,exceso=4*same-u*v)
    np.testing.assert_array_equal(tab['aciertos']+tab['errores']+tab['silencios']+tab['empates'],np.full(128,16))
    np.testing.assert_array_equal(tab['doble'],tab['esperable']+tab['exceso'])
    for j,key in enumerate(['margen_A','margen_C']):
        tab[key]=4*((x[:,:,j]==1).sum(axis=1)-(x[:,:,j]==2).sum(axis=1))
    tab['margen_doble']=tab['doble']-tab['doble_inversion']
    return tab
def observed(root,series,ref):
    starts=COHORTS[series];out={};basic={}
    for job in ['alterada','referencia']:
        _,prm,op,mode=loadjob(root,job,keys=['seeds'])
        basic[job]=prm,op,mode
    ref0=None
    for bit in range(32):
        job=target(series,bit)
        v,prm,op,mode=loadjob(root,job,starts)
        assert (prm,op,mode)==options(basic,series,bit)
        checks(v['inputs'],mode)
        if ref0 is None:ref0=v['inputs']
        np.testing.assert_array_equal(ref0,v['inputs'])
        s,t=replay(v['sp_late'])
        cats=category(s,t)
        for c,h in itertools.product(range(2),repeat=2):
            x=cats[:,c,:,h]
            k=series,bit,CURRENTS[c],HELP[h]
            r=ref.loc[k]
            vv=score(s[:,c,:,h],t[:,c,:,h])
            for i in names:assert vv[i].sum()==r[i],(k,i)
            assert int((x==1).sum())==r.Aciertos and int((x==0).sum())==r.Silencios
            assert int((both(x)==5).sum())==r.Ambas and int((both(x)==10).sum())==r.Ambas_invertidas
            out[bit,c,h]=x
    return out
def movements(a,b,meta):
    results=[]
    for tag,x,y,lv in [('ambas',both(a),both(b),DUOS),('A',a[:,:,0],b[:,:,0],LABELS),('C',a[:,:,1],b[:,:,1],LABELS)]:
        n=len(lv)
        z=x*n+y
        count=np.bincount(z.ravel(),minlength=n*n).reshape(n,n)
        assert count.sum()==512
        for i,j in itertools.product(range(n),repeat=2):
            if count[i,j]==0:continue
            u=(z==i*n+j).sum(axis=1)
            assert count[i,j]==u.sum()
            results.append(dict(**meta,dimension=tag,antes=lv[i],despues=lv[j],n=int(count[i,j]),redes=int((u>0).sum())))
    return results
def difference(a,b):
    old=both(a)==5;new=both(b)==5
    ok=a==1;after=b==1
    vec=dict(conservados=(ok&after).sum(),nuevos=(~ok&after).sum(),perdidos=(ok&~after).sum(),
          fallo_acierto=((a==2)&after).sum(),fallo_silencio=((a==2)&(b==0)).sum(),acierto_silencio=(ok&(b==0)).sum(),
          silencio_acierto=((a==0)&after).sum(),ambos_iniciales=old.sum(),ambos_finales=new.sum(),ambos_ganados=(~old&new).sum(),
          ambos_perdidos=(old&~new).sum(),ganados_desde_uno=(new&(ok.sum(2)==1)).sum(),ganados_desde_cero=(new&(ok.sum(2)==0)).sum())
    assert vec['ambos_ganados']==vec['ganados_desde_uno']+vec['ganados_desde_cero']
    assert after.sum()==ok.sum()+vec['nuevos']-vec['perdidos']
    return vec
def stats_block(v,den):
    z=np.asarray(v,np.int64)
    assert np.array_equal(v,z)
    div=reduce(gcd,np.abs(z),den)
    x=z//div
    exact=abs(x).sum()<=3600
    d=detail(x,den//div,exact)
    return dict(**d,exacto=exact)
def test():
    rng=np.random.default_rng(907132)
    x=rng.integers(0,4,size=(128,4,2))
    t=labels(x)
    a=x[:,:,0]==1;b=x[:,:,1]==1
    val=np.stack([(a&b[:,p]).sum(axis=1)for p in permutations(range(4))]).mean(axis=0)/4
    np.testing.assert_allclose(val,t['esperable']/16)
    assert difference(x,x)['perdidos']==0
    assert sum(r['n']for r in movements(x,x,{}))==1536
    print('Identidades y permutaciones de las cuatro historias comprobadas.',flush=True)
def run(root):
    ref=pd.read_csv(root/'res/r8_cinco_vertices.tsv',sep='\t').set_index(['serie','mascara','corriente','pregunta'])
    tables={k:[]for k in ['flujos','balance','puntos','efectos','interaccion']}
    for series in COHORTS:
        d=observed(root,series,ref)
        print(series,'datos comprobados',flush=True)
        for c in range(2):
            hvals={}
            for h in range(2):
                info=dict(serie=series,corriente=CURRENTS[c],pregunta=HELP[h])
                for low,high in TRANS:
                    a=d[low,c,h];b=d[high,c,h];meta=dict(**info,inicio=low,fin=high)
                    tables['flujos']+=movements(a,b,meta)
                    tables['balance'].append(dict(**meta,**difference(a,b)))
                if h==1:
                    for m in sorted(set(itertools.chain(*TRANS))):
                        a=d[m,c,0];b=d[m,c,1]
                        meta=dict(serie=series,corriente=CURRENTS[c],pregunta='efecto_apoyo',inicio=m,fin=m)
                        tables['flujos']+=movements(a,b,meta)
                        tables['balance'].append(dict(**meta,**difference(a,b)))
                summaries=[labels(d[m,c,h])for m in range(32)]
                for m,obj in enumerate(summaries):
                    tables['puntos'].append(dict(**info,mascara=m,**{k:v.mean()/16. for k,v in obj.items()}))
                for label in summaries[0]:
                    y=np.stack([r[label]for r in summaries])
                    total,_,combi=shapley(y)
                    for j in [2,4]:
                        x=total[j]/(16.*120.)
                        tables['efectos'].append(dict(**info,medida=label,factor=FACTOR[j],n=len(x),estimacion=x.mean(),suben=(x>0).sum(),bajan=(x<0).sum()))
                    v,den=combi[(2,4)];assert den==8
                    hvals[label,h]=v
            for label in summaries[0]:
                for tag,v in [(HELP[0],hvals[label,0]),(HELP[1],hvals[label,1]),('efecto_apoyo',hvals[label,1]-hvals[label,0])]:
                    tables['interaccion'].append(dict(serie=series,corriente=CURRENTS[c],pregunta=tag,medida=label,**stats_block(v,16*8)))
    y=pd.DataFrame(tables['interaccion'])
    y['holm']=holm8(y.p)
    tables['interaccion']=y
    for k,arr in tables.items():
        emit(pd.DataFrame(arr),root/'res','trans_'+k)
        print(k,len(arr),flush=True)
    s=y[y.serie.eq('exigente')&y.corriente.eq('original')&y.pregunta.eq('con_apoyo')]
    print(s[['medida','diferencia','li','ls','p','holm']].round(6).to_string(index=False),flush=True)
if __name__=='__main__':test();run(Path(sys.argv[1]))
