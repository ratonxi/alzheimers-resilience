from r8_experimentos import *
names=['Oportunidades','Respuestas','Aciertos','Fallos','Empates','Silencios','Ambas','Ambas_invertidas','Descargas']
def replay(y):
    # y architecture x 4 groups x 32 lanes, reordered by current / history / test / A and C
    need(y.ndim==3 and y.shape[1:]==(4,32) and np.issubdtype(y.dtype,np.integer),'Salidas originales')
    z=y[:,1::2,:].reshape(len(y),2,2,4,2,2)
    diff=z[:,0]-z[:,1]
    sc=diff*np.array([[1,-1],[1,-1],[-1,1],[-1,1]])[None,None,:,None,:]
    tot=z.sum(axis=1)
    return sc,tot
def score(s,t):
    need(s.ndim==3 and s.shape[1:]==(4,2)and s.shape==t.shape,'Preguntas')
    cols=[np.full(len(s),8),np.sum(t>0,(1,2)),np.sum(s>0,(1,2)),np.sum(s<0,(1,2)),
          np.sum((s==0)&(t>0),(1,2)),np.sum(t==0,(1,2)),(s>0).all(2).sum(1),(s<0).all(2).sum(1),t.sum((1,2))]
    return pd.DataFrame(dict(zip(names,cols,strict=True)))
def table(a):
    d=a[['n_opportunities','n_responded','n_hits','n_wrong','n_nonzero_ties','n_silences','strict_double_hit_rate',
         'strict_double_inversion_rate','mean_bd_spikes_per_probe']].copy().reset_index(drop=True)
    d.columns=names;d[['Ambas','Ambas_invertidas']]*=4;d.Descargas*=8
    need(np.array_equal(d,d.astype(int)),'Recuentos no enteros')
    d=d.astype(int)
    need((d.Respuestas+d.Silencios==d.Oportunidades).all(),'Cuentas')
    need((d.Aciertos+d.Fallos+d.Empates==d.Respuestas).all(),'Cuentas')
    need((d.Aciertos>=2*d.Ambas).all()and(d.Fallos>=2*d.Ambas_invertidas).all(),'Dobles')
    return d
def des(d):
    k=d.sum();total=k.Oportunidades
    ratio=(d.Aciertos+d.Empates/2)/d.Respuestas.replace(0,np.nan)
    return dict(redes=len(d),**k.to_dict(),sin_respuesta=int((d.Respuestas==0).sum()),algun_doble=(d.Ambas>0).sum(),
                con_respuesta=k.Respuestas/total,correctas=k.Aciertos/total,margen=(k.Aciertos-k.Fallos)/total,
                condicion_red=ratio.mean(),condicion_conjunto=(k.Aciertos+k.Empates/2)/k.Respuestas if k.Respuestas else None,
                doble=k.Ambas*2/total,doble_inversion=k.Ambas_invertidas*2/total,ventaja_doble=(k.Ambas-k.Ambas_invertidas)*2/total)
def catalog(c):
    d=pd.read_parquet(checked8(c,RES8))
    need(len(d)==15444,'Catálogo')
    a=d[~d.record_type.eq('ARM_SUMMARY')].copy()
    a['lote']=a.batch_id.astype(int)
    a['corriente']=np.where(a.current_regime.eq('Original_Current'),'original','reducida')
    a['ayuda']=np.where(a.query_mode.eq('Unassisted_Query'),'sin_apoyo','con_apoyo')
    arms=a.arm.drop_duplicates().tolist()
    need([k.split('_')[0]for k in arms]==['Frozen','Online','AD','AD','AD','Naive','Dual'],'Orden')
    a['condicion']=a.arm.map(dict(zip(arms,ARM,strict=True)))
    return a
def metrics(c,out):
    d=catalog(c);t=[]
    for group,a in d.groupby(['record_type','condicion','window','corriente','ayuda']):
        need(len(a)==a.arch_seed.nunique()==128,'Soporte incompleto')
        for lote,h in [('todos',a),*list(a.groupby('lote'))]:
            x=table(h)
            np.testing.assert_allclose(((x.Aciertos+x.Empates/2)/x.Respuestas.replace(0,np.nan)).to_numpy(),h.cond_acc_given_response.to_numpy(),atol=1.e-12)
            t.append(dict(tipo=group[0],condicion=group[1],ventana=group[2],corriente=group[3],pregunta=group[4],lote=lote,**des(x)))
    summary=pd.DataFrame(t)
    emit(summary,out,'respuestas_equipo')
    u=summary.loc[lambda x:x.tipo.eq('ARCH_METRICS')&x.ventana.eq('Primary_200_600ms')&x.lote.eq('todos')&x.corriente.eq('original')]
    print(u[['condicion','pregunta','Aciertos','Fallos','Empates','Silencios','sin_respuesta','condicion_red','condicion_conjunto','Ambas','Ambas_invertidas']].round(5).to_string(index=False))
def shortcut(c,out):
    s=modified8(c)
    a=ast.parse(s)
    exp=next(p.value for p in a.body if isinstance(p,ast.Assign)and ast.unparse(p.targets[0])=='FWD_TOKENS')
    terms=sorted([p for p in ast.walk(exp)if isinstance(p,ast.List)],key=lambda p:(p.lineno,p.col_offset))
    t=sum([ast.literal_eval(p)for p in terms],[])
    val=np.array([['T1','T2','F1','F2'].index(k)for k in t],int)
    need(val.size==32,'Calendario')
    class M:
        def build_story_definitions(self):return [dict(tokens=z)for z in [t,t[::-1],t,t[::-1]]]
        TOK_TO_CODE=dict(T1=0,T2=1,F1=2,F2=3)
    r=[]
    for mode in ('equipo','bordes','margen','nula','control'):
        start=list(range(88000,88064))+list(range(89000,89064))
        tok=patterns(M(),start,mode)
        checks(tok,mode)
        a,b=decode(tok)
        truth=np.array([1,1,-1,-1])
        for j in range(32):
            z=b[:,:,j]*truth[None,:]
            v=z*a[:,:,j]
            r.append(dict(diseno=mode,posicion=j+1,ms=16*j,
                palabra=' '.join(('A'if i>0 else 'C')+('B'if h>0 else 'D')for i,h in zip(a[0,:,j],b[0,:,j],strict=True)) if mode in ('equipo','bordes','control')else 'variable',
                B_o_D_es_pareja_A=(z>0).mean(),mejor_regla_B_D=max((z>0).mean(),(z<0).mean()),
                B_o_D_corresponde_a_clave=(v>0).mean(),parejas=1 if mode in ('equipo','bordes','control')else 128,
                porcentaje_redes_que_admiten_atajo=np.mean(np.abs(z.mean(1))==1)))
        if mode=='equipo':
            need((b[:,:,1]==truth).all()and (b[:,-1,30]==-1).all()and (b[:,:,30]==truth).all(),'No coincide la regla')
        if mode in ('margen','nula'):
            need(np.all(z.mean(1)==0),'El patrón de B basta en alguna red')
    d=pd.DataFrame(r)
    emit(d,out,'calendarios')
    print(d.groupby('diseno').mejor_regla_B_D.mean())
if __name__=='__main__':
    root=Path(sys.argv[1])/'fijado';out=Path(sys.argv[2])
    metrics(root,out);shortcut(root,out)
