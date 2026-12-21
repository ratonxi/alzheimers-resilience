"""Índice de cultivo congelado en dos atlas. Modelos por persona y región."""
from r84_liu_regiones import analysis,repeat_test,stage,DB,NAMES,BRAIN,KEY,SUBG
from r90_sea_datos import SD,FOUR,AREA,SA,VARS90
from r90_programa import *
ACT='GABA240_100'
TARGETS90=[ACT,'coef','logVGF','logSCG2']
Y90=['coef','logVGF','logSCG2','logRUNX2','suma','dif']
PRIMARY=['Pvalb','Sst','Lamp5','Vip']
QVIS=['prof','logcells','multi']
DEMO=['edad','sexo','pmi']
TISSUE=['AT8','placas','NeuN']
STAGES=['temprana','avanzada']
def getdata(atlas):
    if atlas.startswith('sea'):
        code=atlas.split('_')[-1]
        q=pd.read_parquet(SD/('valores_'+code+'.parquet'))
        p=pd.read_csv(SA.parent/'sec_memoria.tsv',sep='\t')
        assert len(p)==84 and p.memoria.notna().sum()==69
        v=q.join(p,on='pid',validate='many_to_one')
        v['sexo']=v.mujer.astype(float)
        assert v.pmi.notna().all()
        _,m=__import__('r90_sea_origen').npdata()
        check=v[v.zona=='ITG']
        np.testing.assert_allclose(check.AT8_ITG,check.AT8,equal_nan=True)
        tx='reunido'
        kk=PRIMARY
    else:
        v=pd.read_parquet(DB/'actividad/valores.parquet')
        v['prof']=np.log(v.U)
        v['logcells']=np.log(v.nR)
        v['multi']=v.multiR
        v['n']=v.nR
        v['suma']=np.log2(.5+1.e6*(v.VGF+v.SCG2)/v.total)
        v['dif']=v.logVGF-v.logSCG2
        v['coef0']=np.log2(v.VGF.where(v.ambos)/v.SCG2.where(v.ambos))
        v['metodo']='reunido'
        tx='reunido'
        kk=SUBG
    v['temprana']=v.etapa.eq('earlyAD').astype(float)
    v['avanzada']=v.etapa.eq('lateAD').astype(float)
    assert v.groupby('pid').etapa.nunique().max()==1
    assert not v.duplicated(KEY+['metodo']).any()
    assert v[DEMO+QVIS+Y90+[ACT]].notna().all().all()
    return v,kk
def covars90(d,sea,tag,task):
    # La patología cerebral global es resultado de grupo en las comparaciones de estadio y covariable en las de ARN.
    if tag=='simple':return []
    z=DEMO+QVIS+(['rinlocal','ht']if sea else [])
    if task=='actividad':
        if sea and tag!='sin_local':z+=TISSUE
        if not sea or tag=='etapa':z+=STAGES
    elif tag=='local'and sea:z+=TISSUE
    if tag=='volumen'and sea:z+=['inferior']
    if tag in ['control','mezcla']:
        z+=['balance','genome','q30']if sea else['mt','J']
    if tag=='mezcla':z+=[g for g in d.columns if g.startswith('mix')and d[g].notna().all()]
    if tag=='estres':z+=['estres']
    if tag=='indice':z+=[ACT]
    assert len(set(z))==len(z)
    return z
def byplace(d):
    for k,t in d.groupby('zona',sort=True,observed=True):
        if len(t)>=15:yield k,'zona',t
    if d.zona.nunique()>1:
        yield 'todas','conjunto',d
        yield 'todas','dentro',d
def information(d):
    return dict(total_nucleos=int(d.n.sum()),ambos=int(d.ambos.sum()),fraccion_ambos=d.ambos.mean()if len(d)else np.nan,
        referencia=d.loc[d.etapa.eq('nonAD'),'pid'].nunique(),temprana=d.loc[d.etapa.eq('earlyAD'),'pid'].nunique(),
        avanzada=d.loc[d.etapa.eq('lateAD'),'pid'].nunique(),regiones=d.zona.nunique())
def trial(d,how,tag,x,yy,z,task,ordinal=False):
    data=d.dropna(subset=list(dict.fromkeys([x,*yy,*z])))
    if how=='dentro':
        data=data.loc[data.pid.duplicated(keep=False)]
    patch=information(data)
    patch['fuera']=len(d)-len(data)
    if task=='estadio'and not ordinal:
        ok=min(patch['referencia'],patch['avanzada'])>=6
    else:ok=True
    patch['etapa_suficiente']=ok
    if not ok or data.pid.nunique()<15 or data.ambos.mean()<.5:
        r=[dict(n=len(data),personas=data.pid.nunique(),estimable=False,principal=False)for _ in yy]
    else:
        w=1./data.groupby('pid').pid.transform('size').to_numpy()if tag=='persona'else None
        r=analysis(data[x],data[yy],data[z].to_numpy(float),data.pid,data.zona,how,w)
    return [dict(objetivo=k,predictor=x,**patch,**val)for k,val in zip(yy,r,strict=True)]
def calculations(d,atlas,cl,method,th,ref):
    sea=atlas.startswith('sea')
    first=method=='reunido'and th==50 and ref
    main=[];path=[]
    for reg,how,t in byplace(d):
        spec=dict(tipo=cl,metodo=method,umbral=th,zona=reg,modo=how,grupo_principal=ref)
        tags=['base']
        if first:
            tags+=['simple','estres','mezcla','control']
            if sea:tags+=['sin_local','etapa','volumen']
            if how=='conjunto':tags+=['persona']
        for adj in tags:
            z=covars90(t,sea,adj,'actividad')
            ycols=Y90+(['razon_det']if not sea else[])
            r=trial(t,how,adj,ACT,ycols,z,'actividad')
            for item in r:main.append(dict(**spec,ajuste=adj,**item))
        if first:
            for x in ['GABA240_50','GABA240_todo','GABA60_todo','Glu240_todo','GABA_mas','GABA_menos','estres']:
                if x not in t:continue
                z=covars90(t,sea,'base','actividad')
                item=trial(t,how,'base',x,['coef'],z,'actividad')[0]
                main.append(dict(**spec,ajuste='alternativo',**item))
        if how=='dentro':continue
        tags=['base']
        if first:
            tags+=['simple','control','mezcla','estres','indice']
            if how=='conjunto':tags.append('persona')
            if sea:tags+=['local','volumen','ordinal']
        for adj in tags:
            z=covars90(t,sea,adj,'estadio')
            xx='ordinal'if adj=='ordinal'else'avanzada'
            if xx=='avanzada':z+=['temprana']
            ycols=list(dict.fromkeys(TARGETS90+Y90+['estres']))
            ycols=[y for y in ycols if y not in z]
            r=trial(t,how,adj,xx,ycols,z,'estadio',ordinal=(xx=='ordinal'))
            for item in r:path.append(dict(**spec,ajuste=adj,**item))
    return main,path
def fac(f,idx,m,col):
    t=f.loc[idx]
    if not len(t):return
    keys=['modo','metodo','umbral','ajuste']
    for _,v in t.groupby(keys,observed=True):
        if callable(m):cap=m(v)
        else:cap=m
        f.loc[v.index,col]=holm90(v.p.fillna(1.),cap)
def private_models(atlas):
    v,keys=getdata(atlas)
    sea=atlas.startswith('sea')
    ng=len(keys)
    nr=10 if sea else 6
    first=[];second=[]
    for (cl,method),z in v.groupby(['tipo','metodo'],observed=True):
        if method!='reunido'and cl not in keys:continue
        for th in [50,100]:
            if th==100 and (method!='reunido'or cl not in keys):continue
            u=z.loc[z.n.ge(th)].copy()
            if u.pid.nunique()<15:continue
            a,b=calculations(u,atlas,cl,method,th,cl in keys)
            first.extend(a);second.extend(b)
        print(atlas,cl,method,len(first),len(second),flush=True)
    for task,items in [('actividad',first),('estadio',second)]:
        f=pd.DataFrame(items)
        keep=f.grupo_principal&f.ajuste.ne('alternativo')
        core=keep&(f.objetivo.eq('coef')if task=='actividad'else f.objetivo.isin(TARGETS90))
        cnt=1 if task=='actividad'else 4
        for mode,number in [('zona',nr),('conjunto',1),('dentro',1)]:
            active=f.modo.eq(mode)
            fac(f,core&active,ng*number*cnt,'holm_plan')
            fac(f,keep&active,ng*number*(8 if task=='estadio'else (6 if sea else 7)),'holm_amplio')
            subset=active&f.ajuste.eq('base')&(f.metodo=='reunido')&f.umbral.eq(50)
            if subset.any():
                fac(f,subset,(len(v.tipo.unique())*number*(8 if task=='estadio'else (6 if sea else 7))),'holm_clases')
        f['holm_tabla']=holm90(f.p.fillna(1.),len(f))
        emit90(atlas+'_'+task,f)
        show=f.loc[core&f.ajuste.eq('base')&f.modo.eq('conjunto')&f.umbral.eq(50)&f.metodo.eq('reunido')]
        print(show[['tipo','objetivo','n','personas','r','b','li','ls','p','holm_plan']].round(5).to_string(index=False),flush=True)
if __name__=='__main__':
    repeat_test()
    for name in sys.argv[1:]:private_models(name)
