"""Comparaciones registradas en R84_SECRECION. Análisis por muestra y subclase, sin exportar identificadores."""
from r84_secrecion import *
import r84_secrecion as se
from scipy import stats
def loadstudy(root,study,cl):
    if study=='sea' and (root/'local/qc84.tsv').exists():
        # La fila ya corresponde al índice entero de las matrices de Seattle.
        demo=pd.read_csv(root/'local/qc84.tsv',sep='\t',converters={'pmi':float})
        require(list(demo)==['pmi','Overall AD neuropathological Change']and len(demo)==84,'Censo mínimo')
        return extended(root,study,cl,demo=demo)
    return extended(root,study,cl)
def controls(root,study,cl,d,ctrl):
    rows=[]
    previous=dfres(root,'tri_'+study)
    for by,tag in [('grupo','mismo_soporte'),('grupo','todo'),('glote','lote')]:
        if study=='pfc'and by=='glote':continue
        for g in FIVE+['VGF']:
            same=tag=='mismo_soporte'
            res=influence(d,[g],by=by,ctl=ctrl,active=same)
            if same and g!='VGF':
                check=previous[(previous.tipo==cl)&(previous.gen==g)&(previous.modelo=='base')]
                for x in res:
                    if x['medida']not in ('ARN','pico')or not x['suficiente']:continue
                    a=check[check.resultado.eq(x['medida'])]
                    if a.empty:continue
                    a=a.iloc[0]
                    assert x['nucleos']==a.nucleos
                    np.testing.assert_allclose([x['b'],x['err'],x['p']],[a.estimacion,a.se_jack,a.p],rtol=2.e-8,atol=2.e-10)
            rows.extend(dict(modelo=tag,**v)for v in res)
    require(len(rows)in(46,69),'Conteo de controles')
    return rows
def family(d):
    rows=[]
    for name,panel,more in [('cinco',FIVE,False),('amplio',FULL,False),('amplio_calidad',FULL,True)]:
        res=influence(d,panel,extras=more)
        rows.extend(dict(modelo=name,**v)for v in res)
    return rows
def slopes(d,g):
    if len(d)<10 or d.pid.nunique()<4:return None
    data,sel,k,y=formulas(d,[g])
    ids,z,raw=leave_pieces(data,d.pid.to_numpy())
    coef=solve(z,k)[:,0,:]*100.
    if not np.isfinite(coef).all():return None
    return dict(ids=ids,est=coef,n=len(d),informativas=int((raw[:,0,0]>1.e-9).sum()),X=int(d[g].gt(0).sum()),
                Y=[int(y[:,i].sum())for i in [0,1,1,1]])
def contrast_group(da,db,g,pair):
    if pair:
        ids=np.intersect1d(da.pid.unique(),db.pid.unique())
        da=da[da.pid.isin(ids)];db=db[db.pid.isin(ids)]
    u=slopes(da,g);v=slopes(db,g)
    if u is None or v is None:return []
    out=[]
    a=u['est'];b=v['est']
    if pair:
        require(np.array_equal(u['ids'],v['ids']),'Personas en ambas ramas')
    else:
        require(not len(np.intersect1d(u['ids'],v['ids'])),'Grupos disjuntos')
    for j,key in enumerate(['ARN','pico','control','diferencia']):
        ref=dict(gen=g,medida=key,pareada=pair,n_a=len(u['ids']),n_b=len(v['ids']),nucleos_a=u['n'],nucleos_b=v['n'],
            X_a=u['X'],X_b=v['X'],Y_a=u['Y'][j],Y_b=v['Y'][j],informativas_a=u['informativas'],informativas_b=v['informativas'],
            beta_a=a[0,j],beta_b=b[0,j])
        ok=min(u['informativas'],v['informativas'])>=10 and min(u['X']+v['X'],u['Y'][j]+v['Y'][j])>=50
        if pair:
            info=jack(a[:,j]-b[:,j])
        else:
            va=jack(a[:,j]);vb=jack(b[:,j])
            if not va or not vb:info={}
            else:
                x=va['err']**2;y=vb['err']**2
                df=(x+y)**2/(x*x/(len(a)-2)+y*y/(len(b)-2))
                se=np.sqrt(x+y);crit=stats.t.ppf(.975,df)
                delta=va['b']-vb['b'];pseudo=va['pseudo']-vb['pseudo']
                inf=np.r_[a[1:,j]-b[0,j],a[0,j]-b[1:,j]]
                info=dict(b=delta,li=delta-crit*se,ls=delta+crit*se,pseudo=pseudo,err=se,
                        p=2*stats.t.sf(abs(pseudo/se),df),min_sin_una=inf.min(),max_sin_una=inf.max(),gl=df)
        out.append(dict(**ref,**info,suficiente=bool(ok and info),valido=bool(info)))
    return out
def interaction(d,study,cl):
    rows=[];missing=[]
    z={'pmi_largo':d.pmi_largo.to_numpy()}
    if study=='sea':z['intermedia_alta']=d.alto.to_numpy()
    for label,flag in z.items():
        for g in FIVE:
            res=contrast_group(d[flag],d[~flag],g,False)
            if not res:missing.append(dict(modelo=label,gen=g,pareada=False))
            rows.extend(dict(modelo=label,**v)for v in res)
    if cl in ('Sst','Pvalb'):
        m=d.PVALB
        flag=m.ge(2)if cl=='Pvalb'else m.gt(0)
        for g in ('SCG2','SST'):
            res=contrast_group(d[flag],d[m.eq(0)],g,True)
            label='pvalb2_vs_0'if cl=='Pvalb'else'pvalb1_vs_0'
            if not res:missing.append(dict(modelo=label,gen=g,pareada=True))
            rows.extend(dict(modelo=label,**v)for v in res)
    return rows,missing
def selections(d,study,cl):
    pv=d.PVALB;low=d.dbajo;inh=d.inhibidor
    masks={'todos':np.ones(len(d),bool),'sin_un_SST':d.SST.ne(1),'bajo_doble':low,'inhibidor':inh,'inhibidor_bajo':low&inh}
    if cl=='Pvalb':
        masks.update(pvalb_0=pv.eq(0),pvalb_1=pv.eq(1),pvalb_2=pv.ge(2),pvalb_2_bajo=pv.ge(2)&low,
                    pvalb_2_bajo_inhibidor=pv.ge(2)&low&inh,pvalb_2_bajo_inhibidor_sin_un_sst=pv.ge(2)&low&inh&d.SST.ne(1))
    else:masks.update(pvalb_0=pv.eq(0),pvalb_pos=pv.gt(0))
    if study=='sea':
        for name in sorted(d['sub'].unique()):
            masks['sin_'+str(name)]=d['sub'].ne(name)
            masks['solo_'+str(name)]=d['sub'].eq(name)
    return masks
def identity(d,study,cl):
    rows=[];sizes=[]
    if cl not in ('Pvalb','Sst'):return [],[]
    for name,mask in selections(d,study,cl).items():
        v=d[mask]
        # Los resúmenes pequeños se mantienen agregados por criterio.
        if len(v)<30 or v.pid.nunique()<5:continue
        sizes.append(dict(modelo=name,n=len(v),personas=v.pid.nunique(),SST_1=v.SST.gt(0).sum(),SST_2=v.SST.ge(2).sum(),
                    SCG2=v.SCG2.gt(0).sum(),PV=v.PVALB.gt(0).sum(),PV2=v.PVALB.ge(2).sum(),
                    VGF=v.VGF.gt(0).sum(),pico=int(v.pico.sum()),VGF_SC=(v.VGF.gt(0)&v.SCG2.gt(0)).sum(),
                    VGF_SST=(v.SST.gt(0)&v.VGF.gt(0)).sum(),pico_SC=(v.pico.gt(0)&v.SCG2.gt(0)).sum(),
                    doble_mediana=v.dbl.median(),mediana_umi=v.u.median(),inhibidor=v.inhibidor.sum()))
        for g in ('SCG2','SST'):
            res=influence(v,[g])
            rows.extend(dict(modelo=name,**r)for r in res)
    return rows,sizes
def adjust_all(a,mode):
    if mode=='soporte':return a
    z=a.copy()
    # Protección conjunta conservadora. En contrastes escasos se reserva una posición en la familia.
    valid=z.suficiente.fillna(False)&z.p.notna()
    z['p_valida']=z.p.where(valid,1.)
    z['holm_total']=adjust(z.p_valida,len(z))
    z['holm_familia']=z.groupby(['modelo','medida']).p_valida.transform(lambda s:adjust(s,len(s)))
    if mode in ('externos','conjunto'):
        z['holm20']=np.nan
        for key,idx in z[z.gen.isin(FIVE)].groupby(['modelo','medida']).groups.items():
            z.loc[idx,'holm20']=adjust(z.loc[idx,'p_valida'],20)
    if mode=='externos':
        z['holm4']=np.nan
        for key,idx in z[z.gen=='VGF'].groupby(['modelo','medida']).groups.items():
            z.loc[idx,'holm4']=adjust(z.loc[idx,'p_valida'],4)
    for k in z.columns:
        if k.startswith('holm'):z.loc[~valid,k]=np.nan
    return z.drop(columns=['p_valida'])
def runstudy(root,study):
    results={k:[]for k in ['externos','conjunto','interaccion','identidad','soporte']}
    failed=[]
    for cl in SUB:
        d,ctrl=loadstudy(root,study,cl)
        print(study,cl,len(d),d.pid.nunique(),'cargados',flush=True)
        for tag,calc in [('externos',controls(root,study,cl,d,ctrl)),('conjunto',family(d))]:
            results[tag].extend(dict(estudio=study,tipo=cl,**row)for row in calc)
        print(study,cl,'controles listos',flush=True)
        a,b=interaction(d,study,cl)
        failed.extend(dict(estudio=study,tipo=cl,**v)for v in b)
        y,z=identity(d,study,cl)
        for tag,seq in [('interaccion',a),('identidad',y),('soporte',z)]:
            results[tag].extend(dict(estudio=study,tipo=cl,**v)for v in seq)
        print(study,cl,'selecciones listas',flush=True)
    for tag,data in results.items():
        a=adjust_all(pd.DataFrame(data),tag)
        emit(root/'res','secrecion_'+study+'_'+tag,a)
        if tag=='externos':
            v=a[a.gen.isin(['SCG2','VGF'])&a.tipo.eq('Pvalb')&a.medida.eq('diferencia')]
            print(v[['modelo','gen','nucleos','b','li','ls','p','holm20','holm4']].round(5).to_string(index=False),flush=True)
    if failed:emit(root/'res','secrecion_'+study+'_sin_soporte',failed)
def join(root):
    for tag in ['externos','conjunto','interaccion','identidad']:
        a,b=[dfres(root,'secrecion_'+k+'_'+tag)for k in ['sea','pfc']]
        key=['tipo','gen','modelo','medida']
        cols=key+['b','err','p','suficiente','li','ls']
        q=a[cols].merge(b[cols],on=key,validate='1:1',suffixes=('_sea','_pfc'))
        q['suficiente']=q.suficiente_sea&q.suficiente_pfc
        q['mismo_signo']=q.b_sea*q.b_pfc>0
        q['p']=np.where(q.mismo_signo&q.suficiente,np.maximum(q.p_sea,q.p_pfc),1.)
        q=adjust_all(q,tag)
        emit(root/'res','secrecion_coincide_'+tag,q)
def unit2():
    import r84_secrecion_conjunta as checks
    checks.unit()
    rng=np.random.default_rng(86455)
    n=72*80
    pid=np.repeat(np.arange(72),80)
    x=rng.binomial(1,.24,n)
    side=rng.random(n)>.50
    y=rng.binomial(1,.1+.32*x*side)
    d=pd.DataFrame(dict(pid=pid,grupo=pid,VGF=y,SCG2=x,pico=rng.binomial(1,.4,n),ctrl=rng.random(n),u=rng.integers(8066,14210,n),
                       g=rng.integers(1502,3298,n),picos=rng.integers(2044,3912,n),f=rng.integers(5006,8065,n)))
    for flag,pair in [(side,True),(d.pid.gt(35),False)]:
        q=contrast_group(d[flag],d[~flag],'SCG2',pair)
        v=q[0]
        if pair:require(.20<v['b']/100<.42 and v['p']<1.e-4,'Diferencia emparejada de 32 puntos')
        for s in q:np.testing.assert_allclose(s['beta_a']-s['beta_b'],s['b'],atol=1.e-10)
    print('Contrastes de grupos y omisiones por muestra verificados',flush=True)
if __name__=='__main__':
    unit2()
    for study in sys.argv[2:]:
        if study in ['sea','pfc']:runstudy(Path(sys.argv[1]),study)
        elif study=='juntar':join(Path(sys.argv[1]))
        else:raise ValueError(study)
