"""Actividad de cultivo y pendiente de memoria de la cohorte de Seattle. La unidad de evaluación es la persona."""
from r90_actividad_atlas import *
from r90_pfc_controles import complete
from r84_liu_regiondatos import rare
DEMC=['edad','sexo','estudios']
BRAKC=DEMC+['braak','cerad']
CORTC=BRAKC+['derecho','cortical']
ANATC=CORTC+['inferior']
COPC=['late','lewy','microinfartos','arteriolas','caa']
TECHC=['prof','logcells','balance','rinlocal','multi','ht','pmi']
FIRST2=['Pvalb','Sst']
EXPS=['MTG','DFC']
def augment(g):
    cols=['pid','r','failure','u','SCG2','VGF','assay']
    raw=pd.read_parquet(SA.parent/(g+'_UMI.parquet'),columns=cols)
    d=raw.loc[~raw.failure].rename(columns={'r':'zona','assay':'metodo'}).copy()
    d['zona']=d.zona.astype(str);d['metodo']=d.metodo.astype(str)
    valid=d.u.ge(4000)
    for k in ['VGF','SCG2']:
        d['pos_'+k]=d[k].gt(0).astype(float)
        d.loc[valid,'fija_'+k]=rare(d.loc[valid,'u'].to_numpy(),d.loc[valid,k].to_numpy())
    pieces=[]
    for met in [False,True]:
        if met:d['metodo']='reunido'
        t=d.groupby(['pid','zona','metodo'],observed=True).agg(nucleus=('u','size'),gt4=('fija_VGF','count'),V=('VGF','sum'),S=('SCG2','sum'),
              v_det=('pos_VGF','sum'),s_det=('pos_SCG2','sum'),v_est=('fija_VGF','sum'),s_est=('fija_SCG2','sum')).reset_index()
        pieces.append(t)
    out=pd.concat(pieces,ignore_index=True)
    out['tipo']=g
    out['razon_det']=np.log2((out.v_det+.5)/(out.s_det+.5))
    out['razon_4k']=np.log2((out.v_est+.5)/(out.s_est+.5)).where(out.gt4>=50)
    return out
def prediction(u,xkey,adj,rx):
    z=u[adj].to_numpy(float)
    x=u[xkey].to_numpy(float)
    y=u.memoria.to_numpy(float)
    n=len(x);assert n>=20
    delta=[]
    for i in range(n):
        take=np.arange(n)!=i
        zz=z.copy()
        sd=zz[take].std(axis=0)
        zz=zz[:,sd>1.e-10]
        zz=np.column_stack([np.ones(n),(zz-zz[take].mean(axis=0))/zz[take].std(axis=0)])
        if rx:
            xx=np.empty(n)
            xx[take]=(stats.rankdata(x[take])-.5)/(n-1)
            xx[i]=(np.sum(x[take]<x[i])+.5*np.sum(x[take]==x[i]))/(n-1)
        else:
            xx=(x-x[take].mean())/max(x[take].std(),1.e-8)
        pair=[zz,np.column_stack([zz,xx])]
        b=np.array([design[i]@np.linalg.lstsq(design[take],y[take],rcond=1.e-10)[0]for design in pair])
        delta.append(b-y[i])
    err=np.asarray(delta)
    mse=(err*err).mean(axis=0);mae=np.abs(err).mean(axis=0)
    diff=err[:,0]**2-err[:,1]**2
    leave=(diff.sum()-diff)/(n-1)
    return dict(mse_base=mse[0],mse_final=mse[1],mae_base=mae[0],mae_final=mae[1],
       ganancia=1.-mse[1]/mse[0],aciertos=(diff>0).sum(),sin_un_error_min=leave.min(),sin_un_error_max=leave.max())
def one(d,x,adj,more=(),rx=True,predict=False):
    u=d.dropna(subset=list(dict.fromkeys([x,'memoria',*adj,*more]))).copy()
    n=len(u)
    initial=dict(disponibles=n,ambos=int(u.ambos.sum()),edad_media=u.edad.mean(),soporte=False)
    if n<20 or u.ambos.mean()<.5 or u[x].std()<1.e-10:return initial
    assert u.pid.nunique()==n
    xv=u[x].to_numpy(float);y=u.memoria.to_numpy(float)
    if rx:xv=(stats.rankdata(xv)-.5)/n
    z=u[adj].to_numpy(float)
    result=complete(u,xv,y,z)
    initial.update(result)
    if 'p'in result and result['n_activo']>=20 and result['df']>=10 and np.isfinite(result['p']):
        initial['soporte']=True
        if predict:initial.update(prediction(u,x,adj,rx))
    return initial
def tests(d,x):
    seq=[('principal',ANATC,[],True),('sin_inferior_mismos',CORTC,['inferior'],True),
        ('sin_inferior',CORTC,[],True),('sin_volumen',BRAKC,[],True),('demografia',DEMC,[],True),
        ('otras_lesiones',ANATC+COPC,[],True),('calidad',ANATC+TECHC,[],True),('local',ANATC+TISSUE,[],True),
        ('tauITG',ANATC+['AT8_ITG'],[],True),('fuera_itg',BRAKC+['derecho','fuera_ITG','inferior'],[],True),
        ('original',ANATC,[],False),('estres',ANATC+['estres'],[],True),('visitas',ANATC+['visitas','anos_visitas'],[],True)]
    if x!=ACT:seq.append(('control_indice',ANATC+[ACT],[],True))
    if x!='coef':seq.append(('control_coef',ANATC+['coef'],[],True))
    for k,ad,mo,rx in seq:
        r=one(d,x,ad,mo,rx,predict=k in ['principal','sin_inferior_mismos','sin_volumen'])
        yield k,r
    cut=d.edad.quantile([.1,.9])
    for k,t in [('edad_central',d.edad.between(cut.iloc[0],cut.iloc[1])),('n100',d.n.ge(100))]:
        yield k,one(d[t],x,ANATC)
def run():
    v,keys=getdata('sea_cuatro')
    w=pd.concat([augment(k) for k in keys],ignore_index=True)
    d=v.merge(w,on=KEY+['metodo'],how='left',validate='one_to_one')
    assert len(d)==len(v)and d.nucleus.notna().all()
    for a,b in [('n','nucleus'),('VGF','V'),('SCG2','S')]:
        np.testing.assert_array_equal(d[a].to_numpy(),d[b].to_numpy())
    rows=[];extra=[];profile=[]
    for (typ,area,method),z in d[d.n.ge(50)].groupby(['tipo','zona','metodo'],observed=True):
        assert z.pid.is_unique
        primary=area in EXPS and typ in FIRST2 and method=='reunido'
        common=dict(tipo=typ,zona=area,metodo=method,principal=primary)
        u=z.dropna(subset=ANATC+['memoria'])
        profile.append(dict(**common,filas=len(z),incluidos=len(u),con_memoria=z.memoria.notna().sum(),
             con_volumen=z.inferior.notna().sum(),nucleos=z.n.sum(),nucleos_conjunto=u.n.sum(),
             visitas_media=u.visitas.mean(),seguimiento_medio=u.anos_visitas.mean(),n_4k=u.gt4.sum()))
        for x in [ACT,'coef','logVGF','logSCG2','logRUNX2','dif','razon_det','razon_4k','suma','estres']:
            r=one(z,x,ANATC,predict=primary)
            rows.append(dict(**common,variable=x,**r))
            if primary and x in [ACT,'coef','logVGF','logSCG2','razon_det','razon_4k']:
                for k,record in tests(z,x):extra.append(dict(**common,variable=x,modelo=k,**record))
    t=pd.DataFrame(rows)
    i=t.principal&t.variable.isin([ACT,'coef'])
    assert i.sum()==8
    t.loc[i,'holm8']=holm90(t.loc[i,'p'].fillna(1.),8)
    t['holm_tabla']=holm90(t.p.fillna(1.),len(t))
    j=t.principal
    t.loc[j,'holm40']=holm90(t.loc[j,'p'].fillna(1.),40)
    emit90('memoria_atlas',t)
    a=pd.DataFrame(extra)
    a['holm_sensibilidad']=holm90(a.p.fillna(1.),len(a))
    z=a[a.modelo.eq('principal')].merge(t[j],on=['tipo','zona','metodo','variable'])
    np.testing.assert_allclose(z.beta_x,z.beta_y,equal_nan=True)
    emit90('memoria_controles',a)
    emit90('memoria_soporte',profile)
    print(t.loc[i,['tipo','zona','variable','n_activo','parcial','p','holm8','ganancia']].round(5).to_string(index=False),flush=True)
if __name__=='__main__':run()
