"""Índices definidos sin pesos aprendidos de cognición. Solo se publican resúmenes."""
from r84_seattle_cruce import *
from r84_sea_igualada import retrieve,COLS0,joint as detection_prob,codes,coarsen,decomposed
DEM=['edad','mujer','estudios']
BASE=DEM+['braak','cerad']
CORT=BASE+['derecho','cortical']
ALL=CORT+['inferior']
COP=['late','lewy','microinfartos','arteriolas','caa']
MAIN=['Pvalb','Sst']
TST=['MTG','DFC']
def zscores(x):
    sd=x.std(0)
    demand(min(sd)>0,'Falta soporte')
    y=(x-x.mean(0))/sd
    demand(np.isfinite(y).all(),'Datos incompletos en genes')
    return y
def build(genes,ids):
    vec={k:zscores(genes[k])for k in SUB}
    vec['media']=np.mean([vec[cl] for cl in SUB],axis=0)
    vec['Pvalb_menos_Vip']=vec['Pvalb']-vec['Vip']
    for k,g in vec.items():
        yield k,pd.DataFrame({'indice':g[:,1]-g[:,0],'VGF':g[:,1],'RUNX2':g[:,0]},index=ids)
def add_clinical(ids,ad):
    ph=clin().loc[ids].copy()
    demand(ad.index.equals(ids)and ph.index.equals(ids),'Muestra incoherente')
    ph=ph.join(ad[QC+PATH])
    ph['sin_demencia']=1-ph.demencia
    return ph
def prepare(d,x,y,cc,restrict=()):
    return d[[x,y,*cc,*restrict]].dropna().astype(float)
def fit(d,x,y,cc=ALL,restrict=(),rx=True,ry=False):
    a=prepare(d,x,y,cc,restrict)
    if len(a)<20:return dict(n=len(a),b=np.nan,p=np.nan)
    w=hc3(a[x],a[y],a[cc],rank_x=rx,rank_y=ry)
    if not np.isfinite(w.get('b',np.nan)):return w
    q=regressors(a[cc])
    xx=stats.rankdata(a[x])if rx else a[x].values
    yy=stats.rankdata(a[y])/len(a)if ry else a[y].values
    w['r_parcial']=pcorr(xx,yy,q)
    w['desv_y']=np.std(yy)
    w['efecto_desv_y']=w['b']/w['desv_y']
    return w
def prediction(d):
    a=prepare(d,'indice','memoria',ALL)
    n=len(a)
    if n<20:return dict(n=n)
    c=np.c_[np.ones(n),a[ALL].to_numpy()]
    u=a.indice.to_numpy()
    y=a.memoria.to_numpy()
    err=[];wins=[]
    for j in range(n):
        mask=np.arange(n)!=j
        z=c.copy()
        z[:,1:]=(c[:,1:]-c[mask,1:].mean(0))/np.maximum(c[mask,1:].std(0),1.e-8)
        r=np.zeros(n)
        r[mask]=(stats.rankdata(u[mask])-.5)/(n-1)
        r[j]=(np.sum(u[mask]<u[j])+.5*np.sum(u[mask]==u[j]))/(n-1)
        z1=np.c_[z,r]
        preds=[A[j]@np.linalg.lstsq(A[mask],y[mask],rcond=1.e-8)[0]for A in (z,z1)]
        err.append(np.array(preds)-y[j]);wins.append(abs(err[-1][1])<abs(err[-1][0]))
    e=np.array(err)
    mse=(e*e).mean(0);mae=np.abs(e).mean(0)
    diff=e[:,0]**2-e[:,1]**2
    leave=(diff.sum()-diff)/(n-1)
    return dict(n=n,mejoran=sum(wins),ecm_base=mse[0],ecm_con_indice=mse[1],eam_base=mae[0],eam_con_indice=mae[1],
      ganancia=diff.mean(),fraccion=1.-mse[1]/mse[0],menor_sin_error=leave.min(),mayor_sin_error=leave.max())
def sens(d):
    models={
     'crudo':([],[]),'demografia':(DEM,[]),'lesion':(BASE,[]),'corteza_todos':(CORT,[]),
     'corteza_mismos':(CORT,['inferior']),'principal':(ALL,[]),
     'resto_corteza':(BASE+['derecho','fuera_ITG','inferior'],[]),
     'calidad':(ALL+QC,[]),'otras':(ALL+COP,[]),'visitas':(ALL+['visitas','anos_visitas'],[]),
     'local':(ALL+PATH,[]),'mismos_tau':(ALL,['AT8_ITG']),'tau_temporal_inferior':(ALL+['AT8_ITG'],[]),
     'con_rango_en_y':(ALL,[]),'sin_rango_en_x':(ALL,[])}
    for label,(cc,rr)in models.items():
        w=fit(d,'indice','memoria',cc,rr,rx=label!='sin_rango_en_x',ry=label=='con_rango_en_y')
        yield dict(modelo=label,**w)
    for k,m in [('alto',d.adnc.ge(2)),('bajo',d.adnc.lt(2)),('sin_demencia',d.demencia.eq(0)),('con_demencia',d.demencia.eq(1))]:
        yield dict(modelo='solo_'+k,**fit(d.loc[m],'indice','memoria'))
def person_index(root,cl):
    raw=retrieve(root,cl,COLS0)
    t=clin()['Donor ID'].sort_values()
    demand(t.is_unique and len(t)==84,'Ejes')
    dest={}
    for reg in TST:
        a=raw[raw.r.eq(reg)&raw.assay.eq('10Xv3.1')&~raw.failure&(raw.u>=4000)]
        p=a.pid.to_numpy(int)
        x,y,c=detection_prob(a.u.to_numpy(np.int64),a.RUNX2.to_numpy(np.int64),a.VGF.to_numpy(np.int64),4000)
        code=codes(a)
        b=coarsen([code[k] for k in ('pid','load','sub')])
        w=decomposed(p,b,x,y,c)
        v=np.divide(w[:,2]-w[:,4],w[:,1],where=w[:,1]>0,out=np.full(len(t),np.nan))
        dest[reg]=pd.DataFrame({'peso':w[:,1],'delta':v},index=t.index)
        ref=pd.read_csv(root/f'res/r84_sea_igualada_{cl}.tsv',sep='\t')
        z=ref[(ref.region==reg)&(ref.metodo=='10Xv3.1')&(ref.umbral==4000)&(ref.modelo=='principal')&(ref.medida=='deteccion')]
        demand(len(z)==1,'Cotejo')
        np.testing.assert_allclose(z.diferencia.iloc[0],np.nansum(v*w[:,1])/w[:,1].sum(),atol=1.e-12)
    return dest
def do_cells(root,cl):
    tests=[]
    for r,t in person_index(root,cl).items():
        z=clin().join(t)
        for minimum in [1,3,10]:
            d=z[z.peso>=minimum].copy()
            w=fit(d,'delta','memoria')
            a=prepare(d,'delta','memoria',ALL,['peso'])
            tests.append(dict(region=r,tipo=cl,minimo=minimum,con_senal=len(d),
                          mediana_peso=a.peso.median(),mediana_delta=a.delta.median(),**w))
    f=pd.DataFrame(tests)
    emit(root/'res','sea_cognicion_nucleos_'+cl,f)
    print(f[f.minimo.eq(3)][['region','tipo','n','b','p']].round(6).to_string(index=False),flush=True)
def finalize(root):
    d=pd.concat([pd.read_csv(root/f'res/r84_sea_cognicion_nucleos_{cl}.tsv',sep='\t')for cl in SUB],ignore_index=True)
    mask=d.minimo.eq(3)
    demand(mask.sum()==8,'Tamaño')
    d.loc[mask,'holm8']=p_adjust(d.loc[mask,'p'],m=8)
    d['holm24']=p_adjust(d.p,m=24)
    emit(root/'res','sea_cognicion_nucleos',d)
def run(root):
    tests=[];sensitivity=[];pred=[];coverage={}
    for reg,method,ids,adj,out,counts,exc,ann in panel(root):
        targets=target_data(out,ann,root/'res',reg)
        for label,boxes in targets.items():
            for cl,idx in build(boxes,ids):
                d=add_clinical(ids,adj.get(cl,adj['media'])).join(idx)
                k=dict(region=reg,metodo=method,genes=label,tipo=cl)
                for x in ('indice','VGF','RUNX2'):
                    for y in ('memoria','casi','sin_demencia'):
                        first=(reg in TST and cl in MAIN and label=='resta_100' and x=='indice' and y=='memoria')
                        tests.append(dict(**k,predictor=x,respuesta=y,principal=first,**fit(d,x,y)))
                        if first:coverage[reg,cl]=set(prepare(d,x,y,ALL).index)
                if reg in TST and cl in MAIN:
                    sensitivity.extend(dict(**k,**rec)for rec in sens(d))
                    pred.append(dict(**k,**prediction(d)))
    f=pd.DataFrame(tests)
    assert len(f)==432 and f.principal.sum()==4 and len(coverage)==4
    for status in [True,False]:
        use=f.principal.eq(status)
        f.loc[use,'holm_familia']=p_adjust(f.loc[use,'p'],m=use.sum())
    f['holm_todo']=p_adjust(f.p,m=len(f))
    emit(root/'res','sea_cognicion_principal',f[f.principal])
    emit(root/'res','sea_cognicion_todas',f)
    g=pd.DataFrame(sensitivity)
    g['holm_sensibilidad']=p_adjust(g.p,m=len(g))
    emit(root/'res','sea_cognicion_ajustes',g)
    emit(root/'res','sea_cognicion_exclusion',pred)
    emit(root/'res','sea_cognicion_solapamiento',[dict(region1=r,tipo1=c,region2=u,tipo2=v,comunes=len(a&b),distintos=len(a|b))
            for (r,c),a in coverage.items()for (u,v),b in coverage.items()])
    print(f[f.principal][['region','tipo','n','b','li','ls','r_parcial','p','holm_familia']].round(6).to_string(index=False),flush=True)
if __name__=='__main__':
    root=Path(sys.argv[1])
    for action in sys.argv[2:]:
        if action=='--indices':run(root)
        elif action=='--cerrar':finalize(root)
        else:
            demand(action in SUB,'Tipo')
            do_cells(root,action)
