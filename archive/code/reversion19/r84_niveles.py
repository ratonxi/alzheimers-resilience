"""Abundancia en el mismo tejido con o sin selección por la detección de VGF."""
from r84_scg2_memoria import *
from itertools import combinations
BASIC=['f_vgf','f_sc','f_ambos','f_media','exceso','vgf','scg2','diferencia','comun','log_razon_4k']
PRIMARY=['f_vgf','f_sc','diferencia','comun']
def make(d):
    args=assay(d)
    p,b=args[:2]
    ok=np.bincount(b)[b]>1
    _,u=metrics(*args,raw=d)
    def agg(v):return np.bincount(p[ok],weights=v[ok].astype(float),minlength=84)
    t=agg(d.u.to_numpy())
    vg=agg(d.VGF.to_numpy())
    sc=agg(d.SCG2.to_numpy())
    for col,val in [('vgf',vg),('scg2',sc)]:u[col]=np.log2(.5+1.e6*ratio(val,t))
    u['diferencia']=u.vgf-u.scg2
    u['comun']=(u.vgf+u.scg2)/2.
    u['log_razon_4k']=np.log2((u.peso+.5)/(u.peso_x+.5))
    u['cero_vgf']=vg==0
    u['cero_scg2']=sc==0
    return u
def take(root):
    result={};meta=None
    for cl in CLASSES:
        d,ph=read_inputs(root,cl)
        if meta is not None:pd.testing.assert_frame_equal(ph,meta)
        meta=ph
        for r,t in ZONES.items():
            z=d[d.r.eq(r)&d.assay.eq(t)&(~d.failure)&d.u.ge(4000)]
            res=make(z)
            result[(cl,r)]=res[res.num>=50]
    return result,meta
def quality(h):
    return h[['qc_u','qc_g','qc_mt','qc_dbl']].to_numpy()
def profiles(data,ph):
    ref=['qc_u','qc_g','qc_mt','qc_dbl','pmi']
    rows=[];support=[];within=[];med=[]
    for (cl,r),v in data.items():
        u=v.join(ph)
        u=u.dropna(subset=ALL+['memoria'])
        for select,q in [('todas',u),('con_tres',u[u.peso>=3]),('sin_tres',u[u.peso<3])]:
            tags=dict(tipo=cl,region=r,grupo=select)
            info=dict(**tags,n=len(q),compara=len(v),elegibles=u.shape[0])
            if len(q)>=5:
                info.update(ceros_VGF=q.cero_vgf.sum(),ceros_SCG2=q.cero_scg2.sum(),peso_mediano=q.peso.median(),nucleos=q.num.sum(),
                    mediana_n=q.num.median(),mediana_qc=np.exp(q.qc_u.median()))
            support.append(info)
            for x in BASIC:
                for key,cc in [('crudo',[]),('demografia',DEMO),('lesiones',PATH),('principal',ALL),('calidad',ALL+ref)]:
                    if len(q)>=5:
                        fit=model(q,xx=x,cc=cc,loo=key=='principal'and len(q)>=30)
                        row=dict(**tags,indice=x,modelo=key,**fit)
                    else:row=dict(**tags,indice=x,modelo=key,n=len(q),p=np.nan,suficiente=False)
                    rows.append(row)
        if len(u)<16:continue
        for x in BASIC:
            for z in ref+['num','f_PV']:
                fit=regress(stats.rankdata(u[x])/len(u),stats.rankdata(u[z])/len(u),np.empty((len(u),0)))
                if fit is not None:med.append(dict(tipo=cl,region=r,indice=x,tecnica=z,suficiente=len(u)>=30,**fields(fit,0)))
        low=u[u.peso<3];high=u[u.peso>=3]
        if min(len(low),len(high))<5:continue
        for x in ['memoria','pmi','estudios','edad','braak','cerad','cortical','inferior','qc_u','qc_g','num',*BASIC]:
            a,b=high[x].to_numpy(),low[x].to_numpy()
            if np.ptp(a)+np.ptp(b)<1.e-14:continue
            w=stats.ttest_ind(a,b,equal_var=False)
            k=w.confidence_interval()
            within.append(dict(tipo=cl,region=r,variable=x,n_con_tres=len(a),n_sin_tres=len(b),media_con_tres=a.mean(),media_sin_tres=b.mean(),
                diferencia=a.mean()-b.mean(),li=k.low,ls=k.high,p=w.pvalue,suficiente=min(len(a),len(b))>=10))
    return dict(abundancia=rows,soporte=support,seleccion=within,tecnica=med)
def pairs(data,ph):
    rows=[]
    for (c1,r1),(c2,r2)in combinations(data,2):
        if c1!=c2 and r1!=r2:continue
        typ='mismo_tipo'if c1==c2 else'misma_region'
        m=data[(c1,r1)].join(data[(c2,r2)],suffixes=('_a','_b'),how='inner').join(ph)
        if len(m)<12:continue
        n=len(m)
        qc=['qc_u','qc_g','qc_dbl','qc_mt']
        controls=m[['pmi']+[k+'_'+side for side in ['a','b']for k in qc]].to_numpy()
        if not np.isfinite(controls).all():raise ValueError('Calidad')
        for lab in BASIC+['delta']:
            if lab=='delta':
                u=m[m.peso_a.ge(3)&m.peso_b.ge(3)]
                qc0=controls[m.index.isin(u.index)]
            else:u=m;qc0=controls
            if len(u)<15:continue
            x=stats.rankdata(u[lab+'_a'])/len(u);y=stats.rankdata(u[lab+'_b'])/len(u)
            for model0,cov in [('crudo',np.empty((len(u),0))),('calidad',qc0)]:
                fit=regress(x,y,cov)
                if fit is None:continue
                rows.append(dict(comparacion=typ,tipo1=c1,tipo2=c2,region1=r1,region2=r2,indice=lab,modelo=model0,suficiente=len(u)>=30,**fields(fit,0)))
    return rows
def whole(data,ph):
    # Comparar Pvalb con los otros tres tipos sin incluir Pvalb en su propia referencia.
    rows=[];mix=[]
    for r in ZONES:
        ids=ph.index
        for c in CLASSES:ids=ids.intersection(data[c,r].index)
        for focus in ['Pvalb','Sst']:
            for key in BASIC:
                d=ph.loc[ids].copy()
                raw=np.column_stack([data[c,r].loc[ids,key]for c in [focus]+[j for j in CLASSES if j!=focus]])
                mat=stats.rankdata(raw,axis=0)/len(raw)
                d['propia']=mat[:,0];d['otras']=mat[:,1:].mean(1)
                d['diferencia_tipos']=d.propia-d.otras
                d['media_tipos']=mat.mean(1)
                # Recalcular los rangos de cada clase dentro de los participantes clínicos para los modelos de memoria.
                e=d.dropna(subset=ALL+['memoria']).copy()
                ranks=stats.rankdata(raw[d.index.isin(e.index)],axis=0)/len(e)
                if len(e)<12:continue
                e['propia']=ranks[:,0];e['otras']=ranks[:,1:].mean(1)
                e['diferencia_tipos']=e.propia-e.otras
                e['media_tipos']=ranks.mean(1)
                h=data[focus,r].loc[ids]
                for adj,cov in [('crudo',np.empty((len(h),0))),('calidad',np.column_stack([quality(h),d.pmi]))]:
                    f=regress(d.propia,d.otras,cov)
                    if f is not None:
                        mix.append(dict(region=r,tipo=focus,indice=key,modelo=adj,suficiente=len(h)>=30,**fields(f,0)))
                for a,w in [('propia',ALL),('otras',ALL),('diferencia_tipos',ALL),('media_tipos',ALL),('propia_condicional',ALL+['otras'])]:
                    label=a.split('_condicional')[0]
                    # Sin error de predicción porque el resumen de los rangos conjuntos usa cada persona.
                    m=model(e,xx=label,cc=w)
                    rows.append(dict(region=r,tipo=focus,indice=key,modelo=a,**m))
    return dict(compartida=rows,coherencia=mix)
def correct(t,label):
    if 'p'not in t:return t
    valid=t.p.notna()&t.suficiente
    t['holm_total']=holm(t.p.where(valid,1.))
    t.loc[~valid,'holm_total']=np.nan
    if label=='abundancia':
        sel=t.tipo.eq('Pvalb')&t.region.isin(['MTG','DFC'])&t.grupo.eq('todas')&t.modelo.eq('principal')&t.indice.isin(PRIMARY)
        assert sel.sum()==8
        t.loc[sel,'holm8']=holm(t.loc[sel,'p'].where(valid,1.))
        t.loc[~valid,'holm8']=np.nan
    return t
def check(root,t):
    orig=dfres(root,'scmem_indices')
    x=t[t.grupo.eq('con_tres')&t.modelo.eq('principal')].merge(orig,on=['region','tipo','indice'],suffixes=('_a','_b'))
    n=x.n_a>=30
    assert n.sum()>=20
    np.testing.assert_array_equal(x.n_a[n],x.n_b[n])
    for key in ['beta','p','ganancia']:
        np.testing.assert_allclose(x[key+'_a'][n],x[key+'_b'][n],atol=2.e-8)
    print('Filas de control concordantes',n.sum(),flush=True)
def runlevel(root):
    data,ph=take(root)
    out=profiles(data,ph)
    out['pares']=pairs(data,ph)
    out.update(whole(data,ph))
    for label,seq in out.items():
        t=correct(pd.DataFrame(seq),label)
        if label=='abundancia':
            check(root,t)
            print(t[t.holm8.notna()][['region','indice','n','beta','parcial','p','holm8','ganancia']].round(5).to_string(index=False),flush=True)
        emit(root/'res','niveles_'+label,t)
if __name__=='__main__':runlevel(Path(sys.argv[1]))
