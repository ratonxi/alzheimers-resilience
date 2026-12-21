from r75_rph_comun import *
def subset(x):
    for cut in (4000,6000,10000):
        for good in (False,True):
            t=x[x.u.ge(cut)&x.r.isin(RGL)&(~x.failure if good else True)]
            d=aggregate(t,False)
            for reg,a in d.groupby('r'):
                for floor in (1,30,60):
                    if cut!=4000 and floor==60:continue
                    yield cut,good,floor,reg,'conjunta',a[a.n.ge(floor)&a.lg_t.notna()].reset_index(drop=True)
            dt=aggregate(t,True)
            for (reg,tech),a in dt.groupby(['r','assay']):
                if reg not in ('MTG','DFC'):continue
                for floor in (1,30):
                    yield cut,good,floor,reg,tech,a[a.n.ge(floor)&a.lg_t.notna()].reset_index(drop=True)
def fitmeta(h,g):
    a=h.copy()
    ps,expl=subpcs(a,3)
    a=a.join(ps)
    if a.multi.nunique()>1:
        a['usa_dos']=a.multi.between(1.e-5,.99999).astype(float)
    else:a['usa_dos']=0.
    tech=['multi','usa_dos']
    qc=tech+['lg_u','lg_g','lg_n','fallos','rin']
    if a.fallos.gt(0.).sum()<3:qc.remove('fallos')
    if a.usa_dos.sum()<3 and a.usa_dos.sum()>0:qc.remove('usa_dos')
    rest=qc+ps.columns.tolist()
    for model,adj in [('rango',[]),('tecnica',tech),('calidad',qc),('subtipo',tech+ps.columns.tolist()),
                      ('ambas',rest),('con_amiloide',rest+['lg_a']),('con_Braak',rest+['stage'])]:
        if model=='tecnica'and a.multi.nunique()==1:continue
        if model in ('con_Braak','con_amiloide')and g!=RAT:continue
        for rank,kind in [(False,'log2'),(True,'rango')]:
            data=hc3(a.lg_t,a[g],a[adj],rank_x=True,rank_y=rank)
            v=data.get('b',np.nan)
            yield dict(modelo=model,escala_y=kind,var_subtipos=expl,numero_covariables=len(adj),**data,porcentaje=100.*np.expm1(np.log(2)*v) if not rank and abs(v)<100 else np.nan)
def run(tray,old,out):
    rows=[];sens=[];adjust=[];source_check=[];decompose=[]
    x=source(tray,old)
    ref=x[x.r.isin(RGL)&x.u.ge(4000)].copy()
    ref['cl']='Sst'
    u=grouped(ref,G)
    z=aggregate(ref)
    f=z.merge(u[['person','r','n','lib',RAT]],on=['person','r'],how='outer',suffixes=['','_v75'],validate='1:1')
    demand((f.n==f.n_v75).all()and(f.lib==f.lib_v75).all(),'Cifras de la tabla anterior')
    for r,a in f.groupby('r'):
        err=abs(a[RAT]-a[RAT+'_v75'])
        demand(err.max()<1.e-10,'Primer cálculo')
        source_check.append(dict(region=r,comparaciones=len(a),nucleos=a.n.sum(),max_diferencia=err.max()))
    emit(pd.DataFrame(source_check),out,'primera_cuenta')
    for cut,good,floor,reg,method,d in subset(x):
        meta=dict(umi=cut,sin_fallos=good,minimo=floor,region=reg,tecnica=method)
        if len(d)<10:
            sens.append(dict(**meta,variable=RAT,n=len(d),nucleos=d.n.sum(),rho=np.nan,p=np.nan))
            continue
        d=d.sort_values('person').reset_index(drop=True)
        demand(d.person.nunique()==len(d),'Repetición de persona')
        primary=cut==4000 and not good and floor==1 and method=='conjunta'
        original=cut==4000 and floor==1
        measures=MAIN if original else MAIN[:3]
        if primary:measures=MAIN+['solo_'+g for g in REF]+['sin_'+g for g in REF]+['media_cpm','pseudocuenta','pct','lg_u','lg_g','lg_n','rin','multi','fallos']
        for field in measures:
            r=spearman(d.lg_t,d[field],4999 if primary else 999 if (field==RAT or original)else 0)
            sens.append(dict(**meta,variable=field,nucleos=int(d.n.sum()),min_n=int(d.n.min()),mediana_n=d.n.median(),
                     min_umi=d.lib.min(),ceros=d.c_rph.eq(0).sum(),**r))
            if primary and field in MAIN:
                rows.append(dict(region=reg,variable=field,**r))
        if (floor==1 and cut==4000) or (reg=='MTG'and floor<=30):
            for field in MAIN[:3]:
                for a in fitmeta(d,field):
                    adjust.append(dict(**meta,variable=field,**a))
        if original:
            # Una escala lineal común para descomponer el cambio relativo, sin sumar coeficientes rho.
            slopes={k:hc3(d.lg_t,d[k],rank_x=True) for k in MAIN}
            need=slopes[RAT]['b']-slopes['RPH3A']['b']+slopes['SSV']['b']
            demand(abs(need)<1.e-10,'Descomposición')
            for k,v in slopes.items():decompose.append(dict(**meta,variable=k,**v,porcentaje=100*(2**v['b']-1)))
        if primary:print(reg,'rho',round(rows[-len(MAIN)]['rho'],4),len(d),flush=True)
    t=pd.DataFrame(rows)
    t['holm_48']=p_adjust(t.p,m=48);t['q_48']=p_adjust(t.p,'bh',48)
    demand(len(t)==48,'Seis regiones y ocho medidas')
    v=t.variable.eq(RAT)
    t.loc[v,'holm_6']=p_adjust(t.loc[v,'p'],m=6)
    emit(t,out,'componentes')
    emit(pd.DataFrame(sens),out,'sensibilidad')
    a=pd.DataFrame(adjust)
    sel=(a.umi==4000)&~a.sin_fallos&a.tecnica.eq('conjunta')&a.minimo.eq(1)&a.variable.eq(RAT)&a.modelo.eq('ambas')&a.escala_y.eq('log2')
    demand(sel.sum()==6,'Controles')
    a.loc[sel,'holm_6']=p_adjust(a.loc[sel,'p'],m=6)
    emit(a,out,'covariables')
    emit(pd.DataFrame(decompose),out,'descomponer')
    print(t[t.region=='MTG'][['variable','n','rho','li','ls','p','holm_48']].round(5).to_string(index=False),flush=True)
    print(a.loc[sel,['region','n','b','porcentaje','li','ls','p','holm_6','sostiene','leverage']].round(4).to_string(index=False),flush=True)
if __name__=='__main__':run(*map(Path,sys.argv[1:4]))
