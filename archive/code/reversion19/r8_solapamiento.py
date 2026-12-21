from r8_identidad import *
from r8_validacion import auc
from itertools import product
from scipy import stats
P='bbb_combined_cls'; K='kpuu_brain_v8'
OLD=('bbb_combined_cls','b3db_logbb','pgp_broccatelli','kpuu_brain')
TASKS=(*OLD,K,'abcb1_substrate_v8','bcrp_substrate_v8')
def one_scores(a):
    t=a.filter(regex='^s[0-4]$')
    need(t.shape==(len(a),5),'Cinco resultados')
    return t.to_numpy(float)
def split(s,fold):
    need(s.shape==(len(fold),5) and np.isin(fold,np.arange(5)).all(),'División por familias')
    i=np.arange(len(s))
    excluded=s[i,fold]
    included=s[np.arange(5)[None,:]!=fold[:,None]].reshape(-1,4)
    need(np.allclose(5*s.mean(axis=1)-excluded,included.sum(axis=1)),'Control de medias')
    return excluded,included
def fair_test(s,fold,truth,cut=0.5):
    excluded,seen=split(s,fold)
    y=np.asarray(truth,float)
    per=[]
    label={'media_cinco':s.mean(axis=1)[:,None],'uno_excluido':excluded[:,None],'uno_incluido':seen,'media_cuatro_incluidos':seen.mean(axis=1)[:,None]}
    for k,z in label.items():
        err=z-y[:,None]
        cls=(y[:,None]>=cut);guess=z>=cut
        per.append(dict(estimador=k,n=len(fold),pos=int(cls.sum()),positivos_estimados=guess.sum()/z.shape[1],tasa_positivos=guess.mean(),
                    aciertos=np.mean(guess==cls),cambios_vs_cinco=(guess!=(s.mean(axis=1)>=cut)[:,None]).mean(),
                    mse=(err**2).mean(),rmse=(err**2).mean()**.5,mae=abs(err).mean(),
                    factor=10.**np.median(abs(err)) if cut<0 else np.nan,
                    dentro_doble=np.mean(abs(err)<=np.log10(2.)) if cut<0 else np.nan))
    return per
def audit_inputs(base,out):
    splits=[];eff=[];error=[]
    for task in TASKS:
        t=cached(base,'interno_'+task,'modelos_limites')
        cls='y'in t;key='y'if cls else 'log10_kpuu' if 'log10_kpuu'in t else 'logBB'
        for k in ('ik27','ik14','murcko_scaffold'):
            g=t.groupby(k,dropna=False)
            yes=g.scaffold_fold.nunique().gt(1)
            rows=t[k].isin(yes[yes].index)
            m=g[key].nunique().gt(1)
            inside=g.size()
            unamb=t[~rows]
            splits.append(dict(modelo=task,control=k,filas=len(t),grupos=g.ngroups,repetidos=inside.gt(1).sum(),entre_particiones=yes.sum(),
                         filas_en_varias=inside[yes].sum(),mas_de_una_etiqueta=m.sum(),filas_con_etiquetas_distintas=inside[m].sum(),
                         auc_oof_total=auc(t[key].to_numpy()>0.,t.pred_ensemble)if cls else np.nan,
                         auc_sin_cruce=auc(unamb[key].to_numpy()>0.,unamb.pred_ensemble)if cls else np.nan))
        if task not in (P,K,'kpuu_brain','abcb1_substrate_v8','bcrp_substrate_v8'):continue
        one=t.groupby('ik14').scaffold_fold.transform('nunique')==1
        for scope,q in [('todo',t),('sin_cruce',t[one])]:
            for typ,d in [('todos',q),*list(q.groupby('scaffold_fold'))]:
                f=d.scaffold_fold.to_numpy(int)
                s=d[[f'p{i}'for i in range(5)]].to_numpy()
                need(np.allclose(s[np.arange(len(s)),f],d.pred_ensemble.to_numpy(),atol=1.e-6),'Predicción')
                for row in fair_test(s,f,d[key].to_numpy(),.50 if cls else np.log10(.25)):
                    eff.append(dict(modelo=task,soporte=scope,particion=typ,**row))
    emit(pd.DataFrame(splits),out,'modelos_cobertura')
    emit(pd.DataFrame(eff),out,'modelos_memoria')
    for task in (K,'kpuu_brain'):
        y=cached(base,'externa').observed.to_numpy()
        d=cached(base,task,'inferir').loc[lambda t:t.panel.eq('externa')].sort_values('row')
        s=one_scores(d);n=len(s)
        need(d.fold_con.eq(-1).all()and n==len(y),'Exactitud externa')
        for idx,z in [('media',s.mean(axis=1)[:,None]),('individual',s)]+[(str(i),s[:,[i]])for i in range(5)]:
            e=z-y[:,None]
            obs=y>=np.log10(.25)-1.e-13;pred=z>=np.log10(.25)
            error.append(dict(modelo=task,estimador=idx,n=n,reales=obs.sum(),positivos_estimados=pred.sum()/pred.shape[1],
                        aciertos=np.mean(pred==obs[:,None]),auc=np.mean([auc(obs,p)for p in z.T]),
                        cambios_vs_cinco=np.mean(pred!=(s.mean(axis=1)[:,None]>=np.log10(.25))),
                        mae=abs(e).mean(),rmse=(e**2).mean()**.5,factor=10.**np.median(abs(e)),dentro_doble=np.mean(abs(e)<=np.log10(2.))))
    emit(pd.DataFrame(error),out,'externo_una_particion')
def input_R2(base):
    x=cached(base,'total','r2').copy()
    x['cota_BBB']=.5;x['cota_Kp']=.20
    x['selector']=x.regla0.astype(int).astype(str)
    return x
def input_R8(base):
    x=cached(base,'reglas','identidad').copy()
    for task in (P,K):
        u=cached(base,task,'inferir')
        u=u.loc[u.panel.eq('R8')].sort_values('row')
        need(np.array_equal(x.row,u.row),'Filas originales')
        for i in range(5):x[task+'_s'+str(i)]=u['s'+str(i)].to_numpy()
    x['selector']=x.old_gate_pass.astype(int).astype(str)
    x['verified_human_csf_kpuu_override']=False
    return x
def fluctuations(x,task):
    col=task+'_fold_con'
    d=x[x[col].ge(0)].copy()
    if not len(d):return []
    f=d[col].to_numpy(int)
    s=d[[task+'_s'+str(i)for i in range(5)]].to_numpy()
    excluded,seen=split(s,f)
    orig=d.pasa_recorte.to_numpy(bool)
    old=orig[:,None]
    outcomes={'cinco':s.mean(axis=1)[:,None],'uno_excluido':excluded[:,None],'uno_incluido':seen,'cuatro_incluidos':seen.mean(axis=1)[:,None]}
    def counter(a):
        v=d.otros.to_numpy(bool)[:,None]
        p=a if task==P else d.BBB_recorte.to_numpy()[:,None]
        k=10.**a if task==K else d.Kp_recorte.to_numpy()[:,None]
        return v&(p>=d.cota_BBB.to_numpy()[:,None])&((k>=d.cota_Kp.to_numpy()[:,None])|d.verified_human_csf_kpuu_override.to_numpy(bool)[:,None])
    result=[]
    for est,v in outcomes.items():
        new=counter(v)
        if est=='cinco':need(np.array_equal(new,old),'Corte diferente al recalcular media')
        result.append(dict(filas=len(x),con_grupo=len(d),coincide_clave=d[task+'_fold_ik'].ge(0).sum(),
          apartado=est,pasaban=orig.sum(),pasan=new.sum()/v.shape[1],ganan=(new&~old).sum()/v.shape[1],pierden=(~new&old).sum()/v.shape[1],
          delta_medio=(v-s.mean(axis=1,keepdims=True)).mean(),cambian=(new!=old).sum()/v.shape[1]))
    return result
def assigned(base,out):
    sensitivity=[];mat=[];selected=[]
    for panel,data in [('R2',input_R2(base)),('R8',input_R8(base))]:
        for unit,x in [('fila',data),('clave',data.drop_duplicates('inchikey_27'))]:
            for task in (P,K):
                # "fold_ik" is -1 for previously unseen keys. "fold_con" can be -2 when several folds share a parent.
                for label,d in [('total',x)]+[('particion_'+str(i),x[x[task+'_fold_con'].eq(i)])for i in range(5)]+[('historia_'+k,x[x.selector.eq(k)])for k in ('0','1')]:
                    for row in fluctuations(d,task):sensitivity.append(dict(panel=panel,unidad=unit,modelo=task,subgrupo=label,**row))
            complete=(x[P+'_fold_con']!=-2)&(x[K+'_fold_con']!=-2)
            v=x[complete].copy()
            full=v.pasa_recorte.to_numpy(bool)
            for switch1,switch2 in product([False,True],repeat=2):
                k1='recorte_honesta'if switch1 else 'recorte';k2='recorte_honesta'if switch2 else 'recorte'
                new=v.otros&(v['BBB_'+k1]>=v.cota_BBB)&((v['Kp_'+k2]>=v.cota_Kp)|v.verified_human_csf_kpuu_override)
                mat.append(dict(panel=panel,unidad=unit,n=len(x),excluidas=int((~complete).sum()),
                    BBB=k1,Kp=k2,inicial=full.sum(),final=new.sum(),distintas=(full!=new).sum(),ganan=(~full&new).sum(),pierden=(full&~new).sum()))
                if switch1 and switch2:need(np.array_equal(new,v.pasa_recorte_honesta),'Descomposición')
            if panel=='R8':
                table=cached(base,'interno_'+K,'modelos_limites')
                u=x[x.WT_clave.notna()]
                obs=np.log10(u.WT_clave)
                g=u[K+'_fold_con'].to_numpy(int)
                s=u[[K+'_s'+str(i)for i in range(5)]].to_numpy()
                for r in fair_test(s,g,obs,np.log10(.25)):
                    selected.append(dict(panel=panel,unidad=unit,**r))
    t=pd.DataFrame(sensitivity);d=pd.DataFrame(mat)
    emit(t,out,'efecto_numero_modelos')
    emit(d,out,'separar_filtros')
    emit(pd.DataFrame(selected),out,'preseleccion_WT')
    print(d[d.unidad.eq('fila')].to_string(index=False),flush=True)
    print(t[t.unidad.eq('fila')&t.subgrupo.eq('total')].round(5).to_string(index=False),flush=True)
if __name__=='__main__':
    base=Path(sys.argv[2]);out=Path(sys.argv[3])
    audit_inputs(base,out);assigned(base,out)
