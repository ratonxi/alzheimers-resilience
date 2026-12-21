from r8_identidad import *
from scipy import stats
from sklearn.metrics import roc_auc_score,r2_score
from scipy.sparse.csgraph import connected_components
from scipy.sparse import csr_matrix
KNEW='kpuu_brain_v8';KOLD='kpuu_brain'
def data_external(base,out):
    old=cached(base,'actividades')
    x=cached(base,'externa')
    a=old.sort_values(['chembl_id','activity_id']).drop_duplicates('chembl_id').reset_index(drop=True)
    need(np.array_equal(a.chembl_id,x.chembl_id),'Orden de actividades')
    x['original_key']=a.original_key;x['codigo']=a.chembl_id
    need(len(x)==162 and x.ik.nunique()==161 and x.original_key.nunique()==162,'Claves del ensayo')
    doses=pd.read_csv(out/'r8_original_y_parental.tsv',sep='\t')
    need(len(doses)==4,'Faltan comprobaciones de forma')
    results=[]
    for task in (KOLD,KNEW):
        t=cached(base,task,'inferir').loc[lambda z:z.panel.eq('externa')].sort_values('row').reset_index(drop=True)
        need(t.fold_con.eq(-1).all()and t.fold_ik.eq(-1).all(),'Solapamiento en el panel')
        d=doses.loc[doses.modelo.eq(task)]
        for mode in ('archivo','recorte'):
            need(np.allclose(10**t[mode].iloc[d.row],d['parent_'+mode],atol=1.e-6),'Predicción vs parental')
            for label,idx in [('parental',d.iloc[0:0]),('isotopo',d[d.motivo=='ISOTOPO_D4']),('original',d)]:
                y=x[['chembl_id','original_key','ik','con','observed','old']].copy()
                y['pred']=t[mode].astype(float)
                y.loc[idx.row,'pred']=np.log10(idx['original_'+mode].to_numpy())
                y.loc[idx.row,'ik']=idx.ik.to_numpy()
                y.loc[idx.row,'con']=idx.ik.str[:14].to_numpy()
                results.append(y.assign(modelo=task,entrada=label,metodo=mode))
    z=pd.concat(results,ignore_index=True)
    return z,old
def components(old):
    u=pd.crosstab(old.chembl_id,old.documento)
    w=u.to_numpy(int)
    n,labels=connected_components(csr_matrix(w@w.T),directed=False)
    m=pd.Series(labels,index=u.index)
    need(n==m.nunique()and n>2 and (old.assign(c=old.chembl_id.map(m)).groupby('documento').c.nunique()==1).all(),'Agrupación')
    return m
def auc(y,p):
    y=np.asarray(y,dtype=bool);p=np.asarray(p,dtype=float)
    a=p[y];b=p[~y]
    if min(len(a),len(b))==0:return np.nan
    return float((np.sum(a[:,None]>b)+.5*np.sum(a[:,None]==b))/(len(a)*len(b)))
def metric(y,p,cut=.25):
    y=np.asarray(y,float);p=np.asarray(p,float)
    need(np.isfinite(y).all()and np.isfinite(p).all(),'Valores finitos')
    # >= on observed ratios. Use an explicit tolerance at the boundary only after the log conversion.
    z=y>=np.log10(cut)-1.e-13;v=p>=np.log10(cut)
    e=p-y
    ag=auc(z,p);need(abs(ag-roc_auc_score(z,p))<1.e-11,'Dos algoritmos de ROC discrepan')
    ss=(v&z).sum()/z.sum();sp=(~v&~z).sum()/(~z).sum()
    return dict(corte=cut,n=len(p),reales=z.sum(),pred_pos=v.sum(),aciertos=(v==z).sum(),fp=(v&~z).sum(),fn=(~v&z).sum(),
          exactitud=(v==z).mean(),sensibilidad=ss,especificidad=sp,equilibrada=(ss+sp)*.5,
          AUC=ag,rho=stats.spearmanr(y,p).statistic,r2=r2_score(y,p),rmse=np.mean(e**2)**.5,mae=abs(e).mean(),
          factor=10**float(np.median(abs(e))),en_doble=(abs(e)<=np.log10(2.)).mean())
def bootmat(group,n=9999):
    which,_=pd.factorize(group,sort=True)
    size=which.max()+1
    need(which.min()>=0 and size>=2,'División')
    rng=np.random.default_rng(20261221+int(size))
    weights=rng.multinomial(size,[1./size]*size,n)
    return weights[:,which].astype(float),size
def auc_draw(y,p,W):
    z=np.asarray(y,bool);p=np.asarray(p,float)
    a=np.argsort(p,kind='stable')
    if np.unique(p).size==len(p):
        neg=(~z[a])*W[:,a];pos=z[a]*W[:,a]
        num=(pos*np.cumsum(neg,axis=1)).sum(axis=1)
    else:
        p0=p[z];p1=p[~z]
        win=(p0[:,None]>p1).astype(float)+.5*(p0[:,None]==p1)
        pos=W[:,z];neg=W[:,~z]
        num=((pos@win)*neg).sum(axis=1)
    den=pos.sum(axis=1)*neg.sum(axis=1)
    return np.divide(num,den,out=np.full_like(den,np.nan),where=den>0.)
def band(arr):
    v=np.asarray(arr)
    a=v[np.isfinite(v)]
    if not len(a):return dict(li=np.nan,ls=np.nan,n_boot=0)
    return dict(li=np.quantile(a,.025),ls=np.quantile(a,.975),n_boot=len(a))
def by_study(frame,old,comp,cut=.25):
    out=[]
    t=old[['activity_id','ensayo','documento','chembl_id','log_y']].merge(frame[['chembl_id','pred']],on='chembl_id',how='left',validate='m:1')
    t['bloque']=t.chembl_id.map(comp)
    for k in ['ensayo','documento']:
        z=t.groupby([k,'bloque','chembl_id'],as_index=False).agg(y=('log_y','mean'),p=('pred','first'))
        for label,g in z.groupby(k):
            y=(g.y.to_numpy()>=np.log10(cut)-1.e-13)
            n1=int(y.sum());n0=int(len(y)-n1)
            out.append(dict(nivel=k,grupo=label,bloque=int(g.bloque.iloc[0]),n=len(g),activos=n1,pares=n0*n1,
                   auc=auc(y,g.p),rho=stats.spearmanr(g.y,g.p).statistic if min(g.p.nunique(),g.y.nunique())>1 else np.nan))
    return pd.DataFrame(out)
def internal_study(t):
    ans=[]
    for kind,h in t.groupby('nivel'):
        for stat in ['auc','rho']:
            d=h.dropna(subset=[stat])
            if not len(d):continue
            val=d[stat].to_numpy();W,n=bootmat(d.bloque.to_numpy())
            for how in (['igual','pares']if stat=='auc'else['igual']):
                coef=d.pares.to_numpy(float) if how=='pares' else np.ones(len(d))
                theta=np.average(val,weights=coef)
                boot=(W@(coef*val))/(W@coef)
                v=(coef*val).sum()-np.bincount(d.bloque,weights=coef*val)
                b=coef.sum()-np.bincount(d.bloque,weights=coef)
                loo=v[b>0]/b[b>0]
                ans.append(dict(nivel=kind,metrica=stat,ponderacion=how,disponibles=len(h),utilizables=len(d),independientes=n,pares=int(d.pares.sum()),
                         compuestos_por_grupo=int(d.n.sum()),media=theta,mediana=float(np.median(val)),min_sin_bloque=loo.min(),max_sin_bloque=loo.max(),**band(boot)))
    return ans
def validate_boot():
    rng=np.random.default_rng(42)
    for n in (10,30):
        for p in (rng.normal(size=n),rng.integers(3,size=n)):
            y=rng.integers(2,size=n)>0
            W,_=bootmat(np.arange(n),100)
            v=auc_draw(y,p,W)
            ref=[]
            for w in W.astype(int):
                a=np.repeat(y,w);b=np.repeat(p,w)
                ref.append(roc_auc_score(a,b) if a.max()!=a.min() else np.nan)
            need(np.allclose(v,ref,equal_nan=True),'Repetición de ROC con empates')
def external(base,out):
    validate_boot()
    z,old=data_external(base,out)
    m=components(old)
    study=[];metrics=[];cis=[];diff=[];saved={};store=[]
    for unit in ('chembl_id','bloque'):
        u=np.arange(len(m)) if unit=='chembl_id'else m.to_numpy()
        w,n=bootmat(u)
        for (task,lab,mode),g in z.groupby(['modelo','entrada','metodo']):
            need(np.array_equal(g.chembl_id,m.index),'Componentes')
            params=dict(modelo=task,entrada=lab,metodo=mode)
            a=g.observed.to_numpy();p=g.pred.to_numpy()
            if unit=='chembl_id':
                for key in ('chembl_id','ik','con'):
                    d=g.groupby(key).agg(observed=('observed','mean'),pred=('pred','mean'))
                    for cut in (.20,.25):
                        metrics.append(dict(**params,unidad=key,**metric(d.observed,d.pred,cut)))
                rows=by_study(g,old,m)
                study.extend(dict(**params,**row)for row in internal_study(rows))
                store.append(rows.assign(**params))
            y=a>=np.log10(.25)-1.e-13
            draw=auc_draw(y,p,w)
            aerr=np.sqrt((w@(p-a)**2)/w.sum(axis=1))
            for stat,vals,observed in [('auc',draw,auc(y,p)),('rmse',aerr,np.sqrt(np.mean((a-p)**2)))]:
                saved[(unit,task,lab,mode,stat)]=(observed,vals)
                loo=[]
                for idx in np.unique(u):
                    keep=(u!=idx)
                    loo.append(auc(y[keep],p[keep]) if stat=='auc'else np.sqrt(np.mean((a[keep]-p[keep])**2)))
                cis.append(dict(**params,unidad=unit,n=len(a),grupos=n,medida=stat,valor=observed,min_sin_bloque=min(loo),
                             max_sin_bloque=max(loo),**band(vals)))
        for lab in ('parental','isotopo','original'):
            for stat in ['auc','rmse']:
                for k,ref,m1,m2 in [(KNEW,KOLD,'archivo','archivo'),(KNEW,KOLD,'recorte','recorte'),(KNEW,KNEW,'recorte','archivo')]:
                    x,s=saved[(unit,k,lab,m1,stat)]
                    r,t=saved[(unit,ref,lab,m2,stat)]
                    diff.append(dict(unidad=unit,entrada=lab,medida=stat,modelo1=k,modo1=m1,modelo2=ref,modo2=m2,
                          grupos=n,delta=x-r,**band(s-t)))
    df=pd.DataFrame(metrics)
    emit(df,out,'externo_medidas')
    emit(pd.DataFrame(cis),out,'externo_intervalos')
    emit(pd.DataFrame(study),out,'externo_estudio')
    emit(pd.DataFrame(diff),out,'externo_delta')
    emit(pd.concat(store,ignore_index=True),out,'externo_grupos')
    emit(z[['chembl_id','original_key','ik','con','observed','pred','modelo','entrada','metodo']].rename(columns={'observed':'log10_observado','pred':'log10_predicho'}),out,'externo_predicciones')
    print('Panel',df[(df.corte==.25)&df.unidad.eq('chembl_id')&df.entrada.eq('parental')].round(5).to_string(index=False),flush=True)
def rank(v):
    r=stats.rankdata(v,axis=-1);d=r-r.mean(axis=-1,keepdims=True)
    s=np.linalg.norm(d,axis=-1,keepdims=True)
    return np.divide(d,s,out=np.full_like(d,np.nan),where=s>0.)
def assoc(t,k,v):
    x=t[[k,v]].dropna().to_numpy(float)
    obs=stats.spearmanr(x[:,0],x[:,1]).statistic
    rng=np.random.default_rng(351721+len(x))
    draw=x[rng.integers(len(x),size=(9999,len(x)))]
    b=np.sum(rank(draw[:,:,0])*rank(draw[:,:,1]),axis=1)
    return dict(x=k,y=v,n=len(x),rho=obs,**band(b))
def watanabe(base,out):
    w=cached(base,'watanabe')
    h=cached(base,'abcb1_substrate_v8','inferir')
    z=h[h.panel.eq('watanabe')].sort_values('row').reset_index(drop=True)
    need(len(w)==len(z)==50 and z.fold_con.ge(0).sum()==23,'Muestra de Watanabe')
    for k in ('archivo','recorte','recorte_honesta','fold_con'):w[k]=z[k]
    w['sin_grupo']=z.fold_con.eq(-1)
    w['cambio_KO']=w['P-gp KO_Kp,uu,brain']/w['WT_Kp,uu,brain']
    need(w.ik.is_unique,'Clave repetida')
    metrics=[];rows=[]
    for label,q in [('fuera',w[w.sin_grupo]),('dentro',w[~w.sin_grupo]),('todo',w)]:
        W,n=bootmat(q.ik)
        for sp in ('human','rat'):
            y=q[f'P-gp NFR_{sp} (sub or non-sub)'].eq('sub').to_numpy()
            for model in ('archivo','recorte','recorte_honesta'):
                p=q[model].to_numpy(float);z=p>=.5
                tpr=np.mean(z[y]);tnr=np.mean(~z[~y])
                a=auc_draw(y,p,W)
                metrics.append(dict(muestra=label,bomba=sp,version=model,n=n,si=y.sum(),no=(~y).sum(),
                  sensibilidad=tpr,especificidad=tnr,exactitud=(y==z).mean(),equilibrada=(tpr+tnr)*.5,
                  fp=sum(z&~y),fn=sum(~z&y),auc=auc(y,p),**band(a)))
        for m in ['recorte_honesta','archivo','recorte']:
            for target in ['P-gp NER_human','P-gp NER_rat','cambio_KO']:
                rows.append(dict(muestra=label,**assoc(q,m,target)))
        for src in ['P-gp NER_human','P-gp NER_rat']:rows.append(dict(muestra=label,**assoc(q,src,'cambio_KO')))
    emit(pd.DataFrame(metrics),out,'Watanabe_AUC')
    emit(pd.DataFrame(rows),out,'Watanabe_rangos')
    cols=['ik','sin_grupo','P-gp NFR_human (sub or non-sub)','P-gp NFR_rat (sub or non-sub)','P-gp NER_human','P-gp NER_rat','WT_Kp,uu,brain','P-gp KO_Kp,uu,brain','archivo','recorte','recorte_honesta']
    emit(w[cols],out,'Watanabe_controles')
    print(pd.DataFrame(metrics).head(6).round(5).to_string(index=False))
if __name__=='__main__':
    base=Path(sys.argv[2]);out=Path(sys.argv[3])
    external(base,out)
    watanabe(base,out)
