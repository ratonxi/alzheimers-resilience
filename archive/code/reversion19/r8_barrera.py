from r8_b3 import *
from scipy.stats import rankdata
from sklearn.metrics import roc_auc_score
def pcounts(y,s,cut=.50):
    known=np.asarray(y,dtype=bool);pred=np.asarray(s)>=cut
    tp=int((known&pred).sum());tn=int((~known&~pred).sum());fp=int((~known&pred).sum());fn=int((known&~pred).sum())
    return dict(n=len(y),pos=tp+fn,neg=tn+fp,vp=tp,vn=tn,fp=fp,fn=fn,acierto=(tp+tn)/len(y)if len(y)else np.nan,
        sensibilidad=tp/(tp+fn)if tp+fn else np.nan,especificidad=tn/(tn+fp)if tn+fp else np.nan,
        vpp=tp/(tp+fp)if tp+fp else np.nan,vpn=tn/(tn+fn)if tn+fn else np.nan)
def aucscore(y,s):
    if len(set(y))<2:return np.nan
    i=np.asarray(y,bool)
    return (np.sum(rankdata(s)[i])-i.sum()*(i.sum()+1)/2)/(i.sum()*(~i).sum())
def weighted(y,s,w):
    # AUC con pesos no negativos y medio punto por empate exacto.
    y=np.asarray(y,bool);s=np.asarray(s);w=np.asarray(w)
    jj=np.argsort(s,kind='stable')
    y=y[jj];s=s[jj];w=w[:,jj]
    ids=np.r_[0,np.flatnonzero(s[1:]!=s[:-1])+1]
    neg=np.add.reduceat(w*(~y),ids,axis=1,dtype=float)
    pos=np.add.reduceat(w*y,ids,axis=1,dtype=float)
    divisor=pos.sum(axis=1)*neg.sum(axis=1)
    nums=(pos*(neg.cumsum(axis=1)-neg*.5)).sum(axis=1)
    return np.divide(nums,divisor,out=np.full(len(nums),np.nan),where=divisor>0)
def cluster_auc(y,z,gr,w=None,seed=82112,nboot=1999):
    y=np.asarray(y,bool);z=np.asarray(z)
    if w is None:w=np.ones(len(y))
    w=np.asarray(w,float);ng,g=np.unique(np.asarray(gr),return_inverse=True)
    ref=weighted(y,z,w[None])[0]
    if len(set(y))==2:
        np.testing.assert_allclose(ref,roc_auc_score(y,z,sample_weight=w),rtol=0,atol=2.e-10)
    if len(ng)<2 or min(y.sum(),(~y).sum())<2:return ref,np.nan,np.nan,0
    rng=np.random.default_rng(seed)
    values=[]
    for j in range(0,nboot,96):
        m=rng.multinomial(len(ng),np.full(len(ng),1./len(ng)),size=min(96,nboot-j))
        v=weighted(y,z,w[None]*m[:,g])
        values+=v[np.isfinite(v)].tolist()
    lo,hi=np.quantile(values,[.025,.975]) if len(values)>=nboot*.95 else [np.nan]*2
    return ref,lo,hi,len(values)
def inside(y,s,gr):
    t=pd.DataFrame({'y':y,'s':s,'grp':gr}).reset_index(drop=True)
    pairs=[]
    for k,d in t.groupby('grp'):
        p=d.y.sum()*(len(d)-d.y.sum())
        if p>0:pairs.append((p,aucscore(d.y,d.s)))
    if not pairs:return dict(n_varios=0,pares=0,auc_pares=np.nan,auc_grupo=np.nan)
    p,v=np.array(pairs).T
    return dict(n_varios=len(p),pares=int(p.sum()),auc_pares=np.average(v,weights=p),auc_grupo=np.mean(v))
def archive(home,base,out):
    d=attach(home,base)
    t=d.groupby('ik14').scaffold_fold.transform('nunique')>1
    n=d.groupby('murcko_scaffold').scaffold_fold.transform('size')
    n_ik=d.groupby('ik14').scaffold_fold.transform('size')
    c=d.groupby('ik14').y.transform('nunique')>1
    a=d[d.grupo=='A'];u=a.logBB
    print('Etiquetas del corte',dict(n=len(a),a_corte=(u==-1).sum(),fuera_ge=((u>=-1)!=a.y).sum(),fuera_gt=((u>-1)!=a.y).sum()),flush=True)
    rows=[];within=[]
    groups=[('todas',d),('sin_cruce',d[~t]),('una_fila_por_conectividad',d[n_ik==1]),('conectividad_mixta',d[c]),('solo_repetidas',d[n_ik>1]),
       ('sin_cruce_ni_mixtas',d[~t&~c]),('familia_1',d[n==1]),('familia_2a5',d[(n>=2)&(n<=5)]),('familia_6a20',d[(n>=6)&(n<=20)]),
       ('familia_21_99',d[(n>=21)&(n<100)]),('familia_100',d[n>=100])]
    groups+=[('grupo_'+k,x)for k,x in d.groupby('grupo')]+[('origen_'+k,x)for k,x in d.groupby('source')]
    for group,x in groups:
        r=pcounts(x.y,x.excluido)
        for label in ('ik14','murcko_scaffold','ref'):
            within.append(dict(serie=group,criterio=label,grupos=x[label].nunique(),**inside(x.y,x.excluido,x[label])))
        for mode in ('fila','ik14','murcko_scaffold'):
            w=np.ones(len(x))if mode=='fila'else 1./x.groupby(mode).y.transform('size').to_numpy()
            v,l,h,m=cluster_auc(x.y,x.excluido,x.murcko_scaffold,w)
            rows.append(dict(serie=group,ponderacion=mode,**r,claves=x.ik27.nunique(),conectividades=x.ik14.nunique(),
                    familias=x.murcko_scaffold.nunique(),auc=v,inf=l,sup=h,muestras=m))
    rows=pd.DataFrame(rows)
    emit(rows,out,'B3_entrenamiento')
    emit(pd.DataFrame(within),out,'B3_comparaciones_internas')
    print(rows[rows.ponderacion.eq('fila')][['serie','n','pos','auc','inf','sup']].round(5).to_string(index=False),flush=True)
def r2(home,base,out):
    d=attach(home,base)
    x=pd.read_parquet(base/'r2/total.parquet')
    chosen=x[P+'_fold_con'].ge(0)
    x=x[chosen].copy()
    x['antes8']=x.pasa_recorte
    x['con_el_excluido']=x.otros&(x.Kp_recorte.ge(.2)|x.verified_human_csf_kpuu_override)&x.BBB_recorte_honesta.ge(.5)
    x['cambio']=x.antes8!=x.con_el_excluido
    known=x[P+'_fold_ik'].ge(0)
    need(len(x)==1709 and int(known.sum())==1349 and x.cambio.sum()==209,'Cobertura R2')
    q=d.groupby('ik27').agg(n=('ik14','size'),conflicto=('y','nunique'),y=('y','first'),valor=('logBB','count'),
                 min_log=('logBB','min'),max_log=('logBB','max'),grupos=('grupo',lambda s:'+'.join(sorted(set(s)))),
                 fuentes=('source',lambda s:'+'.join(sorted(set(s))))).reset_index()
    a=x.merge(q,left_on='ik',right_on='ik27',how='left',validate='m:1')
    need(a.conflicto.max()==1,'Identidad con etiquetas contradictorias')
    a['conocida']=a.conflicto.eq(1)
    a['antes_coincide']=(a.antes8==a.y)&a.conocida
    a['excluido_coincide']=(a.con_el_excluido==a.y)&a.conocida
    a['se_aparta']=a.antes_coincide&~a.excluido_coincide
    a['se_acerca']=~a.antes_coincide&a.excluido_coincide
    a['y_0']=a.y.eq(0);a['y_1']=a.y.eq(1)
    a['log']=a.valor.ge(1)
    a['clase']=a.grupos.fillna('conexion')
    a['umbral_ge']=a.min_log.ge(-1)&a.log
    a['umbral_gt']=a.min_log.gt(-1)&a.log
    fields=[]
    for k in ('cambio','total'):
        t=a[a.cambio] if k=='cambio'else a
        for nm,l in [('todo',t),('exacta',t[t.conocida]),('con_log',t[t.log]),*list(t.groupby('clase'))]:
            fields.append(dict(conjunto=k,grupo=nm,n=len(l),claves=l.ik.nunique(),filas_clave_repetida=int((l.n>1).sum()),
              antes=l.antes8.sum(),despues=l.con_el_excluido.sum(),**{key:int(l[key].sum())for key in
              ('cambio','conocida','se_aparta','se_acerca','y_0','y_1','log','umbral_ge','umbral_gt')}))
    emit(pd.DataFrame(fields),out,'B3_R2')
    print(pd.DataFrame(fields).iloc[:10].to_string(index=False))
def panel_e(base,out):
    d=pd.read_parquet(base/'estructura/externa_E.parquet')
    scopes=[('todas',d),('sin_clave',d[d.fold_ik==-1]),('sin_conectividad',d[d.fold_con==-1]),('sin_familia',d[(d.fold_con==-1)&~d.familia_vista]),
      ('con_conectividad',d[d.fold_con!=-1]),('comparten_clave',d[d.fold_ik!=-1]),('sin_conexion_y_DrugBank',d[(d.fold_con==-1)&d.base]),
      ('sin_conexion_y_otra_fuente',d[(d.fold_con==-1)&~d.base])]
    rows=[]
    for label,q in scopes:
        for mode in ('archivo','recorte','recorte_honesta'):
            u=q.dropna(subset=[mode]);k=pcounts(u.y,u[mode])
            rows.append(dict(grupo=label,version=mode,**k,claves=u.ik.nunique(),conectividades=u.con.nunique(),
                fuentes=u.reference.nunique(),familias=u.scaf.nunique(),auc_si_ambas_al_menos_dos=aucscore(u.y,u[mode]) if min(k['pos'],k['neg'])>=2 else np.nan))
    emit(pd.DataFrame(rows),out,'B3_externo_E')
if __name__=='__main__':
    home,base,out=map(Path,sys.argv[1:4])
    r2(home,base,out);panel_e(base,out);archive(home,base,out)
