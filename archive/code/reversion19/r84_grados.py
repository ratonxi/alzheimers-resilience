"""Inferir dimensiones, nunca covariables individuales, de los estadísticos públicos de S3."""
from r84_diseno import *
from scipy.stats import t as td
def degrees(v):
    score=np.abs((v.slope/v.standard_error).to_numpy())
    target=np.log(v.p_value.to_numpy())
    require(np.isfinite(score).all() and np.isfinite(target).all(),'Soporte')
    # 357 muestras con núcleos. Segunda inversión mediante identidad de R2 ajustada.
    df0=np.arange(1,357)
    with np.errstate(divide='ignore'):
        delta=np.abs(target[:,None]-(np.log(2)+td.logsf(score[:,None],df0[None,:])))
    df=df0[np.argmin(delta,1)]
    err=np.min(delta,axis=1)
    alt=np.partition(delta,1,axis=1)[:,1]
    num=1.+df*((1.-v.adjusted_r_squared)/(1.-v.r_squared)).to_numpy()
    samples=np.rint(num).astype(int)
    rank=samples-df-1
    require(np.max(err)<1.e-9 and np.min(alt)>1.e-9 and np.max(np.abs(num-samples))<1.e-8,'Redondeo')
    return df,rank,samples,err,alt
def evaluate(root):
    a,d=load_design(root)
    bank=(d[d.SampleID.isin(a.SampleID)].groupby('BrainBank').cohort.nunique())
    require(len(bank)==4 and bank.eq(1).all(),'Estructura')
    count=a.groupby('cell_type').SampleID.nunique()
    refs=pd.read_excel(root/list(INDEX)[2],sheet_name=None,engine='calamine')
    rows=[];targets=[]
    for sheet,q in refs.items():
        feature=q.columns[1]
        for kind,g in q.groupby('cell_type'):
            df,rank,samples,err,alt=degrees(g)
            n=int(count[kind])
            require(np.all(samples==n),'El número de muestras inferido no coincide con los tipos públicos')
            require(len(set(rank))==1,'Rangos diferentes')
            rows.append(dict(tabla=sheet,clase=kind,filas=len(g),muestras_tipos=n,muestras_inferidas=samples[0],
                   gl_residuales=df[0],rango_sin_constante=rank[0],gl_historico_4=n-5,gl_banco_indicadores_6=n-7,
                   diferencia_rango=rank[0]-4,err_max_ln_p=err.max(),alternativa_min_ln_p=alt.min()))
            for i,(_,r)in enumerate(g.iterrows()):
                if kind!='InN' or r[feature]not in ('VGF','SST','RUNX2',PEAK):continue
                t=abs(r.slope/r.standard_error)
                targets.append(dict(tabla=sheet,clase=kind,rasgo=r[feature],t=t,p_publicada=r.p_value,r2=r.r_squared,
                         r2_ajustada=r.adjusted_r_squared,n=samples[i],gl=df[i],p_mismos_gl=2*td.sf(t,df[i]),
                         p_mismo_t_gl_4=2*td.sf(t,n-5),p_mismo_t_gl_6=2*td.sf(t,n-7)))
    t=pd.DataFrame(rows)
    require(t.filas.sum()==825 and len(targets)==4,'S3')
    emit(root/'res','origen_gl',t)
    emit(root/'res','origen_gl_ejemplos',targets)
    print(t.groupby('rango_sin_constante').filas.agg(['count','sum']))
    print('Error máximo',t.err_max_ln_p.max(),'mínimo alternativo',t.alternativa_min_ln_p.min())
if __name__=='__main__':evaluate(Path(sys.argv[1]))
