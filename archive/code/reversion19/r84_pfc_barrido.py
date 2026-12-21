"""Barrido de los genes de prefrontal y contraste de la selección publicada."""
from r84_pfc_repro import *
def results(q,nm,y,det,truth):
    z=covars(q)
    r=truth[truth.cell_type==q.attrs['kind']].set_index('gene')
    rows=[]
    for a0 in range(0,len(nm),1600):
        s=slice(a0,a0+1600)
        x=y[:,s].astype(np.float32)/(q.total.to_numpy(np.float32)[:,None]/np.float32(1.e6))
        obs=regress(q.Age,x,z)
        assert obs['predictores']==14
        v=pd.DataFrame({k:obs[k]for k in ['n','df','beta','se','p_clasica','hc3','p','li','ls','min_sin_una','max_sin_una','r2','r2adj','parcial','max_hat']})
        v.insert(0,'gen',nm[s])
        v['cpm']=np.asarray(x,float).mean(axis=0)
        v['positivas']=(y[:,s]>0).sum(axis=0)
        v['nucleos']=det[:,s].sum(0)
        v['constante']=np.ptp(x,axis=0)==0
        v['p_clasica']=v.p_clasica.where(~v.constante)
        v['p']=v.p.where(~v.constante)
        v['estable']=(v.min_sin_una*v.max_sin_una)>0
        v['prueba']=v.p_clasica.notna()
        v['publicada']=v.gen.isin(r.index)
        v['q_original']=v.gen.map(r.p_value_bh)
        v['p_original']=v.gen.map(r.p_value)
        v['beta_publicada']=v.gen.map(r.slope)
        v['r2aj_publicado']=v.gen.map(r.adjusted_r_squared)
        rows.append(v)
    u=pd.concat(rows,ignore_index=True)
    u.insert(0,'tipo',q.attrs['kind'])
    assert len(u)==38606 and u.gen.is_unique and u.publicada.sum()==len(r)
    high=u[u.publicada]
    assert len(high)>0 and high.prueba.all()
    np.testing.assert_allclose(high.beta,high.beta_publicada,atol=1.e-6,rtol=0.)
    np.testing.assert_allclose(high.r2adj,high.r2aj_publicado,atol=1.e-6,rtol=0.)
    assert (u.prueba==~u.constante).all()
    for suf,key in [('clasica','p_clasica'),('robusta','p')]:
        u['q_'+suf]=bh(u[key])
        u['q_'+suf+'_lista']=bh(u[key].fillna(1.))
    return u
def diagnostic(u):
    x=u[u.publicada].copy()
    summary=[];different=[]
    for typ,v in u.groupby('tipo',sort=True):
        for style in ('clasica','clasica_lista','robusta','robusta_lista','global','global_robusta'):
            qt=v['q_'+style]
            pp=qt.lt(.05)
            proposed=pp&v.r2adj.gt(.3)
            listed=v.publicada
            found=proposed&listed
            diff=np.log(qt[listed]/v.q_original[listed])
            summary.append(dict(tipo=typ,ajuste=style,genes=len(v),medidos=v.prueba.sum(),con_bh=pp.sum(),con_r2=v.r2adj.gt(.3).sum(),
                    ambas=proposed.sum(),publicadas=listed.sum(),coinciden=found.sum(),faltan=(~proposed&listed).sum(),nuevas=(proposed&~listed).sum(),
                    mismo_signo_indexadas=v.loc[listed,'estable'].sum(),mediana_razon=np.exp(diff.median()),max_abs_log=abs(diff).max(),
                    q_coinciden=(abs(diff)<1.e-5).sum()))
            if style.startswith('clasica'):
                sub=v[proposed^listed].copy()
                sub.insert(0,'ajuste',style)
                different.append(sub)
    return pd.DataFrame(summary),pd.concat(different,ignore_index=True)
def main(root):
    t,peaks=loadt(root)
    meta,names,cnt,det=readpacked(root)
    d=demographics(root)
    tables=[]
    for typ in TYPES:
        q,y,f=pseudobulk(meta,cnt,det,d,typ)
        q.attrs['kind']=typ
        v=results(q,names,y,f,t)
        tables.append(v)
        print(typ,len(q),v.prueba.sum(),v.publicada.sum(),flush=True)
    u=pd.concat(tables,ignore_index=True)
    assert len(u)==270242 and u.publicada.sum()==270
    u['q_global']=bh(u.p_clasica);u['q_global_robusta']=bh(u.p)
    a,b=diagnostic(u)
    out=root/'res'
    emit(out,'pfc_barrido_control',a)
    emit(out,'pfc_barrido_frontera',b)
    emit(out,'pfc_barrido_seleccion',u[u.publicada])
    for typ,part in u.groupby('tipo'):emit(out,'pfc_barrido_total_'+typ,part)
    print(a[a.ajuste.isin(['clasica','clasica_lista'])][['tipo','ajuste','medidos','ambas','coinciden','faltan','nuevas','mediana_razon','max_abs_log','q_coinciden']].round(6).to_string(index=False),flush=True)
if __name__=='__main__':main(Path(sys.argv[1]))
