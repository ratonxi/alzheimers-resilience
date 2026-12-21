"""Censo post hoc de la frontera entre la tabla S3 y el barrido completo. No presupone el código de los autores."""
from r84_pfc_barrido import *
def main(root):
    t=[]
    for typ in TYPES:
        u=pd.read_csv(root/'res'/('r84_pfc_barrido_total_'+typ+'.tsv'),sep='\t',low_memory=False)
        assert len(u)==38606 and u.gen.is_unique and u.tipo.eq(typ).all()
        t.append(u)
    d=pd.concat(t,ignore_index=True)
    broad=d.loc[d.prueba,'gen'].unique()
    m0=len(broad)
    print('Genes no constantes, alguna clase',m0,flush=True)
    allq=[];pub=[];tests=[]
    for k,v in d.groupby('tipo',sort=True):
        z=v.copy()
        nom=z.publicada
        real=z.loc[nom,'q_original']
        mult=38606*(real/z.loc[nom,'q_clasica_lista'])
        m=round(float(mult.median()))
        assert m==37949
        # No se asume que se conozca el conjunto descartado.
        z['q_reconstruida']=np.minimum(1,z.q_clasica_lista*m/38606.)
        z['q_hc3_reconstruida']=np.minimum(1,z.q_robusta_lista*m/38606.)
        z['delta_q']=(z.q_reconstruida-z.q_original).abs()
        z['delta_logq']=abs(np.log(z.q_reconstruida/z.q_original))
        z['candidata']=z.q_reconstruida.lt(.05)&z.r2adj.gt(.3)
        z['estimada']=z.candidata&z.beta.abs().gt(.5)
        z['robusta']=z.q_hc3_reconstruida.lt(.05)&z.r2adj.gt(.3)&z.beta.abs().gt(.5)
        z['solo_anotados']=z.gen.isin(broad)
        assert z.estimada.equals(z.publicada)
        other=z.candidata&~nom
        allq.append(dict(tipo=k,m_inferido=m,m_mediana=mult.median(),m_min=mult.min(),m_max=mult.max(),no_constantes_union=m0,
           pruebas=z.prueba.sum(),con_r2_bh=z.candidata.sum(),publicadas=nom.sum(),nuevas=other.sum(),
           min_incl=z[nom].beta.abs().min(),max_excl=z[other].beta.abs().max(),desacuerdo=(nom!=z.estimada).sum(),
           max_dif_q=z.delta_q.max(),max_log_q=z.delta_logq.max(),tambien_hc3=(z.robusta&nom).sum(),nuevas_hc3=(z.robusta&~nom).sum(),
           pasan_05_38606=(z.q_clasica_lista.lt(.05)&z.r2adj.gt(.3)&z.beta.abs().gt(.5)).sum()))
        pub.append(z[z.candidata|z.robusta|z.gen.isin(['VGF','SCG2','RUNX2','ATP8B1','NEDD4L'])])
        for option,ns in [('efectiva',m),('universo',38606),('detectados',m0),('pruebas',z.prueba.sum())]:
            for beta0 in (0.,.25,.4,.45,.49,.5,.51,.55,.75,1.):
                pick=z.beta.abs().gt(beta0)&z.q_clasica_lista.lt(.05*38606/ns)&z.r2adj.gt(.3)
                tests.append(dict(tipo=k,universo=option,n=ns,umbral=beta0,recuperadas=(pick&nom).sum(),fallos=(~pick&nom).sum(),extras=(pick&~nom).sum(),total=pick.sum()))
    out=root/'res'
    emit(out,'pfc_regla',pd.DataFrame(allq))
    emit(out,'pfc_regla_perfiles',pd.concat(pub,ignore_index=True))
    emit(out,'pfc_regla_control',pd.DataFrame(tests))
    print(pd.DataFrame(allq)[['tipo','no_constantes_union','con_r2_bh','publicadas','desacuerdo','max_dif_q','tambien_hc3','nuevas_hc3']].to_string(index=False),flush=True)
if __name__=='__main__':main(Path(sys.argv[1]))
