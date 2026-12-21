from r75_rph_comun import *
from r6_pan_completo import load_all,PACK
from itertools import product
LABELS=['MTG','DFC','ITG','STG','V1C']
def pack():
    pieces=[]
    for cl in TYPES:
        d=load_all(cl)
        for (r,method),(q,t)in d.items():
            if r not in LABELS:continue
            u=q[['n','prof','ln','balance','rinlocal','AT8','NeuN','placas','nAT8','suma_X']].copy()
            u['tecnica']=method;u['region']=r;u['grupo']=cl
            u['logcells']=np.log(q.n)
            u=u.join(terms(t[GEN],q.suma_X))
            pieces.append(u.reset_index())
    a=pd.concat(pieces,ignore_index=True)
    demand(not a.duplicated(['id','region','tecnica','grupo']).any(),'Pseudobulks repetidos')
    demand(a.groupby(['id','region']).AT8.nunique().max()==1,'Lesión no constante entre tipos')
    return a
def fit(t,which):
    value=t[which]
    qc=['prof','logcells','balance','rinlocal']
    core=['NeuN','placas']
    for label,adj in [('tau',[]),('calidad',qc),('otras',core),('todas',qc+core)]:
        yield dict(modelo=label,**hc3(t.AT8,value,t[adj]))
def slopes(tables):
    out=[]
    for (r,method,cl),q in tables.groupby(['region','tecnica','grupo']):
        u=q.dropna(subset=['AT8'])
        for which in MAIN[:3]:
            if len(u)<12:continue
            rho=stats.spearmanr(u.AT8,u[which])
            for item in fit(u,which):
                out.append(dict(region=r,tecnica=method,grupo=cl,variable=which,nucleos=int(u.n.sum()),rho=rho.statistic,p_rho=rho.pvalue,**item))
    s=pd.DataFrame(out)
    s['holm10']=s.groupby(['region','tecnica','variable','modelo']).p.transform(lambda v:p_adjust(v,m=10))
    s['holm10_rho']=s.groupby(['region','tecnica','variable','modelo']).p_rho.transform(lambda v:p_adjust(v,m=10))
    s['holm_todo']=p_adjust(s.p)
    return s
def difference(t):
    out=[]
    for (r,m),q in t.groupby(['region','tecnica']):
        x=q[q.grupo=='Sst'].set_index('id').dropna(subset=['AT8'])
        covs=['prof','logcells','balance','rinlocal']
        equal=['AT8','NeuN','placas']
        for target in TYPES[1:]+['otros_completos','otras_interneuronas','otras_excitadoras']:
            types=[target]if target in TYPES else TYPES[1:] if target=='otros_completos'else ['Pvalb','Vip','Lamp5','Pax6','Sncg']if target=='otras_interneuronas'else ['L23-IT','L4-IT','L5-IT','L6-IT']
            ref=q[q.grupo.isin(types)].copy()
            avail=ref.groupby('id').grupo.nunique().loc[lambda y:y==len(types)].index
            same=x.index.intersection(avail)
            if len(same)<12:continue
            a=x.loc[same]
            y=ref.loc[ref.id.isin(same)].groupby('id')[MAIN[:3]+covs+equal].mean().loc[same]
            np.testing.assert_allclose(a[equal],y[equal],equal_nan=True,atol=1.e-12)
            c=a[equal].join(a[covs]-y[covs])
            for measure in MAIN[:3]:
                for field,values in [('Sst',a[measure]),('comparador',y[measure]),('diferencia',a[measure]-y[measure])]:
                    c[measure]=values
                    for row in fit(c,measure):
                        out.append(dict(region=r,tecnica=m,comparado=target,medida=field,variable=measure,**row))
    f=pd.DataFrame(out)
    f['holm12']=f.groupby(['region','tecnica','variable','medida','modelo']).p.transform(lambda v:p_adjust(v,m=12))
    x=f[(f.medida=='diferencia')&(f.variable==RAT)&(f.modelo=='tau')].index
    f.loc[x,'holm_principal']=p_adjust(f.loc[x,'p'])
    z=f.pivot(index=['region','tecnica','comparado','variable','modelo'],columns='medida',values='b').dropna()
    demand((z.Sst-z.comparador-z.diferencia).abs().max()<1.e-8,'Contrastes de pares')
    return f
def main(out):
    t=pack()
    s=slopes(t);emit(s,out,'tipos')
    print(s[(s.region=='MTG')&(s.tecnica=='10Xv3.1')&(s.variable==RAT)&(s.modelo=='tau')][['grupo','n','rho','p_rho','holm10_rho','b','p','holm10']].round(5).to_string(index=False),flush=True)
    f=difference(t)
    emit(f,out,'tipos_pares')
    print(f[(f.region=='MTG')&(f.tecnica=='10Xv3.1')&(f.variable==RAT)&(f.medida=='diferencia')&f.comparado.isin(['Pvalb','L23-IT','otros_completos'])][['comparado','modelo','n','b','li','ls','p','holm12']].round(6).to_string(index=False),flush=True)
if __name__=='__main__':main(Path(sys.argv[3]))
