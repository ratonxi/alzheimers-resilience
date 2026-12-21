"""Asociaciones agregadas de RUNX2 y VGF en SEA-AD. Sin exportar identificadores."""
from r75_rph_comun import hc3,p_adjust,stats,demand,TYPES
from r75_rph_pareada import group_fit
from r6_pan_completo import load_all,PACK,clin
from r84_diseno import emit
from pathlib import Path
import numpy as np,pandas as pd,sys
R,V='RUNX2','VGF'
QC=['prof','logcells','balance','rinlocal']
BIO=['edad','mujer']
PATH=['AT8','placas','NeuN']
COV=QC+BIO+PATH
SUB=['Sst','Pvalb','Lamp5','Vip']
GENES=[R,V,'SST','RPH3A','SYP','RAB3B']
def adjust(f,series,key='p',prefix='holm'):
    f[prefix+'_total']=p_adjust(f[key])
    f[prefix+'_familia']=f.groupby(series,dropna=False)[key].transform(lambda s:p_adjust(s))
def correlation(x,y):
    i=np.isfinite(x)&np.isfinite(y)
    if i.sum()<15 or min(np.ptp(x[i]),np.ptp(y[i]))==0:return dict(rho=np.nan,p_rho=np.nan)
    w=stats.spearmanr(x[i],y[i])
    return dict(rho=w.statistic,p_rho=w.pvalue)
def model(q,x,y,adj):
    v=q[[x,y,*adj]].dropna()
    if len(v)<15:return dict(n=len(v),b=np.nan,p=np.nan)
    return hc3(v[x],v[y],v[adj])
def load_sea():
    clinical=clin()
    t=clinical[BIO+['AT8_ITG']].rename(columns={'AT8_ITG':'tauITG'})
    demand(t.index.is_unique and t[BIO].notna().all().all(),'Metadatos incompletos')
    rows=[];obs=[]
    for cl in TYPES:
        for (r,tech),(q,u)in load_all(cl).items():
            demand(q.index.is_unique and q.index.equals(u.index)and q.index.isin(t.index).all(),'Muestras')
            demand((q.n>=50).all() and set(GENES).issubset(u.columns),'Genes')
            a=q[['n','suma_X',*PATH,'prof','balance','rinlocal']].copy().join(t)
            a['logcells']=np.log(q.n)
            a['region']=r;a['metodo']=tech;a['tipo']=cl
            for k in GENES:
                a[k+'_n']=u[k].astype(float)
                a[k+'_cpm']=a[k+'_n']*1.e6/q.suma_X
                a[k]=np.log2(a[k+'_cpm']+.5)
            if r=='ITG':np.testing.assert_allclose(a.tauITG,a.AT8,rtol=1.e-12,equal_nan=True)
            rows.append(a.reset_index())
            obs.append(dict(tipo=cl,region=r,metodo=tech,personas=len(q),nucleos=q.n.sum(),
              tau_local=q.AT8.notna().sum(),tau_ITG=a.tauITG.notna().sum(),edad_mediana=a.edad.median(),
              ambos=((a.RUNX2_n>0)&(a.VGF_n>0)).sum(),**{k+'_detectan':a[k+'_n'].gt(0).sum() for k in GENES},
              **{k+'_cpm':a[k+'_cpm'].median() for k in GENES}))
    d=pd.concat(rows,ignore_index=True)
    demand(not d.duplicated(['id','region','metodo','tipo']).any(),'Duplicados')
    demand(d.groupby(['id','region']).AT8.nunique().max()==1,'Lesión distinta')
    return d,pd.DataFrame(obs)
def separate(d,out):
    tests=[];simple=[]
    terms=[(R,V),('AT8',R),('AT8',V)]
    for (r,t,cl),q in d.groupby(['region','metodo','tipo']):
        if len(q)<15:continue
        for x,y in terms:
            base=dict(region=r,metodo=t,tipo=cl,nucleos=int(q.n.sum()),predictor=x,respuesta=y)
            simple.append(dict(**base,n=len(q),**correlation(q[x],q[y])))
            for label,adj in [('ninguno',[]),('calidad',QC),('edad_sexo',QC+BIO),('lesiones',COV),
                              ('anade_ITG',COV+['tauITG'])]:
                if label=='anade_ITG'and r=='ITG':continue
                cols=[u for u in adj if u!=x]
                tests.append(dict(**base,modelo=label,**model(q,x,y,cols)))
    a=pd.DataFrame(tests)
    adjust(a,['predictor','respuesta','modelo'])
    b=pd.DataFrame(simple)
    adjust(b,['predictor','respuesta'],'p_rho')
    emit(out,'sea_interna',a)
    emit(out,'sea_rangos',b)
    print(a.loc[(a.predictor==R)&(a.modelo=='lesiones')&(a.tipo=='Sst'),['tipo','region','metodo','n','b','li','ls','p','holm_familia']].round(5).to_string(index=False),flush=True)
def same_person(d,out):
    rows=[]
    for cl,g in d.groupby('tipo'):
        for pick in ['todas','una']:
            a=g.copy()
            if pick=='una':a=a.sort_values(['n','metodo'],ascending=False).drop_duplicates(['id','region'])
            for panel in ['regional','temporales']:
                q=a[a.region.isin(['MTG','STG','ITG'])]if panel=='temporales' else a
                for m,adj in [('region',[]),('calidad',QC),('lesiones',QC+PATH)]:
                    z=q.dropna(subset=[R,V,*adj])
                    z=z[z.groupby('id').region.transform('nunique')>=2].reset_index(drop=True)
                    if z.id.nunique()<15 or min(z[R].nunique(),z[V].nunique())<3:continue
                    ids=pd.factorize(z.id)[0]
                    region=pd.get_dummies(z.region+'_'+z.metodo,dtype=float,drop_first=True)
                    cov=pd.concat([region,z[adj]],axis=1)
                    if np.ptp((z[R]-z.groupby('id')[R].transform('mean')).to_numpy())<1.e-8:continue
                    res=group_fit(z[R],z[V],cov,ids)
                    rows.append(dict(tipo=cl,seleccion=pick,panel=panel,modelo=m,**res))
    x=pd.DataFrame(rows)
    x['holm_total']=p_adjust(x.p)
    x['holm10']=x.groupby(['seleccion','panel','modelo']).p.transform(lambda p:p_adjust(p,m=10))
    emit(out,'sea_intrapersona',x)
    print(x.loc[(x.seleccion=='una')&(x.modelo=='lesiones')&(x.tipo.isin(SUB)),['tipo','panel','n','personas','efecto_por_unidad','li','ls','p','holm10','holm_total']].round(5).to_string(index=False),flush=True)
def pooled(d,out):
    rows=[];checks=[]
    for (r,t),v in d[d.tipo.isin(SUB)].groupby(['region','metodo']):
        q=v[v.groupby('id').tipo.transform('size')==4].copy()
        if q.empty:continue
        j=q.groupby('id')
        checks.append(dict(region=r,metodo=t,con_cuatro=j.ngroups,con_alguna=v.id.nunique(),nucleos=int(q.n.sum())))
        if j.ngroups<15:continue
        a=j[PATH+BIO+QC].mean()
        a['logcells']=np.log(j.n.sum())
        for ag in ['por_celulas','misma_fraccion','por_lecturas']:
            w=q.n if ag=='por_celulas'else q.suma_X if ag=='por_lecturas'else pd.Series(1.,index=q.index)
            w=w/w.groupby(q.id).transform('sum')
            f=q.pivot(index='id',columns='tipo',values='n')
            if ag=='por_lecturas':f=q.pivot(index='id',columns='tipo',values='suma_X')
            f=f[SUB].div(f.sum(axis=1),axis=0)
            a[SUB]=f.loc[a.index,SUB]
            for k in (R,V):
                y=(w*q[k+'_cpm']).groupby(q.id).sum()
                a[k]=np.log2(y+.5)
                if ag=='por_lecturas':np.testing.assert_allclose(y,j[k+'_n'].sum()*1.e6/j.suma_X.sum(),rtol=2.e-13)
            for label,adj in [('simple',[]),('calidad',QC+BIO),('lesiones',COV),('composicion',COV+SUB[:3])]:
                rows.append(dict(region=r,metodo=t,mezcla=ag,modelo=label,**correlation(a[R],a[V]),**model(a,R,V,adj)))
    frame=pd.DataFrame(rows)
    adjust(frame,['modelo'])
    emit(out,'sea_mezcla',frame)
    emit(out,'sea_cuatro',checks)
    print(frame.loc[(frame.metodo=='10Xv3.1')&(frame.modelo.isin(['simple','lesiones','composicion'])),['region','mezcla','modelo','n','rho','b','p','holm_familia']].round(5).to_string(index=False),flush=True)
def main(root):
    d,o=load_sea()
    out=root/'res'
    emit(out,'sea_cobertura',o)
    print('Filas',len(d),'soporte',d.id.nunique(),flush=True)
    separate(d,out)
    same_person(d,out)
    pooled(d,out)
if __name__=='__main__':main(Path(sys.argv[1]))
