"""Referencia de la rarefacción con 4.000 UMI. Cada sustitución conserva todos los núcleos originales."""
from r84_sea_igualada import *
from scipy.special import gammaln
Z=[('MTG','10Xv3.1'),('DFC','10Xv3.1'),('ITG','10xV3.1_HT'),('STG','10xV3.1_HT')]
def pzero(t,x,k=4000):
    # Producto exacto cuando la cantidad es pequeña y logaritmos cuando es grande.
    a=np.ones(len(x))
    j=(x>0)&(x<=24)
    if j.any():a[j]=missing(t[j],x[j],k)
    big=x>24
    j=big&(x<=t-k)
    a[big]=0
    if j.any():
        r=t[j].astype(float);s=x[j].astype(float)
        a[j]=np.exp(gammaln(r-s+1)-gammaln(r+1)+gammaln(r-k+1)-gammaln(r-k-s+1))
    return a
def actual(blob,cols,pid,grp,t,k,first,second,basevar=False):
    x=blob[first].to_numpy(dtype=np.int64)
    y=blob[second].to_numpy(dtype=np.int64)
    a=1.-cols[first];b=1.-cols[second]
    c=np.zeros(len(t))
    j=(x>0)&(y>0)
    if j.any():
        c[j]=a[j]+b[j]-1.+pzero(t[j],x[j]+y[j],k)
    require(np.max(c-a*b)<2.e-8 and c.min()>=-1.e-10,'Raíz')
    if basevar:
        z=joint(t,x,y,k)
        for f,r in zip((a,b,c),z,strict=True):np.testing.assert_allclose(f,r,rtol=1.e-8,atol=2.e-10)
    cov=decomposed(pid,grp,a,b,c)
    rates=decomposed(pid,grp,x/t,y/t,(x*y)/(t*(t-1.)))
    m=calculations(cov,1.,False)
    n=calculations(rates,10000.,False)
    if 'diferencia' not in m:return dict(positivo=0)
    return dict(positivo=m['peso'],personas=m['personas'],misma=m['misma'],otra=m['otra'],
       diferencia=m['diferencia'],relativa=odds(m['diferencia'],m['otra']),competencia=m['competencia'],
       tasa=n['diferencia'],relativa_tasa=odds(n['diferencia'],n['otra']),igual_persona=m['media_persona'])
def run_control(root,cl):
    rows=[];summary=[];panel=[]
    q=controls(root,cl);u=retrieve(root,cl)
    ref=pd.read_csv(root/f'res/r84_sea_igualada_{cl}.tsv',sep='\t')
    for r,tech in Z:
        key=dict(region=r,metodo=tech,tipo=cl)
        d=u[(~u.failure)&u.r.eq(r)&u.assay.eq(tech)&u.u.ge(4000)].reset_index(drop=True)
        if not len(d):continue
        qq=q[q.region.eq(r)]
        if len(qq)!=200:continue
        t=d.u.to_numpy(dtype=np.int64)
        cd=codes(d);bins=coarsen([cd[w]for w in ('pid','load','sub')])
        ids=d.pid.to_numpy(dtype=np.int64)
        select=set(qq.gen)|set(ACT)
        print('Controles UMI',r,cl,len(t),len(select),flush=True)
        cols={g:pzero(t,d[g].to_numpy(dtype=np.int64))for g in select}
        def value(a,b,base=False):return actual(d,cols,ids,bins,t,4000,a,b,base)
        priority=value('RUNX2','VGF',True)
        val=ref.loc[(ref.region==r)&(ref.metodo==tech)&(ref.medida=='deteccion')&(ref.umbral==4000)&(ref.modelo=='principal'),'diferencia'].iat[0]
        np.testing.assert_allclose(val,priority['diferencia'],rtol=2.e-9,atol=1.e-10)
        for goal in ['RUNX2','VGF']:
            blocks=[]
            for gene in qq.loc[qq.objetivo.eq(goal),'gen']:
                a,b=(gene,'VGF')if goal=='RUNX2'else ('RUNX2',gene)
                blocks.append(dict(**key,reemplazado=goal,gen=gene,**value(a,b)))
            rows.extend(blocks)
            tab=pd.DataFrame(blocks)
            for k in ['diferencia','relativa','tasa','relativa_tasa','igual_persona']:
                arr=tab[k].dropna()
                reward=priority[k]
                summary.append(dict(**key,reemplazado=goal,metrica=k,valor=reward,validos=len(arr),
                       menor_igual=int(np.sum(arr<=reward)),mediana=arr.median(),p05=arr.quantile(.05),p95=arr.quantile(.95)))
        for first,second in [('RUNX2','VGF')]+[(a,'VGF') for a in ACT if a not in ['VGF','RUNX2']]+[('RUNX2',a)for a in ACT if a not in ['VGF','RUNX2']]:
            panel.append(dict(**key,respuesta=first,marcador=second,**value(first,second)))
    for k,data in [('control',rows),('posicion',summary),('actividad',panel)]:emit(root/'res','sea_4k_'+k+'_'+cl,data)
    tb=pd.DataFrame(summary)
    print(tb[tb.metrica.isin(['diferencia','relativa'])].round(5).to_string(index=False),flush=True)
if __name__=='__main__':
    for cl in sys.argv[2:]:run_control(Path(sys.argv[1]),cl)
