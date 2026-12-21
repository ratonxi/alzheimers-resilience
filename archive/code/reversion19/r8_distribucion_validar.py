"""Validar BBB y logBB con razones cerebro/plasma de la literatura de ChEMBL 37."""
from r8_barrera import *
import sys
from scipy import stats
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
P='bbb_combined_cls'
L='b3db_logbb'
def prepare(base):
    b=base/'distribucion'
    d=pd.read_parquet(b/'registros.parquet')
    t=pd.read_parquet(b/'predichas.parquet')
    need(len(d)==3486 and len(t)==2562,'Selección de origen')
    q=d.merge(t,on=['parent','ik1','smiles'],how='left',validate='m:1')
    need(q.ik.notna().all() and q.activity_id.is_unique,'Vinculación')
    q['y']=np.log10(q.standard_value.to_numpy(float))
    need(np.isfinite(q.y).all() and q.y.notna().all(),'Valor de referencia')
    for s,k in [('p',P),('l',L)]:
        known=pd.read_parquet(base/'modelos_limites'/('interno_'+k+'.parquet'),columns=['ik14'])
        seen=set(known.ik14)
        q['fuera_'+s]=~(q['conectividad_'+k]|q.ik0.str[:14].isin(seen))
        need(np.array_equal(q['fuera_'+s],~(q.con.isin(seen)|q.ik0.str[:14].isin(seen)|q.ik1.str[:14].isin(seen))),'Conectividad')
        q[s]=q[k+'_recorte'];q[s+'_sin']=q[k+'_archivo']
    q['fuera']=q.fuera_p&q.fuera_l
    q['nuevo']=q.fuera&(~q['misma_familia_'+P])&(~q['misma_familia_'+L])
    need(np.isfinite(q[['p','l','p_sin','l_sin']]).all().all(),'Valores del modelo')
    need(q.groupby('ik')[['p','l']].nunique().to_numpy().max()==1,'Identidad o puntuación no única')
    return q
def clusters(a):
    # Dos estructuras de un mismo documento han de remuestrearse juntas. Cierre transitivo.
    i,ik=pd.factorize(a.ik)
    j,doc=pd.factorize(a.doc)
    need(i.min()>=0 and j.min()>=0,'Falta enlace documental')
    n=len(ik)+len(doc)
    g=coo_matrix((np.ones(len(i)),(i,j+len(ik))),shape=(n,n)).tocsr()
    nr,grp=connected_components(g,directed=False)
    m=pd.Series(grp[:len(ik)],index=ik)
    need(a.assign(k=a.ik.map(m)).groupby('doc').k.nunique().max()==1,'Se ha partido un documento')
    return m
def combine(a):
    docs=a.groupby(['ik','doc']).y.median().groupby('ik').median()
    z=a.groupby('ik').agg(n=('doc','size'),g=('doc','nunique'),familia=('scaf','first'),ymin=('y','min'),ymax=('y','max'),
        p=('p','first'),l=('l','first'),p_sin=('p_sin','first'),l_sin=('l_sin','first'),year=('year','min'))
    z['y']=docs;z['componente']=clusters(a)
    z['cruza']=(z.ymin< -1)&(z.ymax>=-1)
    return z
def errors(y,z):
    err=z-y
    den=np.sum((y-y.mean())**2)
    return dict(rmse=np.sqrt(np.mean(err**2)),mediana_factor=10**np.median(abs(err)),
          factor_dos=np.mean(abs(err)<=np.log10(2.)),mediana_sesgo=np.median(err),
          r2=1.-np.sum(err**2)/den if den>0 else np.nan,
          rho=stats.spearmanr(y,z).statistic if np.ptp(z) and np.ptp(y) else np.nan)
def interval(v,need=0.95):
    v=np.asarray(v,float);k=np.isfinite(v)
    return tuple(np.quantile(v[k],[.025,.975])) if k.mean()>=need and k.any() else (np.nan,np.nan)
def ratio(a,b):
    return np.divide(a,b,out=np.full(len(a),np.nan),where=b>0)
def summarize(z,key,ngroups=None,nreps=1999):
    true=z.y.to_numpy()
    y=true>=-1.
    s=z[key].to_numpy()
    threshold=.5 if key[0]=='p'else -1.
    dec=s>=threshold
    u=pcounts(y,s,threshold)
    u['prevalencia']=y.mean()
    u['auc']=aucscore(y,s)
    if np.isfinite(u['auc']):
        np.testing.assert_allclose(roc_auc_score(y,s),u['auc'],rtol=0,atol=1.e-12)
    if key[0]=='l':u.update(errors(true,s))
    if ngroups is None:ngroups=z.componente
    ids,ix=np.unique(np.array(ngroups),return_inverse=True)
    u.update(grupos=len(ids),grupo_mas_grande=int(np.bincount(ix).max()))
    if nreps<2 or len(ids)<3:return u
    vals={}
    def add(k,v):vals.setdefault(k,[]).append(v)
    rng=np.random.default_rng(814513)
    kk=np.column_stack([y&dec,~y&~dec,y&~dec,~y&dec])
    sm=np.zeros((len(ids),4),dtype=np.int64)
    np.add.at(sm,ix,kk)
    if key[0]=='l':
        sm2=np.column_stack([true,true**2,(true-s)**2])
        g2=np.zeros((len(ids),3))
        np.add.at(g2,ix,sm2)
        js=np.argsort(abs(true-s));err=np.sort(abs(true-s));dist=ix[js]
    for j in range(0,nreps,96):
        m=rng.multinomial(len(ids),np.full(len(ids),1./len(ids)),size=min(96,nreps-j))
        hits,tn,fn,fp=(m@sm).T
        n=hits+tn+fn+fp
        add('auc',weighted(y,s,m[:,ix]))
        add('acierto',(hits+tn)/n)
        add('sensibilidad',ratio(hits,hits+fn))
        add('especificidad',ratio(tn,tn+fp))
        add('vpp',ratio(hits,hits+fp))
        add('vpn',ratio(tn,tn+fn))
        if key[0]=='l':
            sy,sy2,err2=(m@g2).T
            add('rmse',np.sqrt(err2/n))
            add('r2',1.-ratio(err2,sy2-sy**2/n))
            cum=np.cumsum(m[:,dist],axis=1)
            lo=np.argmax(cum>((n-1)//2)[:,None],1)
            hi=np.argmax(cum>(n//2)[:,None],1)
            add('mediana_factor',10**(.5*(err[lo]+err[hi])))
    for k,v in vals.items():
        u[k+'_li'],u[k+'_ls']=interval(np.concatenate(v))
    return u

def definitions(q):
    yield 'completo',q
    yield 'fuera_clasificador',q[q.fuera_p]
    yield 'fuera_log',q[q.fuera_l]
    yield 'fuera_familias',q[q.nuevo]
    a=q[q.fuera]
    yield 'principal',a
    yield 'posterior_2021',a[a.year>2021]
    yield 'solo_anterior_2022',a[a.year<=2021]
    incr=a.groupby('ik').year.transform('min')
    yield 'estreno_post_2021_panel',a[incr.gt(2021)]
    for k in ('rata','raton'):
        yield k,a[a.especie.eq(k)]
    for k in ('total','medicion_unica','LC','estable','fuente','conexion_estable'):
        yield k,a[a[k]]
    yield 'no_declara_total',a[~a.total]
    yield 'un_componente_exacto',a[(~a.sm0.str.contains('.',regex=False))&a.ik0.eq(a.ik)]
    yield 'sin_igualdad_medida',a[~np.isclose(a.standard_value,.1,rtol=0,atol=1.e-10)]
    yield 'tiempo_conocido',a[a.tiempo_h.notna()]
    yield 'tiempo_menos_1h',a[a.tiempo_h<1.]
    yield 'tiempo_1h',a[a.tiempo_h==1.]
    yield 'tiempo_mas_1_a_4h',a[(a.tiempo_h>1)&(a.tiempo_h<=4)]
    yield 'tiempo_mas_4h',a[a.tiempo_h>4.]
    yield 'rango_centesima_diez',a[a.standard_value.between(.01,10.)]
    yield 'solo_ik_con_un_doc',a[a.groupby('ik').doc.transform('nunique')==1]
    yield 'solo_ik_con_un_registro',a[a.groupby('ik').doc.transform('size')==1]
    for k in ('doc','scaf'):
        r=a.groupby(k).ik.nunique().sort_values(ascending=False,kind='stable')
        for n in (1,5,20):
            yield f'sin_{k}_{n}',a[~a[k].isin(r.index[:n])]
def same(a,k,key):
    r=a.groupby([k,'ik'],as_index=False).agg(y=('y','median'),pred=(key,'first'),comp=('comp','first'))
    # Una pareja de estructuras por grupo experimental. Igual peso por grupo o por par.
    r['label']=r.y>=-1.
    info=[]
    for _,g in r.groupby(k):
        n1=int(g.label.sum());n0=len(g)-n1
        if n1 and n0:
            s=aucscore(g.label,g.pred)
            info.append((g.comp.iat[0],n1*n0,s))
    row=dict(grupos=r[k].nunique(),celdas=len(r),varios=len(info))
    if not info:return row
    co,number,aucs=np.array(info).T
    cc,ix=np.unique(co,return_inverse=True)
    sm=np.zeros((len(cc),4))
    np.add.at(sm,ix,np.column_stack([aucs*number,number,aucs,np.ones(len(aucs))]))
    rng=np.random.default_rng(814813)
    b=rng.multinomial(len(cc),np.full(len(cc),1./len(cc)),size=1999)@sm
    row.update(pares=int(number.sum()),componentes=len(cc),auc_pares=np.average(aucs,weights=number),auc_grupo=aucs.mean())
    if len(cc)>=3:
        for index,h in [(0,'pares'),(2,'grupo')]:
            row['inf_'+h],row['sup_'+h]=interval(b[:,index]/b[:,index+1])
    return row
def run(home,base,out):
    q=prepare(base)
    flow=[];summary=[];within=[];checks=[];dev=[]
    for body,d in q.groupby('cuerpo',sort=True):
        print('Serie',body,'filas',len(d),flush=True)
        for label,a in definitions(d):
            if body!='BPR'and label not in ('completo','principal','fuera_familias','raton','rata','posterior_2021','total','sin_doc_1','sin_scaf_1'):continue
            if len(a)==0:continue
            z=combine(a)
            meta=dict(serie=body,capa=label)
            flow.append(dict(**meta,registros=len(a),claves=len(z),docs=a.doc.nunique(),ensayos=a.assay.nunique(),
              identificadores=a.chembl_id.nunique(),conectividades=a.con.nunique(),familias=a.scaf.nunique(),
              repetidas=(z.n>1).sum(),varios_doc=(z.g>1).sum(),iguales_actividad=(a.standard_value==.1).sum(),
              cruza=z.cruza.sum(),iguales_clave=(z.y==-1).sum(),exactamente_total=a.total.sum(),posteriores_2021=(a.year>2021).sum(),
              vistas_p=(~a.fuera_p).sum(),vistas_l=(~a.fuera_l).sum(),cambio_ik=(~a.estable).sum(),cambio_grafo=(~a.conexion_estable).sum(),
              minimo=a.standard_value.min(),mediana=a.standard_value.median(),maximo=a.standard_value.max()))
            if len(z)<4:continue
            if label in ('principal','fuera_familias','posterior_2021','medicion_unica','sin_doc_5','sin_scaf_5'):
                ac=a.assign(comp=a.ik.map(z.componente))
                for k in ('doc','assay'):
                    need(ac.groupby(k).comp.nunique().max()==1,'Grupo partido')
                    for key in ('p','l'):
                        within.append(dict(**meta,agrupacion=k,modelo=key,**same(ac,k,key)))
            groups=[('sin_filtrar',z)]
            if label=='principal':
                groups+=[('sin_discrepancia',z[~z.cruza]),('sin_igualdad',z[abs(z.y+1.)>1.e-10]),
                         ('medidas_discrepantes',z[z.cruza])]
                r=z.groupby('familia').size()
                for key in ('p','l'):
                    cv=.50 if key=='p'else -1.
                    t=z[key]>=cv;t0=z[key+'_sin']>=cv;ok=z.y>=-1.
                    checks.append(dict(**meta,modelo=key,n=len(z),de_no_a_si=(t&~t0).sum(),de_si_a_no=(~t&t0).sum(),
                        mejora=((t==ok)&(t0!=ok)).sum(),pierde=((t!=ok)&(t0==ok)).sum(),
                        ma=sum(abs(z[key]-z[key+'_sin']))/len(z),maximo=max(abs(z[key]-z[key+'_sin']))))
                bins=np.array([0.,.20,.50,.70,.90,1.0001])
                for low,high in zip(bins[:-1],bins[1:]):
                    h=z[(z.p>=low)&(z.p<high)]
                    if len(h):
                        dev.append(dict(**meta,desde=low,hasta=high,n=len(h),observada=(h.y>=-1.).mean(),
                            probabilidad_media=h.p.mean(),razon_mediana=10**h.y.median(),negativos=(h.y< -1.).sum()))
            for sub,h in groups:
                if len(h)<3:continue
                for key in ('p','l','p_sin','l_sin') if label=='principal'and sub=='sin_filtrar'else ('p','l'):
                    r=summarize(h,key,nreps=1999 if label=='principal' or body=='BPR'else 999)
                    summary.append(dict(**meta,exclusion=sub,modelo=key,**r))
                    if label=='principal'and sub=='sin_filtrar' and key in ('p','l'):
                        print(key,r['n'],r['pos'],r['fp'],r['fn'],round(r['auc'],4),flush=True)
    for k,data in [('muestras',flow),('metricas',summary),('interna',within),('limites',checks),('probabilidades',dev)]:
        emit(pd.DataFrame(data),out,'BPR_'+k)
if __name__=='__main__':run(*map(Path,sys.argv[1:4]))
