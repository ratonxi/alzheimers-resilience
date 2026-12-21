"""Enlaces y diferencias por persona del multioma de SEA-AD. No exportar identificadores."""
from pathlib import Path
import numpy as np,pandas as pd
import sys,hashlib,os,math,itertools
from scipy import stats
H='IntHigh_ADNC'
L='LowNotAD_Control'
ZONES=('MTG','DFC','AnG','V1C','FI','HIP','LEC')
PRIMARY=('centro','flancos','VGF')
MORE=('ancho','solo_flancos','solo_centro','dos_SST','VGF_regional')
OUT=PRIMARY+MORE
PRED=('SST','VGF')
def need(x,msg):
    if not x:raise ValueError(msg)
def sha(x):
    with x.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def emit(out,name,t):
    a=pd.DataFrame(t)
    need(not set(a.columns).intersection({'link','j','i','sub','person','id','sample_id','Donor ID','subject','donor'}),'Contenido individual')
    path=out/('r75_sst_'+name+'.tsv')
    out.mkdir(exist_ok=True,parents=True)
    b=a.to_csv(sep='\t',index=False,float_format='%.13g',lineterminator='\n').encode()
    if path.exists():need(path.read_bytes()==b,'Ver resultados '+path.name)
    else:
        tmp=path.with_suffix('.nuevo');tmp.write_bytes(b);os.replace(tmp,path)
    print(path.name,len(a),flush=True)
def cat(folder,name):
    return pd.read_csv(folder/('r75_'+name+'.tsv'),sep='\t')
def read_join(folder):
    f=folder/'local_todos.parquet'
    need(sha(f)==cat(folder,'local_enlaces').sha256.iat[0],'Resumen de vinculación')
    a=pd.read_parquet(f)
    need(len(a)==27746 and a.j.is_unique and a.person.nunique()==51,'Tabla original')
    parts=[]
    regions=[]
    pairs=0
    z0=cat(folder,'atac_picos_sst').set_index('gen')
    need(z0.loc['VGF','pico']=='chr7:101159531-101171997'and z0.loc['SST','pico']=='chr3:187665501-187673935','Coordenadas de subclase')
    for zone in ZONES:
        info=cat(folder,'atac_validar_'+zone).iloc[0]
        q=cat(folder,'atac_region_'+zone).set_index('gen')
        need(q.loc['SST','pico']=='chr3:187670058-187670593'and q.loc['VGF','pico']=='chr7:101158619-101174695','Coordenadas regionales')
        p=folder/f'principal_{zone}.parquet'
        need(sha(p)==info.sha256,'Control de lectura '+zone)
        w=pd.read_parquet(p)
        n=len(w)
        need(info.enlazados==info.buscados==info.validos==n and w.valido.all() and w.usado_r2.all(),'Cobertura')
        z=a.loc[a.zona==zone].set_index('j').loc[w.j].reset_index()
        need(len(z)==n and z.previo.sum()==info.coinciden_previos and w.j.is_unique,'Cobertura y repetidos')
        pairs+=int(z.previo.sum())
        for col in set(z.columns)&set(w.columns):
            need(np.array_equal(z[col].to_numpy(),w[col].to_numpy()),'Cambio de variable '+zone+' '+col)
        need(np.array_equal(z.u_SST,w.n_sst) and np.array_equal(z.u_VGF,w.n_vgf),'ARN')
        cols=[k for k in w if k.startswith('r_')]+['picos_regionales','fail_r2']
        parts.append(w[['j']+cols].copy())
        regions.append(dict(zona=zone,nucleos=n,personas=z.person.nunique(),incluidos_antes=z.previo.sum(),
              componentes_fallidos=(w.fail|w.fail_r2|w.rnafail).sum(),picos_metadatos_igual_regional=(w.picos_r2==w.picos_regionales).sum(),
              picos_metadatos_igual_subclase=(w.picos_r2==w.picos).sum(),anidados=(w.r_SST<=w.s_SST).sum(),
              igual_cuenta=(w.r_SST==w.s_SST).sum(),VGF_anidados=(w.r_VGF>=w.s_VGF).sum()))
    need(pairs==498,'Posiciones anteriores')
    a=a.merge(pd.concat(parts,ignore_index=True),on='j',how='left',validate='1:1')
    cols=['s_SST','r_SST','s_VGF','r_VGF','u_SST','u_VGF','genes','u','f','picos','picos_regionales','sub','zona','assay','estrato']
    need(not a[cols].isna().any().any(),'Faltantes')
    need((a.s_SST>=a.r_SST).all() and (a[cols[:6]]>=0).all().all(),'Cuentas')
    need(a.groupby('person').estrato.nunique().max()==1 and set(a.estrato)=={H,L},'Grupos de anatomía patológica')
    a['valid']=~(a.rnafail|a.fail|a.fail_r2)
    a['S']=a.u_SST.gt(0).astype(int);a['V']=a.u_VGF.gt(0).astype(int)
    need((a.S+a.V==a.both).all(),'Fenotipos')
    a['brazo']=np.array(['ninguno','SST','VGF','ambos'])[(a.S+2*a.V).to_numpy(int)]
    a['centro']=a.r_SST.gt(0)
    a['flancos']=a.s_SST.gt(a.r_SST)
    a['ancho']=a.s_SST.gt(0)
    a['solo_flancos']=a.flancos&~a.centro
    a['solo_centro']=a.centro&~a.flancos
    a['dos_SST']=a.flancos&a.centro
    a['VGF']=a.s_VGF.gt(0)
    a['VGF_regional']=a.r_VGF.gt(0)
    need((a.ancho==(a.centro|a.flancos)).all(),'Detección')
    for k in ('genes','u','f','picos','picos_regionales'):
        need((a[k]>0).all(),'Escala de calidad')
    a['grupo']=pd.factorize(pd.MultiIndex.from_frame(a[['person','zona','sub','assay']]))[0]
    return a,regions
def technical(d,first='SST',second='VGF',peaks='picos'):
    u=d['u'].to_numpy(float)-d['u_'+first].to_numpy(float)-d['u_'+second].to_numpy(float)
    g=d['genes'].to_numpy(float)-(d['u_'+first].to_numpy()>0)-(d['u_'+second].to_numpy()>0)
    t=np.column_stack([u,g,d['f'],d[peaks]]).astype(float)
    need(np.isfinite(t).all()and(t>0).all(),'Calidad excluyendo ambos marcadores')
    return np.log10(t)
def get_q(d):
    t=technical(d)
    return t-t.mean(0)
def demean(v,g):
    _,inv,ns=np.unique(g,return_inverse=True,return_counts=True)
    n=len(ns)
    total=np.zeros((n,v.shape[1]))
    np.add.at(total,inv,v)
    return v-(total/ns[:,None])[inv],n
def design(data,X,B,method):
    if method=='sin':return X
    if method=='cuadrado':return np.column_stack([X,B,B**2])
    if method=='sin_genes':return np.column_stack([X,B[:,[0,2,3]]])
    if method=='regional':
        extra=np.log10(data.picos_regionales.to_numpy(float))
        return np.column_stack([X,B[:,:3],extra])
    need(method=='lineal','Modelo')
    return np.column_stack([X,B])
def assess(g,X,Y):
    n=len(g);p=X.shape[1]
    if n<30:return None,'menos_30',0
    if any(w.sum()<3 or (n-w.sum())<3 for w in X[:,:2].T):
        return None,'pocos_positivos_o_negativos',0
    u,ng=demean(np.column_stack([X,Y]),g)
    if n-ng-p<10:return None,'pocos_grados',n-ng-p
    x=u[:,:p];y=u[:,p:]
    coef,_,rank,_=np.linalg.lstsq(x,y,rcond=1.e-10)
    if rank<p:return None,'rango',n-ng-p
    return coef[:2]*100,'ok',n-ng-p
def by_person(d,X,Y,groups=None):
    rows=[];meta=[]
    if groups is None:groups=d.grupo.to_numpy()
    pr=d.person.to_numpy();en=d.estrato.to_numpy()
    for pid in np.unique(pr):
        k=pr==pid
        a,reason,df=assess(groups[k],X[k],Y[k])
        if a is not None:rows.append(a)
        meta.append(dict(person=pid,estrato=en[k][0],n=k.sum(),df=df,razon=reason))
    m=pd.DataFrame(meta);ok=m[m.razon=='ok']
    return np.asarray(rows).reshape(len(ok),2,Y.shape[1]),ok.reset_index(drop=True),m
def outputset(d,method='lineal',pred=None,regions=OUT,base=None):
    if pred is None:pred=d[['S','V']].to_numpy(float)
    if base is None:base=get_q(d)
    X=design(d,pred,base,method)
    return X,d[list(regions)].to_numpy(float)

def holm(p):
    p=np.asarray(p,dtype=float);idx=np.argsort(p)
    ans=np.ones(len(p))
    ans[idx]=np.minimum(1,np.maximum.accumulate((len(p)-np.arange(len(p)))*p[idx]))
    return ans
def pm_sums(v):
    x=np.array([0.])
    for z in v:x=np.r_[x-z,x+z]
    return x
def exact(v):
    x=v[v!=0.]
    target=abs(x.sum())-max(1.e-13,1e-11*abs(x).sum())
    if not len(x)or target<=0.:return 1.
    a,b=map(pm_sums,np.array_split(x,2));b.sort()
    c=np.searchsorted(b,-target-a,'right').sum()+(len(b)-np.searchsorted(b,target-a,'left')).sum()
    return float(c)/(len(a)*len(b))
def sign_many(X,seed=521023):
    n,k=X.shape
    if n<=32:return np.array([exact(v)for v in X.T])
    rng=np.random.default_rng(seed)
    hit=np.zeros(k,dtype=int);target=abs(X.sum(0))-np.abs(X).sum(0)*1.e-11
    for i in range(0,99999,2000):
        s=rng.integers(0,2,(min(2000,99999-i),n),dtype=np.int8).astype(float)*2.-1.
        hit+=(abs(s@X)>=target).sum(0)
    return (hit+1)/100000.
def contrast(X,seed=521023):
    n,k=X.shape
    need(np.isfinite(X).all()and n>=2,'Muestra incompleta')
    p=sign_many(X,seed)
    rng=np.random.default_rng(seed+10)
    wt=rng.multinomial(n,np.full(n,1./n),size=19999)
    lo,hi=np.quantile(wt@X/n,[.025,.975],axis=0)
    leave=(X.sum(0)-X)/(n-1)
    return [dict(personas=n,media=v.mean(),li=lo[i],ls=hi[i],mediana=np.median(v),positiva=(v>0).sum(),
          negativa=(v<0).sum(),sin_una_min=leave[:,i].min(),sin_una_max=leave[:,i].max(),
          p=p[i],exacta=n<=32,ajustada=h)for i,(v,h)in enumerate(zip(X.T,holm(p)))]
def families(v,keys):
    f=np.concatenate([v[:,i,:3]for i in range(2)],axis=1)
    names=[(p,k)for p in PRED for k in PRIMARY]
    extra=np.concatenate([v[:,i,3:]for i in range(2)],axis=1)
    labels=[(p,k)for p in PRED for k in MORE]
    contrasts=np.column_stack([v[:,0,0]-v[:,0,1],v[:,0,0]-v[:,1,0],v[:,1,2]-v[:,0,2]])
    why=[('SST','centro_menos_flancos'),('SST_menos_VGF','centro'),('VGF_menos_SST','VGF')]
    rows=[]
    for group,nn,mat in [('primaria',names,f),('adicional',labels,extra),('contrastes',why,contrasts)]:
        rows.extend(dict(**keys,familia=group,predictor=p,intervalo=g,**o)for (p,g),o in zip(nn,contrast(mat)))
    return rows
def pooled(d,X,Y):
    # Efectos fijos por estrato. CR1 con grados por todos los parámetros de estrato.
    u,ng=demean(np.column_stack([X,Y]),d.grupo.to_numpy())
    p=X.shape[1];x=u[:,:p];y=u[:,p:]
    coef,_,rank,_=np.linalg.lstsq(x,y,rcond=1e-10)
    need(rank==p,'Soporte agrupado')
    inv=np.linalg.inv(x.T@x)[:2]
    error=y-x@coef
    z=d.person.to_numpy()
    scores=[]
    sel=[]
    for person in np.unique(z):
        k=z==person
        if np.max(abs(x[k,:2]))<=1.e-10:continue
        scores.append((x[k]@inv.T).T@error[k])
        sel.extend(np.where(k)[0])
    # En el análisis agrupado se pasan solo estratos en los que varía uno o ambos marcadores.
    count=len(scores);n=len(d)
    need(count==d.person.nunique()and len(sel)==n,'Grupos con variación')
    factor=count/(count-1)*(n-1)/(n-p-ng)
    se=np.sqrt((np.square(scores).sum(0))*factor)
    q=stats.t.ppf(.975,count-1)
    b=coef[:2,:]*100.;s=se*100.
    prob=2*stats.t.sf(abs(b/s),count-1)
    adj=holm(prob[:,:3].ravel()).reshape(2,3)
    return [dict(personas=count,nucleos=n,estratos=ng,predictor=name,intervalo=outcome,
            media=b[i,j],li=b[i,j]-q*s[i,j],ls=b[i,j]+q*s[i,j],se=s[i,j],p=prob[i,j],ajustada=adj[i,j])
            for i,name in enumerate(PRED)for j,outcome in enumerate(PRIMARY)]
def subsets(m):
    yield 'todos',np.ones(len(m),bool)
    for k in [H,L]:yield k,m.estrato.eq(k).to_numpy()
def overview(a):
    rows=[]
    for k,l in subsets(a):
        u=a[l]
        for name,d in [('todas',u),*u.groupby('zona',observed=True)]:
            if d.empty:continue
            for b,x in [('todos',d),*d.groupby('brazo')]:
                rows.append(dict(estrato=k,zona=name,grupo=b,personas=x.person.nunique(),nucleos=len(x),subtipos=x['sub'].nunique(),
                     tecnologia='10xMulti',previos=x.previo.sum(),fallo=(~x.valid).sum(),con_SST=x.S.sum(),con_VGF=x.V.sum(),
                     umi_mediana=x.u.median(),genes_mediana=x.genes.median(),picos_mediana=x.picos.median(),fragmentos_mediana=x.f.median(),
                     **{c:int(x[c].sum())for c in OUT}))
    return rows
def controls(d):
    yield 'base',d
    yield 'sin_previos',d[~d.previo]
    yield 'sin_fallos',d[d.valid]
    for g in ZONES:
        yield 'sin_'+g,d[d.zona.ne(g)]
        yield 'solo_'+g,d[d.zona.eq(g)]
def test():
    z=np.array([[1.,-3.,2.,.5],[1.,0.,0.,0.],[2.,-3.,0.,1.],[0.]*4])
    for v in z:
        np.testing.assert_equal(exact(v),np.mean([abs(v@w)>=abs(v.sum())-1.e-10 for w in itertools.product([-1,1],repeat=4)]))
    rng=np.random.default_rng(413)
    G=np.repeat(np.arange(20),5)
    X=rng.normal(size=(100,6));X[:,:2]=(X[:,:2]>0.)
    Y=rng.normal(size=(100,3))
    b,_,_=assess(G,X,Y)
    ref=np.linalg.lstsq(np.c_[X,np.eye(20)[G]],Y,rcond=1.e-10)[0][:2]*100.
    np.testing.assert_allclose(b,ref,atol=1.e-10)
    print('Prueba exacta y efectos fijos verificados',flush=True)
def main(folder,out):
    test()
    a,regions=read_join(folder)
    need(list(a.assay.astype(str).unique())==['10xMulti'],'Tecnología única')
    emit(out,'nucleos_zonas',regions)
    emit(out,'nucleos',overview(a))
    stats0=[];sizes=[];pool=[];keep=[]
    for scope,d in controls(a):
        modes=('lineal','cuadrado','sin','sin_genes','regional')if scope=='base'else ('lineal',)
        for method in modes:
            X,Y=outputset(d,method)
            v,m,tm=by_person(d,X,Y)
            for k,sub in subsets(tm):
                for reason,t in tm[sub].groupby('razon',observed=True):
                    sizes.append(dict(conjunto=scope,metodo=method,estrato=k,razon=reason,personas=len(t),nucleos=t.n.sum(),
                                    mediana=t.n.median(),minimo=t.n.min(),maximo=t.n.max()))
            for k,mask in subsets(m):
                n=int(mask.sum())
                if n<3:continue
                info=dict(conjunto=scope,metodo=method,estrato=k,nucleos=m.n.to_numpy()[mask].sum())
                if scope=='base'and method=='lineal':
                    stats0+=families(v[mask],info)
                else:
                    if k!='todos'and scope.startswith('solo_'):continue
                    f=v[mask,:,:3].reshape(n,-1)
                    for (g,r),j in zip(itertools.product(PRED,PRIMARY),contrast(f)):
                        keep.append(dict(**info,predictor=g,intervalo=r,**j))
            if scope=='base':
                eligible=(d.groupby('grupo')[['S','V']].transform('nunique')>1).any(axis=1)
                for k,sub in subsets(d):
                    use=eligible.to_numpy()&sub
                    if use.sum()<20:continue
                    for row in pooled(d[use],X[use],Y[use,:3]):
                        pool.append(dict(metodo=method,estrato=k,**row))
        print('Ajustado',scope,len(d),flush=True)
    emit(out,'soporte',sizes)
    emit(out,'principal',stats0)
    emit(out,'sensibilidad',keep)
    emit(out,'agrupado',pool)
    p=pd.DataFrame(stats0)
    print(p[p.estrato.eq('todos')&p.familia.ne('adicional')][['predictor','intervalo','personas','media','li','ls','positiva','p','ajustada']].to_string(index=False),flush=True)
if __name__=='__main__':main(*map(Path,sys.argv[1:3]))
