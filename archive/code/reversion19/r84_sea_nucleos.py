"""Coincidencia condicional de ARN por núcleo. Incertidumbre por donante."""
from r84_sea_celulas import *
from r75_rph_comun import p_adjust
from scipy import stats
from itertools import product
from functools import lru_cache
METHODS={
'principal':('load','sub',10,0.),'ancho':('load','sub',5,0.),'estrecho':('load','sub',20,0.),
'desplazado':('load','sub',10,.5),'persona':('', '',0,0.),'subtipo':('','sub',0,0.),
'biblioteca':('load','',0,0.),'subtipo_biblioteca':('load','sub',0,0.),
'sin_subtipo':('load','',10,0.),'sin_biblioteca':('','sub',10,0.),
'solo_profundidad':('','',10,0.),'sin_ajuste':('','',0,0.)}
COLS0=['pid','r','assay','load','sub','u','g','failure','mt','dbl','ad','RUNX2','VGF']
def codes(df):
    return {k:pd.factorize(df[k],sort=False)[0]for k in ['pid','r','assay','load','sub']}
def coarsen(seq):
    # Codificación entera exacta. La cardinalidad intermedia se verifica antes de multiplicar.
    z=np.zeros(len(seq[0]),np.int64)
    for c in seq:
        v=np.asarray(c,dtype=np.int64)
        require(len(v)==len(z)and v.min()>=0 and (int(z.max())+1)*(int(v.max())+1)<2**63,'Desbordamiento')
        z=z*(int(v.max())+1)+v
    return pd.factorize(z,sort=False)[0]
def strata(c,pid,nx,ny,g,u,rule):
    batch,sub,m,shift=METHODS[rule]
    cols=[c['r'],c['assay']]
    if rule!='sin_ajuste':cols.append(c['pid'])
    if batch:cols.append(c[batch])
    if sub:cols.append(c[sub])
    if m:
        dep=u-nx-ny
        genes=g-(nx>0).astype(int)-(ny>0).astype(int)
        require((dep>0).all()and(genes>0).all(),'Profundidad')
        for w in [dep,genes]:cols.append(np.floor(m*np.log(w)+shift).astype(int))
    return coarsen(cols)
def counting(pid,idx,x,y):
    # x = UMI del gen de respuesta RUNX2. y = UMI del marcador VGF.
    nr=idx.max()+1
    n=np.bincount(idx,minlength=nr)
    a=np.bincount(idx[(y>0)&(x>0)],minlength=nr)
    c=np.bincount(idx[(y==0)&(x>0)],minlength=nr)
    ny=np.bincount(idx[y>0],minlength=nr)
    no=n-ny
    b=ny-a;d=no-c
    ok=(ny>0)&(no>0)
    if not ok.any():return np.empty((0,10))
    origin=np.zeros(nr,dtype=int);origin[idx]=pid
    totp=np.bincount(idx,x*(y>0),minlength=nr)
    totn=np.bincount(idx,x*(y==0),minlength=nr)
    def collect(v):return np.bincount(origin[ok],v[ok],minlength=84)
    rel=ny/np.maximum(no,1)
    count=np.stack([collect(w)for w in (ny,a,c*rel,a*d/n,b*c/n,totp,totn*rel,np.ones(nr),no,ny*((a+c>0)&(b+d>0)))],axis=1)
    require(len(count)==84,'Personas')
    return count
def odds(num,den):return num/den if den!=0 else np.nan
def mean_d(t):return (t[:,1]-t[:,2]).sum()/t[:,0].sum()
def report_counts(t):
    if t.size==0 or t[:,0].sum()==0:return dict(personas=0,positivos_utiles=0)
    z=t[t[:,0]>0];n=len(z)
    total=z.sum(0)
    m,a,b,ac,bd,u,v,bins,controls,inform=total
    j=z[:,1]-z[:,2]
    loo=(j.sum()-j)/(m-z[:,0])if n>1 else [np.nan]
    return dict(personas=n,positivos_utiles=m,con_variacion=inform,ambos_utiles=a,esperados=b,
          estratos=bins,comparadores=controls,fraccion=a/m,tasa_base=b/m,diferencia=(a-b)/m,
          media_persona=np.mean(j/z[:,0]),sin_una_min=min(loo),sin_una_max=max(loo),
          razon=odds(a,b),odds_MH=odds(ac,bd),media_umi=u/m,base_umi=v/m,dif_umi=(u-v)/m,
          personas_suben=int((j>1.e-10).sum()),personas_bajan=int((j< -1.e-10).sum()),
          apto=bool(n>=15 and m>=50))
def sign(v):
    x=v[np.abs(v)>1.e-13]
    n=len(x)
    if not n:return 1.
    thr=abs(x.sum())-max(1.e-12,np.abs(x).sum()*1.e-12)
    if n<=16:
        mask=(np.arange(1<<n)[:,None]>>np.arange(n))&1
        return float((np.abs((mask*2-1)@x)>=thr).mean())
    rng=np.random.default_rng(8484117);pos=0
    for i in range(0,99999,1600):
        s=rng.integers(0,2,size=(min(1600,99999-i),n),dtype=np.int8).astype(float)*2-1
        pos+=np.sum(abs(s@x)>=thr)
    return (pos+1)/100000.
def exact_info(t):
    z=t[t[:,0]>0]
    n=len(z)
    if n<3:return dict(p=np.nan)
    w=np.random.default_rng(844719).multinomial(n,np.full(n,1/n),size=19999)
    r=w@z
    vals=np.stack([(r[:,1]-r[:,2])/r[:,0],(r[:,5]-r[:,6])/r[:,0]],1)
    c=np.quantile(vals,[.025,.975],axis=0)
    return dict(p=sign(z[:,1]-z[:,2]),li=c[0,0],ls=c[1,0],li_umi=c[0,1],ls_umi=c[1,1],
                p_umi=sign(z[:,5]-z[:,6]))
def compare_pair(t,s):
    if not len(t)or not len(s):return dict(n=0)
    mask=(t[:,0]>0)&(s[:,0]>0)
    a,b=t[mask],s[mask];n=len(a)
    if n<3:return dict(n=n)
    def val(w):
        x=w@a;y=w@b
        return (x[...,1]-x[...,2])/x[...,0]-(y[...,1]-y[...,2])/y[...,0]
    diff=val(np.ones(n))
    loo=val(np.ones((n,n))-np.eye(n))
    jj=n*diff-(n-1)*loo
    se=jj.std(ddof=1)/np.sqrt(n)
    w=np.random.default_rng(845776).multinomial(n,np.full(n,1/n),size=19999)
    li,ls=np.quantile(val(w),[.025,.975])
    return dict(n=n,pvalb=mean_d(a),vip=mean_d(b),diferencia=diff,se=se,li=li,ls=ls,p=2*stats.t.sf(abs(jj.mean()/se),n-1)if se>0 else np.nan,
      sin_una_min=loo.min(),sin_una_max=loo.max(),positivos_pvalb=a[:,0].sum(),positivos_vip=b[:,0].sum(),apto=(n>=15 and min(a[:,0].sum(),b[:,0].sum())>=50))
def process(d,rule,chosen=None,colx='RUNX2',coly='VGF',bins=None):
    if chosen is None:chosen=codes(d)
    x=d[colx].to_numpy(dtype=np.int64);y=d[coly].to_numpy(dtype=np.int64)
    pid=d.pid.to_numpy(dtype=np.int64)
    u=d.u.to_numpy(dtype=np.int64);g=d.g.to_numpy(dtype=np.int64)
    groups=strata(chosen,pid,x,y,g,u,rule)
    if rule=='sin_ajuste':pid=np.zeros_like(pid)
    t=counting(pid,groups,x,y)
    z=report_counts(t)
    return z,t
def bulk(root,cl):
    rows=[];raw={}
    data=retrieve(root,cl,COLS0)
    for (r,assay),q in data.groupby(['r','assay'],observed=True):
        if not len(q):continue
        for label,idx in [('todos',~q.failure),('4k',~q.failure&q.u.ge(4000)),('con_fallos',pd.Series(True,index=q.index))]:
            d=q[idx]
            if not len(d):continue
            cd=codes(d)
            for rule in METHODS if label=='todos'else ['principal']:
                z,t=process(d,rule,cd)
                if label=='todos'and rule=='principal':
                    z.update(exact_info(t))
                    raw[(str(r),str(assay))]=t
                co=d.RUNX2.gt(0)&d.VGF.gt(0)
                rows.append(dict(tipo=cl,region=r,metodo=assay,seleccion=label,modelo=rule,
                    n=len(d),donantes=d.pid.nunique(),total_pos=d.VGF.gt(0).sum(),juntos=co.sum(),
                    compartidos=z['positivos_utiles']/max(1,d.VGF.gt(0).sum()),**z))
    per=pd.DataFrame(rows)
    emit(root/'res','sea_dentro_'+cl,per)
    x=per[(per.seleccion=='todos')&(per.modelo=='principal')]
    print(x[['tipo','region','metodo','n','total_pos','positivos_utiles','fraccion','tasa_base','diferencia','li','ls','p']].round(5).to_string(index=False),flush=True)
    return x,raw
def combined(root):
    items=[];by={};merged=[]
    for cl in SUB:
        x,raw=bulk(root,cl)
        wt=x.rename(columns={'personas':'n_personas'})
        merged.append(wt)
        by[cl]=raw
        for region in ('MTG','DFC'):
            r=wt.loc[wt.region.eq(region)&wt.metodo.eq('10Xv3.1')].iloc[0].to_dict()
            items.append(dict(tipo=cl,region=region,n=r['n_personas'],**{k:r[k]for k in ['diferencia','li','ls','p','apto','sin_una_min','sin_una_max']}))
    paired=[]
    for k in sorted(set(by['Pvalb'])&set(by['Vip'])):
        z=dict(tipo='Pvalb_menos_Vip',region=k[0],**compare_pair(by['Pvalb'][k],by['Vip'][k]))
        paired.append(dict(metodo=k[1],**z))
        if k[0]in ['MTG','DFC'] and k[1]=='10Xv3.1':items.append(z)
    require(len(items)==10,'Familia')
    f=pd.DataFrame(items)
    f['holm10']=p_adjust(f.p,m=10)
    emit(root/'res','sea_dentro_contrastes',f)
    emit(root/'res','sea_dentro_pares',paired)
    m=pd.concat(merged,ignore_index=True)
    m['holm_completo']=p_adjust(m.p)
    m['holm_umi']=p_adjust(m.p_umi)
    emit(root/'res','sea_dentro_extendido',m)
def testing():
    x=np.array([1,0,1,1,0,0,1,0,0,1])
    y=np.array([1,0,0,1,1,1,1,0,0,1])
    z=np.array([0,0,0,1,1,1,2,2,2,2])
    pid=np.array([0]*3+[1]*7)
    a=counting(pid,z,x,y)
    ans=report_counts(a)
    require(ans['positivos_utiles']==3 and ans['ambos_utiles']==3 and ans['esperados']==.5,'Comprobación manual')
    require(ans['comparadores']==4 and ans['personas']==2 and ans['diferencia']==2.5/3,'Cierre')
    rng=np.random.default_rng(599)
    for k in range(10):
        ids=rng.integers(0,20,500)
        u=rng.integers(0,8,500)
        z=coarsen([ids,u])
        dy=rng.poisson(.15,size=500);dx=rng.poisson(.7,size=500)
        t=counting(ids,z,dx,dy)
        a=np.zeros_like(t)
        for group in np.unique(z):
            p=dx[(z==group)&(dy>0)];q=dx[(z==group)&(dy==0)]
            if not len(p)or not len(q):continue
            a[ids[z==group][0],:3]+=np.array([len(p),(p>0).sum(),len(p)*(q>0).mean()])
        np.testing.assert_allclose(a[:,:3],t[:,:3])
if __name__=='__main__':
    root=Path(sys.argv[1])
    testing()
    if '--todos'in sys.argv:combined(root)
    else:
        for cl in sys.argv[2:]:bulk(root,cl)
