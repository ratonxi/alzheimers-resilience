"""Una lectura por persona. Las diferencias principales se contrastan con todas las permutaciones permitidas."""
from pathlib import Path
import math,sys,hashlib,itertools
import pandas as pd,numpy as np
from scipy import stats
from plataforma75.vcell.multioma import STRATA,demand,holm,exported
H,L=STRATA
def read(folder,name):
    return pd.read_csv(folder/f'r75_{name}.tsv',sep='\t')
def sign_p(x):
    v=np.asarray(x,float);demand(v.ndim==1 and np.isfinite(v).all() and len(v)<=20,'Vectores de signos')
    nz=v[v!=0.];eps=1.e-11*max(abs(v).sum(),1.e-6);target=abs(v.sum())-eps
    def sums(r):
        a=np.zeros(1)
        for t in r:a=np.r_[a+t,a-t]
        return a
    a,b=map(sums,np.array_split(nz,2))
    t=np.abs(a[:,None]+b[None,:])
    return np.count_nonzero(t>=target)/t.size
def perm_p(x,y):
    # Meet-in-the-middle exact unpaired comparison of two means.
    v=np.r_[x,y];n=len(v);m=len(y);r=n-m
    needfinite=np.isfinite(v).all()
    demand(needfinite and 0<m<n<=27,'Vector de grupos')
    target=abs(np.mean(x)-np.mean(y))-1.e-11
    a,b=np.array_split(v,2)
    hit=total=0
    for i in range(0,m+1):
        if i>len(a)or m-i>len(b):continue
        p=np.fromiter(map(sum,itertools.combinations(a,i)),float)
        q=np.fromiter(map(sum,itertools.combinations(b,m-i)),float)
        s=p[:,None]+q[None,:];diff=(v.sum()-s)/r-s/m
        hit+=np.count_nonzero(np.abs(diff)>=target);total+=diff.size
    demand(total==math.comb(n,m),'Permutaciones')
    return hit/total
def tests():
    for a,b in [([1.,0.,-.5,.2],[0.,.1]),([0.,0.,0.],[0.]),([11.,10.],[-7.,-9.,-3.])]:
        v=np.r_[a,b]
        t=[np.dot(q,v) for q in itertools.product([-1,1],repeat=len(v))]
        demand(sign_p(v)==np.mean(np.abs(t)>=abs(v.sum())-1.e-10),'Comprobación de signos')
        grp=[np.array(s) for s in itertools.combinations(range(len(v)),len(b))]
        t=[v[i].mean()-np.delete(v,i).mean()for i in grp]
        demand(perm_p(a,b)==np.mean(np.abs(t)>=abs(np.mean(a)-np.mean(b))-1.e-10),'Grupo alternativo')
def load(root):
    zones=list(read(root.parent/'mapas','atac_catalogo').zona)
    views=[pd.read_parquet(root/f'privado_{z}.parquet')for z in zones]
    diag=pd.concat([read(root,'atac_validar_'+z)for z in zones],ignore_index=True)
    ref=read(root,'atac_region_MTG')
    for z in zones:pd.testing.assert_frame_equal(ref,read(root,'atac_region_'+z))
    coord=ref.merge(read(root,'atac_picos_sst'),on=['gen','tx','tss'],how='outer',suffixes=('_r','_s'),validate='1:1')
    cols=['gen','tx','tss','pico_r','longitud_r','pico_s','longitud_s']
    coord=coord.assign(anidado_r_en_s=coord.a_r.ge(coord.a_s)&coord.b_r.le(coord.b_s),
                 anidado_s_en_r=coord.a_s.ge(coord.a_r)&coord.b_s.le(coord.b_r))
    x=pd.concat(views,ignore_index=True)
    demand(len(x)==498 and x.valido.sum()==diag.validos.sum(),'Núcleos')
    keep=x.groupby(['estrato','pair']).valido.transform('all')
    z=x[keep].copy()
    demand(z.usado.all() and z.usado_r2.all(),'Estado')
    demand(z.f.ge(5000).all()and z.genes.ge(1500).all()and z.u.between(4000,35000).all(),'Profundidad')
    demand(z.picos.eq(z.picos_r2).all(),'Metadatos incompatibles')
    z['failtotal']=z[['fail','fail_r2','rnafail']].any(axis=1)
    z['pairpass']=~z.groupby(['estrato','pair']).failtotal.transform('any')
    z['completa']=True
    for g in ('SST','VGF'):
        a,b=z['r_'+g],z['s_'+g];demand(a.notna().all()and b.notna().all(),'Señal ausente')
        for k,r in [('r',a),('s',b)]:
            z[f'{k}_{g}_presencia']=r.gt(0).astype(float)
            z[f'{k}_{g}_10k']=r*10000./z.f
        if g=='SST':
            z['amplia_exclusiva']=(a.eq(0)&b.gt(0)).astype(float)
            z['solo_pequena']=(b.eq(0)&a.gt(0)).astype(float)
    z['log_umi']=np.log10(z.u)
    z['log_frag']=np.log10(z.f)
    z['log_genes']=np.log10(z.genes)
    return z,diag,coord
def combine(x,k):
    keys=['estrato','person','grupo']
    g=x.groupby(keys,observed=True)
    if k=='fraccion':
        y=g.r_SST.sum()/g.s_SST.sum().replace(0,np.nan)
    else:y=g[k].mean()
    return y.unstack('grupo')[['ambos','cero']].dropna()
def analyze(x,k,seed):
    dd=combine(x,k);rng=np.random.default_rng(seed);v=[];u=[];t=[]
    for group in (H,L):
        q=dd.loc[group]
        d=q.cero-q.ambos;n=len(q)
        demand(2<=n<=20 and d.notna().all(),'Soporte')
        rep=d.to_numpy()[rng.integers(n,size=(19999,n))].mean(axis=1)
        lo,hi=np.quantile(rep,[.025,.975])
        w=x[x.estrato.eq(group)&x.person.isin(q.index)]
        p=int(w.grupo.eq('cero').sum());demand(len(w)==p*2,'Par incompleto')
        obs=[w.loc[w.grupo==g,k].sum() if 'presencia'in k or k in ('amplia_exclusiva','solo_pequena') else np.nan for g in ['ambos','cero']]
        loo=(d.sum()-d)/(n-1)
        t.append(dict(medida=k,contraste=group,n=n,pares=p,positivos_ambos=obs[0],positivos_cero=obs[1],
              ambos=q.ambos.mean(),cero=q.cero.mean(),delta=d.mean(),li=lo,ls=hi,
              p=sign_p(d),permutaciones=2**n,baja=int(d.lt(-1.e-10).sum()),igual=int(d.abs().le(1.e-10).sum()),
              sube=int(d.gt(1.e-10).sum()),min_sin_persona=loo.min(),max_sin_persona=loo.max()))
        v.append(d.to_numpy());u.append(rep)
    a,b=v
    lo,hi=np.quantile(u[0]-u[1],[.025,.975])
    loo=np.r_[(a.sum()-a)/(len(a)-1)-b.mean(),a.mean()-(b.sum()-b)/(len(b)-1)]
    t.append(dict(medida=k,contraste='mayor_menos_menor',n=len(a)+len(b),pares=t[0]['pares']+t[1]['pares'],
                 delta=a.mean()-b.mean(),li=lo,ls=hi,p=perm_p(a,b),permutaciones=math.comb(len(a)+len(b),len(b)),
                 min_sin_persona=loo.min(),max_sin_persona=loo.max()))
    return t
def zones_all(x,keys):
    sources=[]
    for z in sorted(x.zona.unique()):
        for who,zz in [('solo',x[x.zona.eq(z)]),('sin',x[x.zona.ne(z)])]:
            for k in keys:
                dd=combine(zz,k)
                for g,q in dd.groupby(level=0):
                    d=q.cero-q.ambos
                    sources.append(dict(medida=k,modo=who,zona=z,contraste=g,n=len(q),pares=int((zz.estrato.eq(g)&zz.grupo.eq('cero')&zz.person.isin(q.index.get_level_values('person'))).sum()),
                            ambos=q.ambos.mean(),cero=q.cero.mean(),delta=d.mean(),p_nominal=sign_p(d)if len(q)>=2 else np.nan))
    return pd.DataFrame(sources)
def run(root,out):
    tests()
    out.mkdir(exist_ok=True,parents=True)
    z,diag,coord=load(root)
    exported(diag,out,'sst_enlaces')
    rows=[];extra=[];fr=False
    for v in coord.itertuples():
        g=v.gen
        if 'r_'+g not in z or 's_'+g not in z:continue
        a=z['r_'+g];b=z['s_'+g]
        if a.isna().all()or b.isna().all():continue
        valid=a.notna()&b.notna()
        demand(a[valid].mod(1).eq(0).all() and b[valid].mod(1).eq(0).all(),'ATAC requiere cuentas')
        p=np.where(a[valid].gt(0),b[valid]>0,True).all()
        w=np.where(b[valid].gt(0),a[valid]>0,True).all()
        rows.append(dict(gen=g,n=int(valid.sum()),l_r=v.longitud_r,l_s=v.longitud_s,anidado_r_en_s=v.anidado_r_en_s,anidado_s_en_r=v.anidado_s_en_r,
                         sum_r=a.sum(),sum_s=b.sum(),positivos_r=a.gt(0).sum(),positivos_s=b.gt(0).sum(),
                         solo_r=(a.gt(0)&b.eq(0)).sum(),solo_s=(b.gt(0)&a.eq(0)).sum(),r_mayor_s=a.gt(b).sum(),s_mayor_r=b.gt(a).sum(),
                         r_implica_s=p,s_implica_r=w,distinta=a.ne(b).sum()))
        if g=='SST':fr=v.anidado_r_en_s and a.le(b).all()
        if min(v.longitud_r,v.longitud_s)<=2000 and (v.anidado_r_en_s or v.anidado_s_en_r) and g!='SST' and valid.all():
            for tag,count in [('r',a),('s',b)]:
                measure=tag+'_'+g+'_presencia'
                z[measure]=count.gt(0).astype(float);extra.append(measure)
    demand(len(rows)>=2,'Picos')
    exported(coord,out,'sst_coordenadas')
    exported(pd.DataFrame(rows),out,'sst_anidamiento')
    k='r_SST_presencia'
    keys=[k,'s_SST_presencia','amplia_exclusiva','solo_pequena','s_SST_10k','r_SST_10k',
         'r_VGF_presencia','s_VGF_presencia','log_umi','log_genes','log_frag']
    if fr:keys.append('fraccion')
    t=[]
    for idx,cat in enumerate(['completa','pairpass']):
        q=z[z[cat]]
        if idx and len(q)==len(z):
            print('Mismas filas al excluir alertas',flush=True)
        for j,key in enumerate(keys+(extra if not idx else [])):
            support=combine(q,key).groupby(level=0).size().reindex([H,L],fill_value=0)
            if (support<2).any():
                print('Soporte insuficiente',key,support);continue
            for row in analyze(q,key,202612210+100*idx+j):
                status='principal' if not idx and key==k else 'panel' if key in extra else 'control'
                t.append(dict(seleccion=cat,familia=status,**row))
    f=pd.DataFrame(t)
    demand((f.familia=='principal').sum()==3,'Principal')
    f['p_holm']=f.groupby('familia').p.transform(holm)
    exported(f,out,'sst_pruebas')
    exported(zones_all(z,keys),out,'sst_zonas')
    print(f[f.familia.eq('principal')].round(5).to_string(index=False),flush=True)
if __name__=='__main__':run(Path(sys.argv[1]),Path(sys.argv[2]))
