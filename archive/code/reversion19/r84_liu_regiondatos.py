"""Censo de Chicago por persona y región. Etiquetas internas de la entrega. Solo se exportan resúmenes."""
from r84_liu_seleccion import *
from scipy.special import gammaln
from r84_liu_lectura import safe_parquet
BRAIN=['EC','HC','TH','AG','MTC','PFC']
SUBG=NAMES+['Inh','Exc']
KEY=['pid','zona','tipo']
COV=['edad','sexo','pmi','etapa']
METHODS=['total','separadas','pares']
def small(v):
    assert set(v.BrainRegion.astype(str))<=set(BRAIN)
    assert set(v.Sex.astype(str))=={'Male','Female'}
    assert set(v.Pathology.astype(str))=={'nonAD','earlyAD','lateAD'},v.Pathology.value_counts().to_dict()
    d=pd.DataFrame({'pid':v.pid.to_numpy(),'zona':v.BrainRegion.astype(str),'edad':v.age_death.astype(float),
                    'sexo':v.Sex.astype(str).eq('Female').astype(float),'pmi':v.pmi.astype(float),'etapa':v.Pathology.astype(str)})
    assert not d.isna().any().any()
    assert d.groupby('pid',observed=True)[COV].nunique().eq(1).all().all()
    return d
def rare(n,x,k=4000):
    # 1 - C(n-x,k)/C(n,k), evaluado de forma estable por cantidad de moléculas del gen.
    x=np.asarray(x);n=np.asarray(n)
    assert np.all(n>=k)and np.min(x)>=0 and np.all(x<=n)and np.all(x==x.astype(int))and np.all(n==n.astype(int))
    n=n.astype(np.int64);x=x.astype(np.int64)
    v=np.zeros(len(n),float)
    z=np.where(x>0)[0]
    if len(z):
        a,b=n[z],x[z]
        pos=(a-b>=k)
        w=np.ones(len(z),float)
        u=a[pos];h=b[pos]
        w[pos]=-np.expm1(gammaln(u-h+1)+gammaln(u-k+1)-gammaln(u-h-k+1)-gammaln(u+1))
        v[z]=w
        ids=z[::max(1,len(z)//90)]
        np.testing.assert_allclose(v[ids],stats.hypergeom.sf(0,n[ids],x[ids],k),atol=2.e-8,rtol=1.e-9)
    assert v.min()>=0 and v.max()<=1
    return v
def base(v,side,pair=False):
    a=side=='atac'
    d=small(v)
    d['lib']=v.lib
    d['tipo']=v.G_R if (not a or pair)else v.G_A
    d['cl']=v.Rcl.astype(str)if(not a or pair)else v.Acl.astype(str)
    d['sub']=v.Atipo.astype(str)if a else v.Rtipo.astype(str)
    d['multi']=True if pair else v.multi.astype(bool)
    d['par']=True if pair else v.par.astype(bool)
    if pair:
        ok=v.par_grueso
        d=d[ok].copy()
    if a:
        _,pr,_,_=layout()
        d['F']=v.F
        d['K']=v.K
        d['tss']=v.tss
        d['doble']=v.doble
        d['ext']=v.ext
        d['freq']=v.freq
        d['pico']=v[pr['VGF']].gt(0).astype(float)
        for k,p in pr.items():
            if k!='VGF':d[k]=v[p].gt(0).astype(float)
    else:
        assert isumi()
        d['U']=v.U
        d['J']=v.J
        d['mt']=v.mt
        for g in G7+G18:
            d[g]=v[g].astype(float)
            d['det'+g]=v[g].gt(0).astype(float)
            a4=d.U.ge(4000)
            d.loc[a4,'eq'+g]=rare(d.loc[a4,'U'].to_numpy(),d.loc[a4,g].to_numpy())
    return d
def categories(v,side):
    rank=[]
    for group in SUBG:
        w=v.loc[v.cl.eq(group)if group in ['Inh','Exc']else v.tipo.eq(group)]
        c=w['sub'].value_counts()
        assert c.sum()==len(w)
        n=0
        for k,ct in c.items():
            if ct/len(w)<.05 or n>=3 or n>=len(c)-1:break
            n+=1
            rank.append(dict(tipo=group,lado=side,orden=n,subtipo=k,n=ct,fraccion=ct/len(w)))
    return pd.DataFrame(rank)
def summarise(d,side,cat,how,equal):
    a=side=='atac'
    j='A'if a else'R'
    if how=='separadas':d=d[~d.multi]
    if equal:
        if not a:d=d[d.U>=4000]
        if a and how=='pares':d=d[d.apta]
    if a:
        spec=dict(F=('F','mean'),K=('K','mean'),tss=('tss','mean'),doble=('doble','mean'),ext=('ext','mean'),freq=('freq','mean'),
                  pico=('pico','mean'))
        spec.update({g:(g,'mean')for g in list(layout()[1])[1:]})
    else:
        spec=dict(U=('U','mean'),J=('J','mean'),mt=('mt','mean'),total=('U','sum'))
        for g in G7+G18:
            spec[g]=(g,'sum')
            spec['det'+g]=('det'+g,'mean')
            spec['eq'+g]=('eq'+g,'mean')
    tmp=d[d.cl.eq('Inh')].groupby(['pid','zona'],observed=True).size().rename('inhibidoras'+j)
    spec.update({'n'+j:('lib','size'),'multi'+j:('multi','mean'),'pares'+j:('par','mean'),'libs'+j:('lib','nunique')})
    for k in COV:spec[k]=(k,'first')
    rows=[]
    for group in SUBG:
        x=d.loc[d.cl.eq(group)if group in ['Inh','Exc']else d.tipo.eq(group)].copy()
        if not len(x):continue
        if group in NAMES:assert set(x.cl.astype(str))=={'Inh'}
        mix={}
        for el in cat.loc[cat.tipo.eq(group)].itertuples():
            field='mix'+j+str(el.orden)
            x[field]=x['sub'].eq(el.subtipo).astype(float)
            mix[field]=(field,'mean')
        z=x.groupby(['pid','zona'],observed=True,sort=True).agg(**spec,**mix).join(tmp).reset_index()
        z['tipo']=group
        z['procedencia']=how
        z['profundidad']=4000 if equal else 0
        if group in NAMES:
            z['prop'+j]=z['n'+j]/z['inhibidoras'+j]
            assert z['prop'+j].le(1).all()
        if not a:
            for g in G7+G18:z['log'+g]=np.log2(.5+1.e6*z[g]/z.total)
            z['coef']=np.log2((z.VGF+.5)/(z.SCG2+.5))
            z['ambos']=z.VGF.gt(0)&z.SCG2.gt(0)
            z['razon_det']=np.log2((z.detVGF*z.nR+.5)/(z.detSCG2*z.nR+.5))
            if equal:assert z[['eq'+g for g in G7+G18]].notna().all().all()
        else:
            for k in ['ext','freq']:z['neto_'+k]=z.pico-z[k]
        rows.append(z)
    out=pd.concat(rows,ignore_index=True)
    assert not out.duplicated(KEY).any()
    return out
def assemble():
    m={};cats=[];counts=[];frames=[];paired=joined()
    for side in ['rna','atac']:
        raw=dataset(side,refs=(side=='atac'))
        v=base(raw,side)
        cat=categories(v,side);cats.append(cat)
        if side=='rna':
            q=raw.sort_values('fila')
            assert np.array_equal(q.fila,np.arange(2263395))
            core=v.loc[q.index,KEY+COV+['cl','lib','multi','par','sub','U','J','mt',*G7,*G18]].reset_index(drop=True)
            safe_parquet(DB/'r90_filas.parquet',core)
        del raw
        w=base(paired,side,True)
        w['apta']=paired.U.ge(4000)
        temp=[]
        for how in METHODS:
            for equal in [False,True]:
                z=summarise(w if how=='pares'else v,side,cat,how,equal)
                temp.append(z)
                print(side,how,equal,len(z),z.pid.nunique(),flush=True)
        a=pd.concat(temp,ignore_index=True)
        safe_parquet(DB/('reg_'+side+'.parquet'),a)
        frames.append(a[['pid']+COV].drop_duplicates())
        m[side]=a
        del v,w
    finish(m,frames,cats)
def finish(m,frames,cats):
    counts=[]
    meta=pd.concat(frames,ignore_index=True)
    # La unión de las clases neuronales excluye a una persona con solo células no neuronales.
    for mod,short,field in [('rna','r','RNA.Class'),('atac','a','ATAC.Class')]:
        ids=pull('clave_'+short).pid
        labels=pull(mod,[field])[field]
        assert ids.nunique()==111 and len(ids)==len(labels)
        assert not labels[~ids.isin(m[mod].pid)].isin(['Exc','Inh']).any()
    assert meta.pid.nunique()==110 and meta.groupby('pid')[COV].nunique().eq(1).all().all()
    keys=KEY+['procedencia','profundidad']
    d=m['rna'].merge(m['atac'].drop(columns=COV),on=keys,how='outer',validate='one_to_one')
    p=d[d.procedencia.eq('pares')]
    np.testing.assert_array_equal(p.nA,p.nR)
    assert d[d.procedencia.eq('total')&d.profundidad.eq(0)].dropna(subset=['nA','nR']).pid.nunique()==108
    for (how,depth,cl,region),x in d.groupby(['procedencia','profundidad','tipo','zona'],observed=True):
        assert x.pid.is_unique
        for th in [1,30,50,100]:
            a=x.nA.ge(th);r=x.nR.ge(th);both=a&r
            rec=dict(procedencia=how,profundidad=depth,tipo=cl,zona=region,umbral=th,
              personas_arn=r.sum(),personas_atac=a.sum(),ambas=both.sum(),nucleos_arn=x.loc[r,'nR'].sum(),nucleos_atac=x.loc[a,'nA'].sum(),
              nR_juntas=x.loc[both,'nR'].sum(),nA_juntas=x.loc[both,'nA'].sum(),con_varias_R=(x.loc[both,'libsR']>1).sum(),
              con_varias_A=(x.loc[both,'libsA']>1).sum(),sin_AD=(x.loc[both,'etapa']=='nonAD').sum(),temprana=(x.loc[both,'etapa']=='earlyAD').sum(),
              tardia=(x.loc[both,'etapa']=='lateAD').sum())
            counts.append(rec)
    emit(OUT,'liu_region_censo',counts)
    emit(OUT,'liu_region_mezclas',pd.concat(cats,ignore_index=True))
    t=pd.DataFrame(counts)
    print(t[t.tipo.eq('PVALB')&t.procedencia.eq('total')&t.umbral.eq(50)][['profundidad','zona','personas_arn','personas_atac','ambas','tardia']].to_string(index=False),flush=True)
def resume():
    m={k:pull('reg_'+k)for k in ['atac','rna']}
    cats=[]
    for side in ['rna','atac']:
        flag=side=='rna'
        k='RNA'if flag else'ATAC'
        raw=clean(side,pull(side,[k+'.Class',k+'.Subclass',k+'.Subtype']))
        d=pd.DataFrame(dict(tipo=raw.G_R if flag else raw.G_A,cl=raw.Rcl if flag else raw.Acl,sub=raw.Rtipo.astype(str)if flag else raw.Atipo.astype(str)))
        cats.append(categories(d,side))
    finish(m,[t[['pid']+COV].drop_duplicates()for t in m.values()],cats)
if __name__=='__main__':
    if 'reanudar'in sys.argv:resume()
    else:assemble()
