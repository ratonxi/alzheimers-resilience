"""Triangulación exploratoria de cortes transversales con trayectoria longitudinal.
No se infiere intervención, mediación, efecto alélico ni independencia de los estudios.
"""
from r84_gen_cruce import *
from r84_pfc_edad import regress
from scipy import stats
import itertools
T=Path('tejido88')
SET={'IN1':'Lamp5-Lhx6','IN2':'Lamp5','IN3':'Pax6','IN4':'Pvalb','IN5':'Sncg','IN6':'Sst','IN7':'Vip'}
GROUPS=list(SET.values())+['L23-IT','Chandelier','Sst-Chodl','Astrocyte','Immune','Oligodendrocyte','OPC','Endothelial']
ADJ='edad mujer estudios adnc braak cerad tau_MTG ab_MTG rin UMI'.split()
TARGET=['FMNL3','CEP170']
def corrected(p,how='holm'):
    v=np.asarray(p,float)
    v=np.where(np.isfinite(v),v,1.)
    return holm(v)if how=='holm'else stats.false_discovery_control(v,method=how)
def gwas_joint():
    paper=tabla(G/'genetica_coeficientes_publicados.tsv')
    paper['chr37']=paper.CHR.astype(int);paper['b37']=paper.BP.astype(int)
    paper['GWAS']=paper.tabla.map(dict(zip(TAB,GW)))
    assert paper.GWAS.notna().all()
    labels=tabla(G/'genes_grch37.tsv').set_index('ENSG')
    d0=[]
    for kind in ['cis','estratos']:
        z,stats0=load_file(kind)
        d=join(z)
        c=d[d.recuperado].merge(paper,on=['chr37','b37'],how='inner')
        c['mismo_codigo']=c.variant_id.eq(c.SNP)
        expected=np.select([c.GWAS.eq(k) for k in GW],[c[k] for k in GW],default=np.nan)
        np.testing.assert_allclose(expected,c.meta_P,rtol=.005)
        c['gen']=c.ENSG.map(labels.gen)
        c['nombre_clase']=c.clase.map(SET)
        c['p_ajuste_barrido']=np.minimum(1,c.meta_P*len(d)*4)
        c['p_ajuste_estricto']=np.minimum(1,c.meta_P*4*d.loc[d.q05&d.recuperado,['chr37','b37']].drop_duplicates().shape[0])
        d0.append(c)
    z=pd.concat(d0,ignore_index=True).sort_values(['origen','tabla','SNP','serie','ENSG'])
    q=z[z.mismo_codigo&z.q05]
    assert set(TARGET).issubset(set(q.gen))
    emit(OUT,'tejido_coincidencias',z)
    print('Coincidencias',len(z),len(q),q.SNP.nunique(),q.gen.nunique(),q.gen.isna().sum(),flush=True)
    by=[]
    for s,k in z.groupby(['origen','tabla']):
        yes=k[k.mismo_codigo&k.q05]
        by.append(dict(origen=s[0],tabla=s[1],filas=len(k),coinciden=k.mismo_codigo.sum(),q05=len(yes),
                 variantes=yes.SNP.nunique(),genes_cis=yes.ENSG.nunique(),con_nombre=yes.gen.nunique(),subtipos=yes.serie.isin(SET).sum()))
    emit(OUT,'tejido_resumen_gwas',by)
    return list(dict.fromkeys(TARGET+sorted(q.gen.dropna().unique())+GENES))
def rank(t):return stats.rankdata(t,axis=0)
def obs(group,clean=False):
    m=tabla(T/(group+'.tsv'));m['rowidx']=np.arange(len(m))
    ph=tabla(T/'rasgos.tsv')
    sc=tabla('d84/local/sec_memoria.tsv')
    assert len(ph)==len(sc)==84
    np.testing.assert_allclose(ph.pmi,sc.pmi,atol=2.e-8,equal_nan=True)
    ph['inferior']=sc.inferior
    t=m.merge(ph,left_on='indice',right_index=True,validate='one_to_one')
    with np.load(T/(group+'.npz'),allow_pickle=False)as z:
        a=z['X'].astype('int64')
        np.testing.assert_array_equal(a.sum(axis=1),m.UMI)
        if clean:
            a=a-z['excluir'].astype('int64')
            t['nuc']=t.nuc_ok
            t['UMI']=a.sum(axis=1)[t.rowidx]
        assert a.min()>=0 and len(m)==len(t)
    return t,a
def design(h):
    x=rank(np.array(h,float))
    x=x-x.mean(0)
    x=x[:,np.std(x,axis=0)>1.e-10]
    x=x/np.std(x,axis=0)
    x=np.column_stack([np.ones(len(h)),x])
    u,s,_=np.linalg.svd(x,full_matrices=False)
    base=u[:,s>s[0]*1.e-10]
    return np.eye(len(x))-base@base.T,base.shape[1],np.sum(base**2,axis=1)
def robust(x,y,cov,test=False):
    # Para todos los genes, pendiente del rango cognitivo sobre el rango de CPM.
    n=len(x);h,k,adjhat=design(cov)
    df=n-k-1
    assert df>=10
    xx=h@rank(x);yy=h@rank(y)
    ss=np.sum(xx**2,axis=0)
    keep=ss>1.e-8
    ss[~keep]=np.nan
    cov0=xx.T@yy
    b=cov0/ss
    r=cov0/np.sqrt(ss*(yy@yy))
    err=yy[:,None]-xx*b
    hat=adjhat[:,None]+xx**2/ss
    valid=np.max(hat,axis=0)<1.-1.e-10
    den=np.where(valid,ss*(1.-hat),np.nan)
    loo=xx*err/den
    se=np.linalg.norm(loo,axis=0)
    p=2*stats.t.sf(np.divide(np.abs(b),se,out=np.full_like(se,np.nan),where=se>1.e-12),df)
    u=stats.t.ppf(.975,df)*se
    pc=2*stats.t.sf(np.abs(r)*np.sqrt(df/np.clip(1.-r*r,1.e-15,None)),df)
    if test:
        for i in np.flatnonzero(valid)[::max(1,x.shape[1]//14)][:14]:
            z=regress(rank(x[:,i]),rank(y),rank(cov))
            if z is None:continue
            np.testing.assert_allclose([r[i],p[i],pc[i],b[i],np.max(hat[:,i])],
                       [z['parcial'][0],z['p'][0],z['p_clasica'][0],z['beta'][0],z['max_hat']],atol=1.e-8)
    return pd.DataFrame(dict(n=n,gl=df,r=r,p=p,p_clasica=pc,b=b,hc3=se,li=b-u,ls=b+u,b_min=b-loo.max(axis=0),b_max=b-loo.min(axis=0),palanca=hat.max(axis=0)))
def genes():
    g=pd.read_csv(T/'genes.tsv',sep='\t',keep_default_na=False).rename(columns={'simbolo':'gen'})
    assert g.gen.is_unique and g.Ensembl.is_unique and np.array_equal(g.columna_0,np.arange(len(g)))
    return g
def set_support(t,mode):
    target='memoria'if mode=='memoria'else'casi'
    co=ADJ+(['inferior']if mode=='inferior'else[])
    sel=t.act.eq(1)&t.nuc.ge(20)
    if mode!='act_todo':sel&=t.adnc.ge(2)
    return t.loc[sel].dropna(subset=[target]+co).sort_values('indice'),target,co
def gene_level(a,t):
    y=a[t.rowidx].astype(float)
    assert np.array_equal(t.UMI,y.sum(1)) and min(t.UMI)>0
    z=1.e6*y/y.sum(axis=1,keepdims=True)
    ok=((y>=10).sum(0)*2>=len(y))&((z>=.5).sum(0)*2>=len(y))
    return z,ok,(y>=10).sum(0)
def comparison(group,targets):
    g=genes();narm=[];allsets=[];main=None
    indices=g.gen.isin(targets).to_numpy()
    for clean in [False,True]:
        t0,a=obs(group,clean)
        for mode in (['sin_fallos']if clean else ['principal','act_todo','memoria','inferior']):
            t,key,co=set_support(t0,mode)
            if not len(t):continue
            raw,good,det=gene_level(a,t)
            _,k,adjhat=design(t[co])
            narm.append(dict(clase=group,serie=mode,n=len(t),nucleos=t.nuc.sum(),gl=len(t)-k-1,validos=good.sum(),genes=len(g),palanca_max=adjhat.max()))
            use=(indices|good)if mode=='principal'else indices
            u=g[use].copy().reset_index(drop=True)
            u['clase']=group;u['serie']=mode;u['cumple']=good[use];u['con10']=det[use]
            u['mediana_CPM']=np.median(raw[:,use],axis=0)
            if len(t)-k-1>=10 and np.any(u.cumple):
                valid=use&good
                f=robust(raw[:,valid],t[key].to_numpy(float),t[co],test=True)
                f['gen']=g.gen[valid].to_numpy()
                u=u.merge(f,on='gen',how='left',validate='one_to_one')
                if mode=='principal':
                    f0=u[u.cumple].copy()
                    f0['holm_clase']=corrected(f0.p);f0['bh_clase']=corrected(f0.p,'bh')
                    main=f0
                    if group=='L23-IT':
                        prev=tabla(T/'control.tsv')
                        v=prev.merge(f0,on='Ensembl',validate='one_to_one')
                        assert len(v)==len(prev)==len(f0)
                        np.testing.assert_allclose(v.r_x,v.r_y,atol=5.e-9)
                        np.testing.assert_allclose(v.p_x,v.p_clasica,atol=5.e-9)
                        print('Recuperado control L23-IT',len(v),flush=True)
            allsets.append(u[u.gen.isin(targets)])
    return main,pd.concat(allsets,ignore_index=True),narm
def seattle(targets):
    full=[];meta=[];n=[]
    for group in GROUPS:
        main,u,s=comparison(group,targets)
        print(group,0 if main is None else len(main),flush=True)
        if main is not None:full.append(main)
        meta.append(u);n.extend(s)
    full=pd.concat(full,ignore_index=True)
    full['holm_todas']=corrected(full.p)
    full['bh_todas']=corrected(full.p,'bh')
    emit(OUT,'tejido_soporte',n)
    z=pd.concat(meta,ignore_index=True)
    q=z.merge(full[['clase','gen','serie','holm_clase','bh_clase','holm_todas','bh_todas']],how='left',on=['clase','gen','serie'],validate='one_to_one')
    for nm,sel in [('panel',q.gen.isin(GENES)),('ampliacion',~q.gen.isin(GENES)),('dos',q.gen.isin(TARGET))]:
        size=39 if nm=='panel'else(2 if nm=='dos'else len(set(targets)-set(GENES)))
        q.loc[sel,'holm_'+nm]=holm(q.loc[sel,'p'].fillna(1.),m=len(GROUPS)*5*size)
        q.loc[q.p.isna(),'holm_'+nm]=np.nan
    emit(OUT,'tejido_serie',q.sort_values(['clase','serie','gen']))
    emit(OUT,'tejido_resumen_seattle',full.groupby('clase').agg(n=('n','min'),genes=('gen','size'),p_min=('p','min'),holm_clase=('holm_clase','min'),holm_todas=('holm_todas','min'),bh_todas=('bh_todas','min')).reset_index())
    emit(OUT,'tejido_ausentes',[dict(gen=g,medido=g in set(q.gen))for g in targets])
    return full
def classid(n):
    if 'PVALB'in n and 'Chandelier'not in n:return 'Pvalb'
    if 'PVALB'in n:return 'Chandelier'
    if ' SST 'in n:return 'Sst'
    if ' VIP 'in n:return 'Vip'
    if ' LAMP5 'in n:return 'Lamp5'
    if ' PAX6 'in n:return 'Pax6'
    if 'L2-3 CBLN2'in n:return 'L23-IT'
    if n=='Ast':return 'Astrocyte'
    if n=='Oli':return 'Oligodendrocyte'
    if n=='End':return 'Endothelial'
    if n=='OPC':return 'OPC'
    if n=='Mic':return 'Microglia'
    return 'otros'
def read_chicago():
    p=T/'chicago'
    tab=tabla(p/'origen.tsv')
    assert len(tab)==56 and tab.sha256.is_unique
    for row in tab.itertuples():
        f=p/row.fichero
        assert hash0(f,'sha256')==row.sha256 and f.stat().st_size==row.bytes
        d=pd.read_csv(f,keep_default_na=False,na_values=['','NA','NaN'],usecols=lambda k:not k.startswith('Unnamed:'))
        assert d.gene.is_unique and d.cluster_id.nunique()==1
        assert set(d.coef)=={'cogng_random_slope'}
        assert d.p_val.dropna().between(0,1).all()
        d=d.rename(columns={'gene':'gen','p_adj.loc':'q_local','p_adj.glb':'q_global'})
        d['clase']=classid(d.cluster_id.iat[0])
        d['apto']=d.p_val.notna()&d.logFC.notna()&d.logCPM.ge(1.)
        d['ruta']=row.coleccion
        d['hash']=row.sha256
        yield d
def upper(p,s):
    return np.where(s>0,.5*p,1.-.5*p)
def chicago(targets):
    rows=[];pv=[];cnt=[]
    for d in read_chicago():
        rows.append(d[d.gen.isin(targets)])
        cnt.append(dict(archivo=d['hash'].iat[0],subtipo=d.cluster_id.iat[0],clase=d.clase.iat[0],ruta=d.ruta.iat[0],genes=len(d),aptos=d.apto.sum()))
        if d.clase.iat[0]=='Pvalb':pv.append(d)
    m=pd.concat(rows,ignore_index=True)
    assert len(pv)==3 and len(set(t.cluster_id.iat[0]for t in pv))==3
    for nm,sel in [('panel',m.gen.isin(GENES)),('ampliacion',~m.gen.isin(GENES)),('dos',m.gen.isin(TARGET))]:
        size=39 if nm=='panel'else(2 if nm=='dos'else len(set(targets)-set(GENES)))
        m.loc[sel,'holm_'+nm]=holm(m.loc[sel,'p_val'].where(m.loc[sel,'apto'],1.),m=56*size)
        m.loc[~m.apto,'holm_'+nm]=np.nan
    emit(OUT,'tejido_chicago_censo',cnt)
    emit(OUT,'tejido_chicago',m.sort_values(['clase','cluster_id','gen']))
    v=pd.concat(pv,ignore_index=True)
    ps=v.pivot(index='gen',columns='cluster_id',values='p_val')
    beta=v.pivot(index='gen',columns='cluster_id',values='logFC')
    ok=v.pivot(index='gen',columns='cluster_id',values='apto').eq(True)
    u=ok.to_numpy();p=ps.to_numpy(float);b=beta.to_numpy(float)
    up=np.where(u,upper(p,b),1.);dn=np.where(u,upper(p,-b),1.)
    # Prueba de al menos dos de tres, sin exigir independencia de las tres mediciones.
    pos=np.minimum(1.,2.*np.sort(up,axis=1)[:,1]);neg=np.minimum(1.,2.*np.sort(dn,axis=1)[:,1])
    q=pd.DataFrame(dict(gen=ps.index,n_ch=u.sum(1),pos_ch=pos,neg_ch=neg,p_ch=np.minimum(1.,2.*np.minimum(pos,neg)),
         pos_efectos=((b>0)&u).sum(1),neg_efectos=((b<0)&u).sum(1)))
    q['holm_ch']=corrected(q.p_ch)
    return q
def compare(base,cr,targets):
    p=base[base.clase.eq('Pvalb')].copy()
    a=p.merge(cr,on='gen',how='left',validate='one_to_one')
    for k in ['pos_ch','neg_ch','p_ch']:a[k]=a[k].fillna(1.)
    a['n_ch']=a.n_ch.fillna(0).astype(int)
    valid=a.n_ch.ge(2)&a.p.notna()
    for label,q in [('robusta',a.p),('clasica',a.p_clasica)]:
        pos=np.maximum(upper(q,a.r),a.pos_ch)
        neg=np.maximum(upper(q,-a.r),a.neg_ch)
        pj='p_'+label+'_conjunta'
        a[pj]=np.minimum(1.,2.*np.minimum(pos,neg))
        a.loc[~valid,pj]=1.
        a['holm_'+label]=corrected(a[pj]);a['bh_'+label]=corrected(a[pj],'bh')
        a.loc[valid,'holm_comunes_'+label]=corrected(a.loc[valid,pj])
    a['concordante_2']=((a.r>0)&(a.pos_efectos>=2))|((a.r<0)&(a.neg_efectos>=2))
    a['en_objetivos']=a.gen.isin(targets)
    a=a.sort_values(['p_robusta_conjunta','p_clasica_conjunta','gen'])
    c=pd.DataFrame(dict(gen=targets)).merge(cr,on='gen',how='left',validate='one_to_one')
    c=c.merge(a[['gen','n','r','p','p_clasica','p_robusta_conjunta','holm_robusta','p_clasica_conjunta','b_min','b_max']],how='left',on='gen',validate='one_to_one')
    for nm,sel in [('panel',c.gen.isin(GENES)),('ampliacion',~c.gen.isin(GENES)),('dos',c.gen.isin(TARGET))]:
        c.loc[sel,'holm_'+nm]=corrected(c.loc[sel,'p_robusta_conjunta'])
        c.loc[c.p_robusta_conjunta.isna(),'holm_'+nm]=np.nan
    prot=tabla(T/'proteinas.tsv')
    assert prot.gen.is_unique
    cp=c.merge(prot,on='gen',how='left',validate='one_to_one')
    emit(OUT,'tejido_objetivos',cp)
    emit(OUT,'tejido_pvalb',a)
    emit(OUT,'tejido_cotejo',[dict(n_seattle=len(a),n_chicago=len(cr),entre_ambos=valid.sum(),mismo_sentido=a.concordante_2.sum(),p_min=a.p_robusta_conjunta.min(),
         holm_min=a.holm_robusta.min(),bh_min=a.bh_robusta.min(),p_min_clasica=a.p_clasica_conjunta.min())])
def main():
    targets=gwas_joint()
    base=seattle(targets);cr=chicago(targets)
    compare(base,cr,targets)
if __name__=='__main__':main()
