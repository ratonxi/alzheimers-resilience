"""Cambios de expresión de 1G/4G y en las dos líneas de GSE196855. Sin normalizar por los genes de interés."""
from r90_muestras import *
import numpy as np,pandas as pd
from scipy import stats
PRIM=['VGF','SCG2','RUNX2','ATP8B1','NEDD4L']
EARLY=['FOS','EGR1','JUN','BDNF','NPAS4','ARC']
def gene_set():
    pre=pd.read_csv('d84/res/r84_liu_lista.tsv',sep='\t')
    sel=pd.read_csv('d84/res/r84_liu_cobertura_arn.tsv',sep='\t')
    assert set(PRIM)<=set(pre.gen) and len(pre)==51
    return set(pre.gen),set(sel.gen)|set(EARLY)
def emit90(key,d,permanent=True):
    t=pd.DataFrame(d)
    assert not set(t.columns)&{'pid','SampleID','cell_barcode','donor','person','id','participant','subject','subject_id','barcode'}
    out=OUT90 if permanent else ROOT90/'calc'
    out.mkdir(exist_ok=True,parents=True)
    file=out/('r90_'+key+'.tsv')
    tmp=file.with_suffix('.nuevo')
    t.to_csv(tmp,index=False,sep='\t',float_format='%.13g',lineterminator='\n')
    assert 0<tmp.stat().st_size<100<<20
    if file.exists():
        assert hexdig(file)==hexdig(tmp),file
        tmp.unlink()
    else:tmp.rename(file)
    print(file.name,len(t),file.stat().st_size,flush=True)
def fdr(x):
    p=np.asarray(x,float)
    ok=np.isfinite(p)
    ans=np.full(len(p),np.nan)
    if ok.any():ans[ok]=stats.false_discovery_control(p[ok])
    return ans
def holm90(x,m):
    p=np.asarray(x,float)
    p=np.where(np.isfinite(p),p,1.)
    assert len(p)<=m and p.min()>=0 and p.max()<=1
    o=p.argsort()
    result=np.empty(len(p))
    result[o]=np.minimum(1,np.maximum.accumulate(p[o]*(m-np.arange(len(p)))))
    return result
def ranked(v,base='basal'):
    assert v.gen.is_unique and v.gen.notna().all()
    z=v.copy()
    z['bh_calc']=fdr(z.p)
    z['percentil']=100*z.log2.rank(pct=True)
    z['poblacion']=z.log2.notna().sum()
    c=z[base]
    z['rango_abund']=pd.qcut(c.rank(method='average'),20,labels=False,duplicates='drop')
    z['perc_rel']=100*z.groupby('rango_abund',observed=True).log2.rank(pct=True)
    return z
def b_136656():
    d=ROOT90/'136656'
    rows=[]
    for f in sorted(d.glob('*DifflExpr.tsv.gz')):
        match=re.fullmatch(r'GSE136656_iCell_(4G_)?Total_GRCh(\d+)\.p\d+_KCl-(15m|1hr|2hr|4hr)-vs-0hr_(\d+)-vs-(\d+)-reps_DifflExpr.tsv.gz',f.name)
        assert match,f.name
        a,asm,t,k,n=match.groups()
        a='4G'if a else'1G'
        time={'15m':15,'1hr':60,'2hr':120,'4hr':240}[t]
        x=pd.read_csv(f,sep='\t',low_memory=False,keep_default_na=False,na_values=['','NA','NaN'])
        sym=x.Gene.astype('str')
        label=x['UP.or.dn']
        m=x['FC__'+t+'/0hr']
        assert m.notna().all()and m.min()>=1-1.e-10
        assert np.all(label.isin(['UP','dn'])|np.isclose(m,1.)),label.value_counts(dropna=False)
        y=np.where(label.fillna('UP').eq('UP'),1.,-1.)*np.log2(m.to_numpy())
        assert len(sym)==sym.nunique() and x.GeneID.is_unique
        assert x.p.between(0,1).all()and x.q.between(0,1).all()
        desc=x['RPKM_QD.geo.Mean_0hr'].astype(float)
        end=x['RPKM_QD.geo.Mean_'+t].astype(float)
        v=pd.DataFrame(dict(gen=sym,serie=a,ensamblaje='GRCh'+asm,minutos=time,a0=int(n),a1=int(k),basal=desc,final=end,
                log2=y,razon=np.exp2(y),cpm=x.CPM,p=x.p,q=x.q,aceptada=x['is.ALL.OK'].astype(int)))
        rows.append(ranked(v))
    assert len(rows)==12
    d=pd.concat(rows,ignore_index=True)
    keys=['serie','ensamblaje']
    assert not d.duplicated(keys+['minutos','gen']).any()
    for kk,g in d[d.gen.isin(PRIM)].groupby(keys,observed=True):
        d.loc[g.index,'holm20']=holm90(g.p,20)
    return d
def pair_stats(d):
    k=d.shape[1]
    assert k==5
    b=d.mean(axis=1)
    se=np.std(d,axis=1,ddof=1)/np.sqrt(k)
    t=np.divide(b,se,out=np.full_like(b,np.nan),where=se>1.e-10)
    p=2*stats.t.sf(abs(t),k-1)
    z=stats.t.ppf(.975,k-1)
    return b,se,b-z*se,b+z*se,p
def f_196855():
    f=next((ROOT90/'196855').glob('*fpkm*gz'))
    d=pd.read_csv(f,sep='\t',index_col=0)
    assert d.shape==(42315,30)and d.index.is_unique and d.index.notna().all()and np.isfinite(d).all().all()and d.min().min()>=0
    m=meta(196855)
    samples={}
    for title in m['Sample_title'][0]:
        q=re.fullmatch(r'(H1|F2)_(Glu|GABA)_(0hr|45min|4hr)_rep(\d) \[(s\d+)\]',title)
        assert q,title
        group,kind,tm,rep,id0=q.groups()
        key=(group,kind,tm,int(rep))
        assert key not in samples and id0 in d
        samples[key]=id0
    assert len(set(samples.values()))==30
    rows=[]
    for typ in ['GABA','Glu']:
        def acts(t):
            keys=[samples[group,typ,t,r]for group,n in [('H1',3),('F2',2)]for r in range(1,n+1)]
            return d[keys].to_numpy(float)
        for t0,t1,z0,z1 in [('0hr','45min',0,45),('0hr','4hr',0,240),('45min','4hr',45,240)]:
            v=acts(t0);w=acts(t1)
            mean0=v.mean(axis=1);mean1=w.mean(axis=1)
            a1=np.log2(w+1)-np.log2(v+1)
            a01=np.log2(w+.1)-np.log2(v+.1)
            h=a1[:,:3].mean(axis=1)
            f2=a1[:,3:].mean(axis=1)
            b,se,l,u,p=pair_stats(a1)
            ratio=np.divide(mean1,mean0,out=np.full_like(mean1,np.nan),where=mean0>0)
            q=pd.DataFrame(dict(gen=d.index,clase=typ,inicio=z0,minutos=z1,basal=mean0,final=mean1,razon=ratio,
                     log2=b,se=se,li=l,ls=u,p=p,log2_H1=h,log2_F2=f2,log2_dos=.5*(h+f2),log2_01=a01.mean(axis=1),
                     concordantes=(np.sign(h)==np.sign(f2))&(h!=0),pares_mismo_sentido=np.sum(a1*b[:,None]>0,axis=1)))
            rows.append(ranked(q))
    z=pd.concat(rows,ignore_index=True)
    mask=z.gen.isin(PRIM)
    z.loc[mask,'holm30']=holm90(z.loc[mask,'p'],30)
    assert not z.duplicated(['clase','inicio','minutos','gen']).any()
    return z
def compare(d,z):
    scores=[];tests=[]
    for how,in0 in [('4G','GRCh38'),('1G','GRCh38'),('1G','GRCh37')]:
        for t,t2 in [(60,45),(240,240)]:
            b=d[d.serie.eq(how)&d.ensamblaje.eq(in0)&d.minutos.eq(t)]
            for group in ['GABA','Glu']:
                f=z[z.clase.eq(group)&z.minutos.eq(t2)&z.inicio.eq(0)]
                x=b.merge(f,on='gen',how='inner',suffixes=('_b','_f'),validate='1:1')
                x['ambas']=x.p_b.notna()&x.p_f.notna()
                same=(x.log2_b*x.log2_f)>0
                x['p_dos']=np.where(same&x.ambas,np.maximum(x.p_b,x.p_f),1.)
                x['bh_dos']=fdr(x.p_dos)
                x['menor']=np.minimum(x.log2_b.abs(),x.log2_f.abs())*np.sign(x.log2_b)
                x['acuerdo_lineas']=x.concordantes&same
                x['acuerdo_q']=same&x.aceptada.eq(1)&x.bh_calc_f.le(.05)
                x['BH05']=x.bh_dos.le(.05)
                x['BH10']=x.bh_dos.le(.10)
                x['evaluable']=x.ambas&x.basal_f.ge(1)&x.basal_b.ge(1)
                k=dict(serie_b=how,ensamblaje_b=in0,min_b=t,clase_f=group,min_f=t2)
                for flag,p in [('todas',x),('con_p',x[x.ambas]),('basal',x[x.evaluable])]:
                    r=stats.spearmanr(p.log2_b,p.log2_f).statistic
                    tests.append(dict(**k,grupo=flag,n=len(p),con_p=p.ambas.sum(),r=r,ambas_q=p.acuerdo_q.sum(),bh05=p.BH05.sum(),
                         bh10=p.BH10.sum(),suben=((p.log2_b>0)&p.BH05).sum(),bajan=((p.log2_b<0)&p.BH05).sum(),
                         suben_lineas=((p.log2_b>0)&p.BH05&p.acuerdo_lineas).sum()))
                v=x[['gen','log2_b','log2_f','razon_b','razon_f','p_b','p_f','q','bh_calc_f','aceptada','concordantes','acuerdo_lineas','log2_H1','log2_F2','ambas','p_dos','bh_dos','menor','evaluable']].copy()
                for kk,vv in k.items():v[kk]=vv
                scores.append(v)
    return pd.concat(scores,ignore_index=True),pd.DataFrame(tests)
def panel90(d,k):
    targets,known=gene_set()
    z=d[d.gen.isin(known)].copy()
    z['panel']=z.gen.isin(targets)
    z['objetivo']=z.gen.isin(PRIM)
    z['actividad']=z.gen.isin(EARLY)
    assert set(PRIM)<=set(z.gen),set(PRIM)-set(z.gen)
    emit90('act_'+k,z)
def main():
    d=b_136656()
    z=f_196855()
    print('Tablas',d.shape,z.shape,flush=True)
    panel90(d,'boulting')
    panel90(z,'inducidas')
    scores,tests=compare(d,z)
    emit90('act_comparacion',tests)
    keys=['serie_b','ensamblaje_b','min_b','clase_f','min_f']
    scores=scores.sort_values(keys+['p_dos','gen'])
    targets,known=gene_set()
    scores['orden']=scores.groupby(keys,observed=True).cumcount()+1
    sel=scores.gen.isin(known)|scores.orden.le(200)|scores.bh_dos.le(.1)
    emit90('act_conjunta',scores[sel])
    emit90('act_cobertura',[dict(gen=g,n_b=d.gen.eq(g).sum(),n_f=z.gen.eq(g).sum())for g in sorted(targets|set(EARLY))])
    for key,u in [('b',d),('f',z),('parejas',scores)]:
        u.to_parquet(ROOT90/(key+'.parquet'),index=False)
    print(d[d.serie.eq('4G')&d.gen.isin(PRIM)][['gen','minutos','razon','p','q','aceptada']].round(5).to_string(index=False),flush=True)
    print(z[z.clase.eq('GABA')&z.gen.isin(PRIM)][['gen','inicio','minutos','razon','log2_H1','log2_F2','holm30']].round(5).to_string(index=False),flush=True)
if __name__=='__main__':main()
