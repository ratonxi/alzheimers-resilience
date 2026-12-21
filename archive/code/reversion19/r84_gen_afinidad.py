"""Compatibilidad entre variantes compartidas y distintas como sensibilidad.
No es una llamada a coloc.abf ni una estimación con efectos clínicos por alelo.
"""
from r84_gen_local import *
from scipy.special import ndtri,logsumexp
from functools import lru_cache
import itertools
TOPR='rs2571244'
TOP12='rs56737983'
TOP12B='rs58756176'
MAIN=(4.,1.e-6)
def packet(k):return pd.read_parquet(G/'local'/(k+'.parquet'))
@lru_cache(maxsize=60)
def getlinks(rs):
    path=G/'ld_vecinas'/('local_'+rs+'.json')
    out={rs:1.}
    if not path.exists():return out
    data=json.loads(path.read_text())
    assert data['http']==200
    for v in data['result']:
        assert rs in [v['variation1'],v['variation2']]
        dest=v['variation2']if v['variation1']==rs else v['variation1']
        out[dest]=float(v['r2'])
    return out
def variant(r):
    assert isinstance(r,str)
    return r
def log_abf(zsq,tau):
    tau2=float(tau)**2
    return .5*(-np.log1p(tau2)+np.asarray(zsq)*tau2/(1.+tau2))
def twolists(a,b):
    # log sum over i != j of exp(a_i+b_j), with no subtraction of nearly equal probabilities.
    keep=np.argmax(b)
    if len(b)==1:return -np.inf
    b0=b[keep]
    left=np.logaddexp.accumulate(b)
    right=np.logaddexp.accumulate(b[::-1])[::-1]
    result=np.logaddexp(np.r_[-np.inf,left[:-1]],np.r_[right[1:],-np.inf])
    return np.logaddexp.reduce(a+result)
def objects(a,b):
    return np.array([0.,np.logaddexp.reduce(a)-4*np.log(10.),np.logaddexp.reduce(b)-4*np.log(10.),
                  twolists(a,b)-8*np.log(10.),np.logaddexp.reduce(a+b)])
def norm0(logs,prob):
    v=logs.copy()
    v[-1]+=np.log(prob)
    w=np.exp(v-np.logaddexp.reduce(v))
    assert np.isclose(w.sum(),1.,atol=2.e-11)
    frac=np.exp(v[-1]-np.logaddexp(v[-1],v[-2]))
    return dict(zip(('H0','H_expr','H_res','H_dos','H_comun','fraccion_compartida'),[*w,frac],strict=True))
def validate():
    rng=np.random.default_rng(413899)
    for n in (1,2,8,19):
        for mult in [1.,25.,3000.]:
            x,y=rng.normal(size=(2,n))*mult
            res=objects(x,y)
            ab=np.array([a+b for i,a in enumerate(x)for j,b in enumerate(y)if i!=j])
            expected=np.array([0.,logsumexp(x)+np.log(1.e-4),logsumexp(y)+np.log(1.e-4),
                       (logsumexp(ab)if n>1 else -np.inf)+np.log(1.e-8),logsumexp(x+y)])
            np.testing.assert_allclose(res,expected,rtol=1.e-12,atol=1.e-9)
            assert np.isclose(sum(list(norm0(res,1.e-6).values())[:5]),1.)
    print('Suma de configuraciones comprobada contra enumeración.',flush=True)
def ready(k):
    z=packet(k)
    d=z[z.recuperado].copy()
    cols=['ENSG','b37','chr37']
    d['repetido']=d.duplicated(cols,False)
    rep=d[d.repetido]
    if len(rep):
        assert rep.groupby(cols).size().eq(2).all() and rep.Random_P.eq(1.).all()
        assert rep.groupby(cols).variant_id.nunique().eq(2).all()
        for v in GW:assert rep.groupby(cols)[v].nunique().eq(1).all()
    d['rs']=d.variant_id.str.fullmatch(r'rs\d+')
    d=d.sort_values(['rs','n_fuentes','variant_id'],ascending=[False,False,True]).drop_duplicates(cols)
    d=d.sort_values(['ENSG','pos','variant_id']).reset_index(drop=True)
    assert not d.duplicated(['ENSG','pos']).any()
    assert d[GW[0]].gt(0).all()and d[list(GW)].notna().all().all()
    for v in GW:
        assert d[v].between(0.,1.).all() and d[v].gt(0).all()
        d[v+'_z2']=ndtri(d[v].to_numpy()/2.)**2
    d['clinico']=d.variant_id.eq(SETS[k][-1])
    d['principal_gen']=d.variant_id.eq(SETS[k][2])
    d['evidencia3']=~d.repetido&d.n_fuentes.ge(3)&d.Random_P.gt(0.)&d.Random_P.lt(1.)
    d['nopalin']=d.estricto&~d.palindromo
    return z,d
def selections(d,focus):
    cases=[('base','azar',d),('sin_palin','azar',d[d.nopalin]),('tres','azar',d[d.evidencia3])]
    if focus:cases.extend([('base','fijo',d),('tres','fijo',d[d.evidencia3])])
    for name,model,z in cases:
        col='Random_Z'if model=='azar'else'fixed_z'
        g=z[np.isfinite(z[col])].copy()
        if not len(g):continue
        sq=g[col].to_numpy(float)**2
        yield name,model,g,sq
def sources(k,z):
    tokens=set([SETS[k][2],SETS[k][-1]])
    if k=='ext18':tokens.update(['rs2571218','rs12607645','rs62094880'])
    if k=='in12':tokens.update([TOP12B,'rs139089295'])
    selected=z[z.gen.isin(CORE[k])&(z.principal|z.variant_id.isin(tokens))].copy()
    rec=[]
    for r in selected.itertuples():
        b=np.array([getattr(r,'beta_tissue_'+str(i))for i in range(4)],float)
        s=np.array([getattr(r,'sd_tissue_'+str(i))for i in range(4)],float)
        w=np.array([getattr(r,'z_tissue_'+str(i))for i in range(4)],float)
        ok=np.isfinite(b)&np.isfinite(w)&np.isfinite(s)&(s>0)
        if ok.any():np.testing.assert_allclose(b[ok]/s[ok],w[ok],rtol=.0002,atol=1.e-6)
        d=dict(bloque=k,gen=r.gen,variante=r.variant_id,efecto=r.Allele,chr=r.chr,pos=r.pos,fuentes=ok.sum(),positivas=(w[ok]>0).sum(),
                    negativas=(w[ok]<0).sum(),p_azar=r.Random_P,p_aj_azar=r.Random_bonf,z_fijo=r.fixed_z,p_fijo=r.Fixed_P,
                    **{v:getattr(r,v) for v in GW})
        for i in range(-1,4):
            keep=ok&(np.arange(4)!=i)
            if not keep.any():continue
            u=b[keep];sd=s[keep];p=1/(sd*sd);mu=p@u/p.sum()
            rec.append(dict(**d,quitar=i,n=keep.sum(),b_aprox=mu,z_aprox=mu*np.sqrt(p.sum()),dispersion=p@((u-mu)**2)))
    return rec
def choose_id(sq):
    return int(np.argmax(sq))
def describe_pair(x,y,g,expr,gw,prob):
    i=choose_id(x);j=choose_id(y);l=choose_id(x+y)
    label=g.variant_id.to_numpy()
    pos=g.pos.to_numpy()
    mass=np.exp(x+y-np.logaddexp.reduce(x+y))
    cum=np.sort(mass)[::-1].cumsum()
    same=(gw==gw[j])
    assert np.isclose(mass.sum(),1.)
    keys=dict(indice_expr=label[i],nmax_expr=int((x==x[i]).sum()),pos_expr=pos[i],p_expr=2*stats.norm.sf(np.sqrt(expr[i])),
              p_gwas_en_expr=2*stats.norm.sf(np.sqrt(gw[i])),indice_gwas=label[j],nmax_gwas=int(same.sum()),pos_gwas=pos[j],
              p_gwas=2*stats.norm.sf(np.sqrt(gw[j])),p_expr_en_gwas=2*stats.norm.sf(np.sqrt(expr[j])),
              rango_expr_en_gwas=int(1+(x>x[j]).sum()),rango_gwas_en_expr=int(1+(y>y[i]).sum()),separacion=abs(pos[i]-pos[j]),
              comun=label[l],pos_comun=pos[l],masa_comun=mass[l],masa_lideres_clinicos=mass[same].sum(),
              n95=int(np.searchsorted(cum,.95)+1),efectivo=1./(mass@mass))
    return keys,mass
def influences(meta,g,x,y,dp):
    # Archivos de referencia independientes del orden de p.
    out=[]
    rs=g.variant_id.to_numpy()
    seen=set()
    for code,which in [('gwas',dp['indice_gwas']),('expr',dp['indice_expr']),('comun',dp['comun'])]:
        if which in seen:continue
        seen.add(which)
        for tag,thr in [('sitio',None),('ligadas',.8)]:
            if thr:
                ref=getlinks(which)
                if len(ref)<=1:continue
                rm=np.array([ref.get(r,0.)>=thr for r in rs])
            else:rm=rs==which
            if len(g)-rm.sum()<1:continue
            u=norm0(objects(x[~rm],y[~rm]),MAIN[1])
            out.append(dict(**meta,quitar=code,primer=which,criterio=tag,eliminados=rm.sum(),**u))
    return out
def local_all():
    validate();main=[];grid=[];cuts=[];full=[];signs=[];cov=[];decisions=[]
    for k in SETS:
        z,d=ready(k)
        cell,focus,rs,center,w,leader=SETS[k]
        signs.extend(sources(k,z))
        for gene in sorted(set(CORE[k])|set(z.gen)):
            a=z[z.gen.eq(gene)]
            core=gene in CORE[k]
            if not len(a):cov.append(dict(bloque=k,gen=gene,n=0));continue
            for ens,raw in a.groupby('ENSG'):
                cols=['original']+(['inicio']if k=='in7'else[])
                for axis in cols:
                    pos=center if axis=='original'else 101165568
                    for half in [250000,500000]:
                        u=raw[raw.pos.sub(pos).abs().le(half)]
                        v=d[d.ENSG.eq(ens)&d.pos.sub(pos).abs().le(half)]
                        attrs=dict(bloque=k,celula=cell,gen=gene,ENSG=ens,centro=axis,pos=pos,radio=half,previsto=core)
                        obs=dict(n=len(u),posiciones=u.pos.nunique(),SNP=len(v),SNP_unicos=len(v[~v.repetido]),minimo=v.pos.min(),maximo=v.pos.max(),
                             palindromicos=v.palindromo.sum(),duplicados=v.repetido.sum(),p_uno=v.Random_P.eq(1.).sum(),n3=v.evidencia3.sum(),
                             presente_gen=v.principal.any(),presente_clinico=v.clinico.any(),presente_eQTL=v.principal_gen.any(),cruza_borde=(len(v)>0 and (v.pos.min()>pos-half+25000 or v.pos.max()<pos+half-25000)))
                        cov.append({**attrs,**obs})
                        if len(v)<2:continue
                        for case,model,g,expr in selections(v,core):
                            if len(g)<2:continue
                            aligned=g.variant_id.to_numpy()
                            assert not g.b37.duplicated().any()
                            for test in GW:
                                gw=g[test+'_z2'].to_numpy()
                                meta=dict(**attrs,prueba=test,principal=bool(w==test),seleccion=case,modelo=model,n=len(g),
                                    pequeno=len(g)<50,clinico=bool(g.clinico.any()),principal_expr=bool(g.principal.any()))
                                for t in ((4.,2.,8.)if core else(4.,)):
                                    x=log_abf(expr,t);y=log_abf(gw,t)
                                    props=objects(x,y)
                                    for pr in ((1.e-6,1.e-5,1.e-7)if core else(1.e-6,)):
                                        result=norm0(props,pr)
                                        if core:grid.append(dict(**meta,t=t,prior=pr,**result))
                                        if (t,pr)!=MAIN:continue
                                        dp,mass=describe_pair(x,y,g,expr,gw,pr)
                                        main.append(dict(**meta,**dp,**result))
                                        if not core:continue
                                        if case in ('base','tres'):
                                            cuts.extend(influences(meta,g,x,y,dp))
                                        if test==w and case=='base'and model=='azar'and half==500000 and axis=='original':
                                            small=g[['variant_id','chr','pos','ref','alt','Allele','Random_Z','Random_P','fixed_z','Fixed_P','Random_bonf',
                                                 'Random_FDR','n_fuentes','palindromo','repetido','evidencia3','b37']+list(GW)].copy()
                                            small['gen']=gene;small['bloque']=k;small['ENSG']=ens;small['masa']=mass
                                            small['r2_lider']=small.variant_id.map(getlinks(leader))if leader else np.nan
                                            ix=small.Random_P.argmin()
                                            if leader:print(k,gene,dp['indice_expr'],dp['p_gwas_en_expr'],dp['indice_gwas'],round(result['H_comun'],5),flush=True)
                                            full.append(small)
        print(k,'hecho',len(cov),len(main),len(grid),flush=True)
    for z,b in [('origen',cov),('pruebas',main),('prior',grid),('omision',cuts),('fuentes',signs),('variantes',pd.concat(full,ignore_index=True))]:
        emit(OUT,'afinidad_'+z,pd.DataFrame(b))
if __name__=='__main__':local_all()
