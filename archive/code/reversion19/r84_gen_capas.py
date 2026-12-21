"""Extensión con subtipos de excitatorias. Comparaciones predefinidas en R84_SEGUNDA_SENAL."""
from r84_gen_afinidad import *
from r84_liu import table
import re
CH=['Ext']+['Ext'+str(i)for i in range(1,9)]
GEN=['ATP8B1','NEDD4L']
RS=['rs2571244','rs2571221','rs2571218']
EXTRA=['rs2437035','rs12607645','rs62094880']
def key_for(sd):
    assert sd in CH
    return 'ext18' if sd=='Ext5'else 'cas'+sd.lower()
def hcode(d):return ['feature','variant_id','pos','chr','ref','alt','Allele']
def parse(serie):
    key=key_for(serie)
    meta=json.loads((ROOT/(key+'.json')).read_text())
    assert meta['serie']==serie and meta['objetivo']==key
    raw=ROOT/serie/meta['bloque']
    assert meta['c']==18 and meta['desde']==57796850-650000 and meta['hasta']==57796850+650000
    assert hash0(raw,'sha256')==meta['sha256']
    a,b,p=body(raw)
    assert a==meta['primer'] and b==meta['ultimo']
    head=body(ROOT/serie/'0_131072.bgzf')[2].split(b'\n',1)[0]
    data=head+b'\n'+p.split(b'\n',1)[1].rsplit(b'\n',1)[0]+b'\n'
    d=pd.read_csv(io.BytesIO(data),sep='\t',low_memory=False)
    assert len(d)+1==data.count(b'\n')
    assert d['chr'].eq('chr18').all()and d.pos.is_monotonic_increasing,(key,len(d))
    assert d.pos.min()<meta['desde']<meta['hasta']<d.pos.max()
    d=d[d.pos.between(meta['desde'],meta['hasta'])].copy().reset_index(drop=True)
    d['ENSG']=d.feature.str.split('.',regex=False).str[0]
    name=tabla(G/'genes_grch37.tsv').set_index('ENSG').gen
    d['gen']=d.ENSG.map(name).fillna(d.ENSG)
    assert d.pos.notna().all()
    top=pd.read_csv(SRC/'cis'/(serie+'_eqtl_top_assoc.tsv.gz'),sep='\t',low_memory=False)
    top['ENSG']=top.feature.str.split('.',regex=False).str[0]
    assert top.ENSG.is_unique
    t=top[top.chr.eq('chr18')&top.pos.between(meta['desde'],meta['hasta'])].copy()
    checkcols=hcode(d)
    comp=t.merge(d,on=checkcols,how='left',validate='one_to_many',suffixes=['_indice','_local'])
    assert len(t)==len(comp)
    for se in ['Random_P','Random_Z']:
        np.testing.assert_allclose(comp[se+'_indice'],comp[se+'_local'],rtol=.0002,atol=1.e-280,equal_nan=True)
    d['principal']=d.variant_id.eq(d.ENSG.map(top.set_index('ENSG').variant_id))
    d['qval']=d.ENSG.map(top.set_index('ENSG').qval).where(d.principal)
    d['duplicado']=d.duplicated(checkcols,keep=False)
    d=join(d)
    zcols=[k for k in d if re.fullmatch(r'z_tissue_\d+',k)]
    assert len(zcols)>=1
    sdc=[k.replace('z_tissue','sd_tissue')for k in zcols]
    valid=np.isfinite(d[zcols].to_numpy(float))&(d[sdc].to_numpy(float)>0)
    d['n_fuentes']=valid.sum(axis=1)
    d['positivas']=((d[zcols].to_numpy(float)>0)&valid).sum(axis=1)
    d['negativas']=((d[zcols].to_numpy(float)<0)&valid).sum(axis=1)
    d['p_fijo']=2*stats.norm.sf(abs(d.fixed_z))
    d['p_azar']=d.Random_P
    d['serie']=serie
    d['foco']=d.gen.isin(GEN)
    d['prevista']=d.variant_id.isin(RS)
    d['fuentes']=len(zcols)
    d['p_holm_local']=holm(d.p_azar.fillna(1))
    d['repetido']=d.duplicated(['pos','ENSG'],keep=False)
    meta.update(total=len(d),variantes=d.variant_id.nunique(),posiciones=d.pos.nunique(),genes=d.ENSG.nunique(),
      indices=len(comp),cruces=d.recuperado.sum(),fuentes=len(zcols),faltan_p=d.p_azar.isna().sum(),
      principal=d.principal.sum(),foco=d.foco.sum(),repetidos=d.repetido.sum())
    print(serie,meta['total'],meta['genes'],meta['fuentes'],meta['cruces'],int((d.prevista&d.foco).sum()),flush=True)
    return meta,d
def handle(sd):
    k=key_for(sd)
    dest=G/'capas';dest.mkdir(parents=True,exist_ok=True)
    pa=dest/(k+'.parquet');meta=dest/(k+'.json')
    if not (pa.exists()and meta.exists()):
        rec,d=parse(sd)
        if sd=='Ext5':
            z=packet(k)
            assert len(z)==len(d)and z[hcode(z)].equals(d[hcode(z)])
            for f in ('fixed_z','Random_Z','Random_P','recuperado',*GW):
                np.testing.assert_array_equal(z[f],d[f])
            print('Concordancia con todas las posiciones de Ext5',len(z),flush=True)
        d.to_parquet(pa,index=False)
        meta.write_text(json.dumps(rec,default=lambda v:v.item(),ensure_ascii=False))
    return json.loads(meta.read_text()),pd.read_parquet(pa)
def diag(k):
    x,d=handle(k)
    print(k,x['total'],x['indices'],x['cruces'],x['fuentes'],flush=True)
def conditional(a,b,r):
    assert 0<r<1
    u,v=(a-r*b)/np.sqrt(1.-r*r),(a+r*b)/np.sqrt(1.-r*r)
    pv=2*stats.norm.sf(np.abs([u,v]))
    return dict(z_positivo=u,z_negativo=v,p_peor=pv.max(),p_mejor=pv.min(),z_min=min(abs(u),abs(v)),z_max=max(abs(u),abs(v)))
def test():
    rng=np.random.default_rng(328020)
    for _ in range(23):
        a,b=rng.normal(size=2)
        r=rng.uniform(.02,.85)
        z=conditional(a,b,r)
        for t,lab in [(r,'positivo'),(-r,'negativo')]:
            m=np.array([[1,t],[t,1]])
            beta=np.linalg.solve(m,np.array([a,b]))
            np.testing.assert_allclose(beta[0]/np.sqrt(np.linalg.inv(m)[0,0]),z['z_'+lab],rtol=1.e-12)
        np.testing.assert_allclose(z['p_peor'],conditional(-a,b,r)['p_peor'])
def cond_group(t):
    ld=table('ld_amplio_pares')
    rows=[]
    for sd,g,(one,two)in itertools.product(CH,GEN,[(RS[0],RS[2]),(RS[1],RS[2])]):
        u=t[t.serie.eq(sd)&t.gen.eq(g)].set_index('variant_id')
        assert u.index.is_unique
        rsq=ld.loc[ld.indice.eq(one)&ld.otro.eq(two),'r2']
        assert len(rsq)==1
        val=float(rsq.iloc[0]);r=np.sqrt(val)
        for first,second in [(one,two),(two,one)]:
            core=dict(serie=sd,gen=g,prueba=first,condicion=second,r2=val)
            for delta in [0.,-.1,.1]:
                ref=r+delta
                row=dict(**core,delta=delta,r=ref,fuente='fijo',disponible=False)
                if first not in u.index or second not in u.index:
                    rows.append(row);continue
                xx=u.loc[first];yy=u.loc[second]
                if not(np.isfinite(xx.fixed_z)and np.isfinite(yy.fixed_z)):
                    rows.append(row);continue
                par=conditional(xx.fixed_z,yy.fixed_z,ref)
                rows.append(dict(row,disponible=True,z1=xx.fixed_z,z2=yy.fixed_z,**par))
                if delta!=0.:continue
                for j in range(int(xx.fuentes)):
                    sj='sd_tissue_'+str(j);zj='z_tissue_'+str(j)
                    if xx[sj]>0 and yy[sj]>0 and np.isfinite(xx[zj])and np.isfinite(yy[zj]):
                        par=conditional(xx[zj],yy[zj],ref)
                        rows.append(dict(row,fuente='fuente_'+str(j),disponible=True,z1=xx[zj],z2=yy[zj],**par))
    df=pd.DataFrame(rows)
    df['holm72']=np.nan
    for v in [0.,-.1,.1]:
        idx=df.fuente.eq('fijo')&df.delta.eq(v)
        assert idx.sum()==72
        df.loc[idx,'holm72']=holm(df.loc[idx,'p_peor'].fillna(1))
    return df
def rate(z,key,cutoff):
    if not len(z):return []
    crit=['ENSG','b37','chr37']
    z=z[z.recuperado].sort_values(['variant_id','n_fuentes']).copy()
    if not len(z):return []
    z['rs']=z.variant_id.str.fullmatch(r'rs\d+')
    z=z.sort_values(['rs','n_fuentes','variant_id'],ascending=[False,False,True]).drop_duplicates(crit)
    assert not z.pos.duplicated().any()
    assert z[list(GW)].notna().all().all()
    z=z[z.pos.between(57796850-500000,57796850+500000)]
    result=[]
    for group,ok in [('todos',np.ones(len(z),bool)),('excluye_08',~z.variant_id.isin(cutoff))]:
        for model in ('Random_Z','fixed_z'):
            zz=z[ok&np.isfinite(z[model])]
            if not len(zz):continue
            base=dict(serie=key,gen=zz.gen.iloc[0],modelo=model,grupo=group,n=len(zz))
            ab=log_abf(zz[model].to_numpy(float)**2,MAIN[0])
            for w in GW:
                pw=zz[w].to_numpy(float)
                assert np.all((pw>0)&(pw<=1))
                bb=log_abf(ndtri(pw/2.)**2,MAIN[0])
                bx=norm0(objects(ab,bb),MAIN[1])
                lead=zz.iloc[np.argmax(ab)];top=zz.iloc[np.argmax(bb)];co=zz.iloc[np.argmax(ab+bb)]
                result.append(dict(**base,prueba=w,pico_gen=lead.variant_id,pico_prueba=top.variant_id,comun=co.variant_id,
                    fraccion_max=np.exp((ab+bb).max()-logsumexp(ab+bb)),**bx))
    return result
def full():
    other=table('ld_amplio_pares')
    cut=set(other.loc[other.indice.eq(RS[2])&other.r2.ge(.8),'otro'])|{RS[2]}
    orig=[];peaks=[];anchors=[];profiles=[];readout=[]
    for k in CH:
        meta,d=handle(k)
        orig.append(meta)
        pz=d[d.variant_id.isin(RS+EXTRA)].copy()
        assert not pz.duplicated(['gen','variant_id']).any()
        anchors.append(pz)
        for g in GEN:profiles.extend(rate(d[d.gen.eq(g)],k,cut))
        for g,x in d.groupby('gen',observed=True):
            ix=x.p_azar.idxmin()if x.p_azar.notna().any()else x.index[0]
            prev=x[x.principal]
            assert len(prev)<=1
            r=x.loc[ix]
            peaks.append(dict(serie=k,gen=g,n=len(x),unicas=x.pos.nunique(),disponibles=x.recuperado.sum(),n_rs=x.prevista.sum(),
                max_en_zona=bool(len(prev)),variante=r.variant_id,p_azar=r.p_azar,p_fijo=r.p_fijo,q_indice=prev.qval.min(),p_holm_local=r.p_holm_local))
    y=pd.concat(anchors,ignore_index=True)
    y['holm_observadas']=np.nan
    y.loc[y.prevista,'holm_observadas']=holm(y.loc[y.prevista,'p_azar'].fillna(1))
    exp=pd.DataFrame(itertools.product(CH,GEN,RS),columns=['serie','gen','variant_id'])
    col=['serie','gen','variant_id']
    focus=exp.merge(y,on=col,how='left',validate='one_to_one')
    assert len(focus)==54
    focus['holm54']=holm(focus.p_azar.fillna(1))
    focus['holm54_fijo']=holm(focus.p_fijo.fillna(1))
    conditions=cond_group(y)
    emit(OUT,'capas_18_origen',orig)
    emit(OUT,'capas_18_genes',peaks)
    emit(OUT,'capas_18_sitios',y)
    emit(OUT,'capas_18_comparacion',focus)
    emit(OUT,'capas_18_separacion',conditions)
    emit(OUT,'capas_18_coincidencia',profiles)
    print('Previstas',focus.p_azar.notna().sum(),len(focus),'Holm',int(focus.holm54.lt(.05).sum()),'Holm fijo',int(focus.holm54_fijo.lt(.05).sum()))
    print('Residuales',conditions.loc[conditions.fuente.eq('fijo')&conditions.delta.eq(0.)&conditions.holm72.lt(.05),['serie','gen','prueba','condicion','z_min','holm72']].to_string(index=False),flush=True)
if __name__=='__main__':
    test()
    if sys.argv[1:]and sys.argv[1]=='todas':full()
    else:
        for x in sys.argv[1:]:diag(x)
