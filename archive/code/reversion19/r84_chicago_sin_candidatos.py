"""Sensibilidad al desplazamiento de escala por muestra. No reconstruye la normalización de los autores."""
from r84_chicago import *
def centered(z):
    return z-np.median(z,axis=0)
def shared_refs(u,a,g):
    # Excluir VGF y SCG2 incluso en el cálculo de las referencias de normalización.
    refs=g[~g.isin(['VGF','SCG2'])]
    assert len(refs)>=5
    add=pd.DataFrame(centered((a[refs.index]-u[refs.index]).to_numpy()),index=a.index,columns=refs.index)
    grouped=add.T.groupby(refs).median().T
    yield 'mismo_desfase_formas',add.median(axis=1).to_numpy(),len(refs)
    yield 'mismo_desfase_iguales',grouped.median(axis=1).to_numpy(),len(grouped.columns)
    for k in grouped:
        yield 'sin_'+k,grouped.drop(columns=k).median(axis=1).to_numpy(),len(grouped.columns)-1
    for lab,group in [('graninas',['SCG3','CHGA','CHGB']),('otras',['APP','SST','CCK','TAC1'])]:
        mask=grouped.columns.intersection(group)
        if len(mask):yield 'por_'+lab,grouped[mask].median(axis=1).to_numpy(),len(mask)
def perlot(root,k,plan):
    r=root/('msf'+str(k))
    tab=pd.read_parquet(r/'espectros.parquet')
    f=pd.read_parquet(r/'psm.parquet',columns=['corrida','FirstScan','Rank','PercolatorqValue'])
    assert set(tab.corrida)==set(f.corrida)==plan['TMT%02d'%k]
    h=np.load(r/'altura.npy',allow_pickle=False)
    assert tab.SpectrumID.is_monotonic_increasing and h.shape==(len(tab),18)
    good=f[f.Rank.eq(1)&f.PercolatorqValue.le(.01)][['corrida','FirstScan']].drop_duplicates()
    known=tab[['corrida','FirstScan']].merge(good.assign(hit=1),how='left',sort=False,validate='1:1')
    np.testing.assert_array_equal(known.FirstScan.to_numpy(),tab.FirstScan.to_numpy())
    bad=known.hit.notna().to_numpy()
    empty=tab.PeptideMatchesCount.eq(0).to_numpy()
    # La columna PeptideMatchesCount vale cero incluso en casi 150.000 PSM de alta confianza.
    # En la nueva sensibilidad se excluye cualquier coincidencia del fichero PSM y toda lectura del panel, sea cual sea el gen.
    assert empty.all()
    candidates=f[['corrida','FirstScan']].drop_duplicates()
    spectra=vraw.selected(root)
    m=spectra[spectra.lote.eq(k)][['run','scan']].rename(columns={'run':'corrida','scan':'FirstScan'}).drop_duplicates()
    baseid=pd.MultiIndex.from_frame(tab[['corrida','FirstScan']])
    yes=baseid.isin(pd.MultiIndex.from_frame(candidates));direct=baseid.isin(pd.MultiIndex.from_frame(m))
    assert np.all(yes[bad]) and direct.sum()==len(m)and len(m)>0
    nolabel=~(yes|direct)
    assert not (nolabel&bad).any()
    clean=tab.PercentIsolationInterference.lt(50).to_numpy()
    finite=np.isfinite(h).all(1)&(h[:,17]>0)
    n_on=(h>0).sum(axis=1)
    file=pd.factorize(tab.corrida,sort=True)[0]
    assert set(file)==set(range(6))
    original=finite&clean&nolabel
    report=dict(lote=k,espectros=len(h),marca_cero=empty.sum(),con_psm=bad.sum(),con_candidato=yes.sum(),panel=direct.sum(),panel_sin_psm=(direct&~bad).sum(),sin_candidato=nolabel.sum(),interferencia_baja=clean.sum(),
          medidos=finite.sum(),candidatos=original.sum(),con_12=(original&(n_on>=12)).sum(),completos=(original&(n_on==18)).sum())
    print(report,flush=True)
    stats0=[];vec={}
    filters={'sin_candidato':original,'alta_confianza_excluida':finite&clean&(~bad)&(~direct)}
    for base,m0 in filters.items():
        for k0 in [18,12]:
            ok=m0&(n_on>=k0)
            if ok.sum()<100:continue
            bright=h.mean(1)
            lo,hi=np.quantile(bright[ok],[.5,.9])
            branches={'todas':ok,'mitad_alta':ok&(bright>=lo),'decil_alto':ok&(bright>=hi),'impares':ok&(file%2==0),'pares':ok&(file%2==1)}
            for j in range(6):branches['fraccion_'+str(j+1)]=ok&(file==j)
            for name,flag in branches.items():
                sel=h[flag]
                if len(sel)<30:continue
                means=sel.mean(0)
                assert np.min(means)>0
                factors=np.log2(means[:-1]/means[-1])
                options={'medias':factors}
                if k0==18:options['medianas']=np.median(np.log2(sel[:,:17]/sel[:,17:]),axis=0)
                for label,b in options.items():
                    tag=f'{base}_{k0}_{name}_{label}'
                    v=-b
                    assert np.isfinite(v).all() and len(v)==17
                    vec[tag]=v
                    stats0.append(dict(lote=k,origen=base,canales=k0,umbral=name,modelo=label,metodo=tag,n=len(sel),desv=np.std(v),amplitud=np.ptp(v)))
    for name in [x for x in vec if '_fraccion_1_'in x]:
        values=[vec[name.replace('fraccion_1','fraccion_'+str(j))] for j in range(1,7) if name.replace('fraccion_1','fraccion_'+str(j)) in vec]
        if len(values)==6:vec[name.replace('fraccion_1','equilibrado')]=np.mean(values,axis=0)
    return vec,report,stats0
def msf(root,m,groups):
    plan=vraw.assignments(root/'fuentes',m)
    options=[];rows=[];support=[]
    for k in range(1,4):
        v,r,s=perlot(root,k,plan)
        options.append(v);rows.append(r);support.extend(s)
    usable=sorted(set.intersection(*(set(v)for v in options)))
    pieces={}
    for lab in usable:
        combined=pd.Series(index=m.index,dtype=float)
        for k in range(1,4):combined.loc[groups[k]]=options[k-1][lab]
        assert combined.notna().sum()==51
        pieces[lab]=combined.dropna().sort_index()
    return pieces,pd.DataFrame(rows),pd.DataFrame(support)
def rxy(x,y):
    if min(np.std(x),np.std(y))<1.e-10:return np.nan
    return np.corrcoef(x,y)[0,1]
def resid(z,h):
    return z-h@np.linalg.lstsq(h,z,rcond=1.e-10)[0]
def estimates(a,b,d,m,refs,label,source):
    stats0=[];clinical=[];shifts=[]
    assert a.index.equals(b.index)and m.index.equals(b.index)
    u=refs['mismo_desfase_formas'][0]
    for key,(q,n)in refs.items():
        assert len(q)==len(m)
        mat=b.add(q,axis=0)
        np.testing.assert_allclose(mat.VGF-mat.SCG2,b.VGF-b.SCG2,atol=2.e-10)
        mat=axes(mat[['VGF','SCG2']])
        for method,h in [('ninguno',np.ones((len(m),1))),('tecnico',vraw.tc(m)),('tecnico_grupos',vraw.full(m)[0])]:
            re=resid(np.column_stack([q,u]),h)
            old,raw=map(lambda s:resid(s.to_numpy(),h),[a,b])
            adj=resid(mat.to_numpy(),h)
            tags=dict(subgrupo=label,origen=source[key],metodo=key,ajuste=method,n=len(m),referencias=n)
            shifts.append(dict(**tags,r_con_otras_formas=rxy(*re.T),sd=np.std(re[:,0]),sd_otros=np.std(re[:,1])))
            for j,eje in enumerate(a.columns):
                x=old[:,j];y=raw[:,j];z=adj[:,j]
                dd=x-y
                if eje==PRI[0]:
                    np.testing.assert_allclose(z,y,atol=1.e-8)
                row=dict(**tags,eje=eje,r_antes=rxy(x,y),r_despues=rxy(x,z),r_desplazamiento=rxy(dd,re[:,0]),sd_hoja=x.std(),sd_raw=y.std(),
                    sd_corregida=z.std(),desv_previa=dd.std(),desv_restante=(x-z).std(),fraccion_reducida=1.-np.sum((x-z)**2)/np.sum(dd**2))
                stats0.append(row)
        f=vraw.adjust(m,mat,key).assign(subgrupo=label,origen=source[key])
        clinical.append(f)
    c=pd.concat(clinical,ignore_index=True)
    r=c[c.contraste.eq(PRI[0])]
    for term,y in r.groupby('term'):
        assert np.ptp(y.b.to_numpy())<1.e-11 and np.ptp(y.ee.to_numpy())<1.e-11
    return pd.DataFrame(stats0),c,pd.DataFrame(shifts)
def checklevels(root,output):
    m,x,f,a,b=loadq([root/'fuentes'])
    t,h,grp=readraw(root,m,x,f)
    v,n=vraw.data(t,h,grp,.70,2,False)
    keep=v.columns[v.notna().all()]
    assert (f.loc[keep,'gen'].eq('VGF')).sum()==12 and (f.loc[keep,'gen'].eq('SCG2')).sum()==9
    external,summary,support=msf(root,m,grp)
    frames=[];clinic=[];feedback=[]
    for label,seq in [('todos',range(1,7)),('primeros',[1,2,3]),('ultimos',[4,5,6])]:
        ix=np.sort(np.concatenate([grp[k]for k in seq]))
        names=['VGF','SCG2',*PRI]
        A=collapse(x.loc[ix],f,keep)[names]
        B=collapse(v.loc[ix],f,keep)[names]
        refs={k:(q,ncols)for k,q,ncols in shared_refs(v.loc[ix],x.loc[ix],f.loc[keep,'gen'])}
        src={k:'otros_peptidos'for k in refs}
        refs['sin_ajuste']=(np.zeros(len(ix)),0)
        src['sin_ajuste']='bruta'
        if label=='primeros':
            for key,vals in external.items():
                assert np.array_equal(ix,vals.index.to_numpy())
                refs[key]=(vals.to_numpy(),17);src[key]='otros_espectros'
        outputs=estimates(A,B,None,m.loc[ix],refs,label,src)
        frames.append(outputs[0]);clinic.append(outputs[1]);feedback.append(outputs[2])
    w=pd.concat(frames,ignore_index=True);c=pd.concat(clinic,ignore_index=True);e=pd.concat(feedback,ignore_index=True)
    c['holm_total']=holm(c.p)
    sample=['mismo_desfase_formas','mismo_desfase_iguales','sin_candidato_18_todas_medias','sin_candidato_12_todas_medias','sin_candidato_18_todas_medianas','alta_confianza_excluida_18_todas_medias']
    q=w[w.metodo.isin(sample)&w.eje.eq(PRI[1])&w.ajuste.eq('tecnico_grupos')]
    print(q[['subgrupo','metodo','r_antes','r_despues','r_desplazamiento','fraccion_reducida']].round(5).to_string(index=False),flush=True)
    for k,data in [('origen',summary),('soporte',support),('acuerdo',w),('grupos',c),('desfase',e)]:
        emit(output/'res','chsin_'+k,data)
if __name__=='__main__':checklevels(Path(sys.argv[1]),Path(sys.argv[2]))
