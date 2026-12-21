"""VGF y SCG2 en ROSMAP. Solo se comunican estadísticas agregadas."""
from pathlib import Path
import numpy as np,pandas as pd,sys
from scipy import stats
from vf_dentro import record,joint_products,assoc,residual,synthetic
from vf_proyeccion import group_public,matrix,basis,details
from vf_comun import holm
from vf_pep_persona import loadq
from r84_diseno import emit
import vf88_lecturas as vraw
PRI=['VGF_menos_SCG2','media_VGF_SCG2']
def axes(u):
    v=u.copy()
    for gene in ['SCG2','SCG3','CCK']:
        if gene not in u:continue
        v['VGF_menos_'+gene]=u.VGF-u[gene]
        v['media_VGF_'+gene]=(u.VGF+u[gene])/2.
    if 'SCG2'in u and'SCG3'in u:v['VGF_menos_graninas']=u.VGF-(u.SCG2+u.SCG3)*.5
    return v
def compressed(z,link,B):
    V,R=record(z,B,link)
    names=['cognicion','lesion']+list(B.columns)
    return V,R,names
def part(matrix,variables,interest,controls,df):
    target=[variables.index(v)for v in interest]
    adjust=[variables.index(v)for v in controls]
    w=assoc(residual(matrix,target,adjust))
    b=w['pendiente']
    se=np.sqrt(w['residuo']/(w['varx']*df))
    assert np.isfinite(se)and se>0
    p=2*stats.t.sf(abs(b/se),df)
    crit=stats.t.ppf(.975,df)
    np.testing.assert_allclose(abs(b/se),abs(w['r'])*np.sqrt(df/(1.-w['r']**2)),atol=2.e-8)
    return dict(**w,gl=df,ee=se,li=b-crit*se,ls=b+crit*se,p=p)
def continuous(z,link,B,ref):
    V,R,names=compressed(z,link,B)
    rows=[];corr=[]
    for mode,cov,base in [('juntas',V,z.n-7),('dentro',R,z.n-10)]:
        for i,k in enumerate(names[:2]):
            terms=[('solo',[]),('sinaptico',['PRE','estructura']),('con_CCK',['CCK']),('con_SCG3',['SCG3']),('ambos',['CCK','SCG3'])]
            for gene in B:
                ext=terms if gene in PRI+['VGF','SCG2']else terms[:1]
                for lab,others in ext:
                    cs=[names[1-i]]+others
                    ans=part(cov,names,[k,gene],cs,base-len(others))
                    rows.append(dict(grupo=mode,termino=k,eje=gene,ajuste=lab,**ans))
        for gene in ['SCG2','SCG3','CCK']:
            for lab,adj in [('minimo',[]),('ambos',names[:2]),('sinaptico',names[:2]+['PRE','estructura'])]:
                ans=part(cov,names,[gene,'VGF'],adj,base+1-len(adj))
                corr.append(dict(grupo=mode,entre='VGF_'+gene,ajuste=lab,**ans))
    y=pd.DataFrame(rows)
    y['holm_total']=holm(y.p)
    main=y.eje.isin(PRI)&y.ajuste.eq('solo')
    assert main.sum()==8
    y.loc[main,'holm8']=holm(y.loc[main,'p'])
    z0=pd.DataFrame(corr)
    z0['holm_total']=holm(z0.p)
    # La lectura continua antes de quitar grupos coincide con la publicada y con el código anterior del proyecto.
    old=details(z,B.to_numpy(),B.columns.tolist())
    for i,name in enumerate(['cogn_global_lv','gpath']):
        tab=old[old.contraste.eq(name)].set_index('panel').loc[B.columns]
        u=y[y.grupo.eq('juntas')&y.termino.eq(names[i])&y.ajuste.eq('solo')].set_index('eje').loc[B.columns]
        np.testing.assert_allclose(u[['pendiente','ee','p']],tab[['b','ee','p']],atol=2.e-8)
        prior=ref[ref.control.eq('ninguno')&ref.term.eq(name)]
        for gene in ['VGF','SCG2','SCG3','CCK','VGF_menos_SCG2','VGF_menos_CCK']:
            if '_menos_'in gene:
                val=gene.split('_menos_')[1];sel=prior[prior.a.eq(val)&prior.b.eq('VGF')];sgn=-1.
            else:sel=prior[prior.tipo.eq('sola')&prior.a.eq(gene)];sgn=1.
            assert len(sel)==1
            r=y[y.termino.eq(names[i])&y.eje.eq(gene)&y.ajuste.eq('solo')].set_index('grupo')
            np.testing.assert_allclose(r.loc[['juntas','dentro'],'r'],sgn*sel[['r_antes','r_despues']].to_numpy().ravel(),atol=2.e-9)
    return y,z0
def readraw(root,m,x,f):
    plan=vraw.assignments(root/'fuentes',m)
    t=vraw.selected(root)
    assert len(list((root/'altura_busqueda').glob('*.npz')))==36
    h=vraw.heights(t,root,plan)
    grp=vraw.sets(m)
    return t,h,grp
def collapse(a,f,keep):
    z=a.loc[:,keep]
    assert not z.isna().any().any()
    return axes(z.T.groupby(f.loc[keep,'gen']).mean().T)
def qc(n):
    v=n.to_numpy(dtype=float)
    return dict(minimo_lecturas=np.min(v),mediana_lecturas=np.median(v),total_lecturas=np.sum(v))
def tech(root,m,x,f,slotcols):
    t,h,groups=readraw(root,m,x,f)
    ref=pd.read_csv(root/'ref/vf_raw_consistencia.tsv',sep='\t')
    orig=pd.read_csv(root/'ref/vf_raw_resultados.tsv',sep='\t')
    out=[];counts=[];sensitivity=[];pair=[];parts=[]
    scenarios=[('autores',x,None)]
    for lim,nmin,com in [(.70,2,False),(.80,2,False),(.90,2,False),(.70,1,False),(.70,2,True)]:
        q=ref[ref.sim_min.eq(lim)&ref.min_lotes.eq(nmin)&ref.lote.eq(0)]
        assert len(q)==2 and(q.concordantes>=q.etiquetados*.95).all()and(q.controles_positivos<q.total*.01).all()
        label='p%d_l%d'%(round(100*lim),nmin)+('_18'if com else '')
        y,n=vraw.data(t,h,groups,lim,nmin,com)
        scenarios.append((label,y,n))
    for label,y,n in scenarios:
        keep=(slotcols if n is None else y.columns[y.notna().all()])
        assert f.loc[keep,'unica'].all()
        for gene in ['VGF','SCG2','SCG3','CCK','TAC1','APP','SST','CHGA','CHGB']:
            target=keep[f.loc[keep,'gen'].eq(gene)]
            extra=qc(n[target])if n is not None and len(target)>0 else{}
            counts.append(dict(analisis=label,gen=gene,formas=len(target),**extra))
        if not len(keep)or not {'VGF','SCG2'}.issubset(set(f.loc[keep,'gen'])):
            assert label not in ('autores','p70_l2')
            continue
        main=collapse(y,f,keep)
        v=main[['VGF','SCG2']].to_numpy()
        if n is not None:
            common=collapse(x,f,keep)
            for gene in PRI+['VGF','SCG2','SCG3','CCK']:
                if gene not in main:continue
                raw=main[gene].to_numpy()
                paper=common[gene].to_numpy()
                for lab,mat in [('ninguno',np.ones((len(m),1))),('tecnico',vraw.tc(m)),('tecnico_grupos',vraw.full(m)[0])]:
                    g=np.column_stack([raw,paper]);r=g-mat@np.linalg.lstsq(mat,g,rcond=1.e-10)[0]
                    pair.append(dict(analisis=label,eje=gene,ajuste=lab,r=np.corrcoef(r.T)[0,1]))
        for tag,kk in [('todos',[1,2,3,4,5,6]),('inicio',[1,2,3]),('final',[4,5,6])]:
            ix=np.sort(np.concatenate([groups[k]for k in kk]))
            for origin,mat in ([('hoja',main)]if n is None else [('espectros',main),('hoja_mismas',common)]):
                z=vraw.adjust(m.loc[ix],mat.loc[ix],tag+'_'+label)
                z['origen']=origin;z['subgrupo']=tag;z['analisis']=label
                out.append(z)
        if label not in ('autores','p70_l2'):continue
        for g in range(1,7):
            ix=np.setdiff1d(m.index.to_numpy(),groups[g])
            sel=vraw.adjust(m.loc[ix],main.loc[ix,PRI],label)
            sensitivity.append(sel.assign(quitar_lote=g))
        target=keep[f.loc[keep,'gen'].isin(['VGF','SCG2'])]
        for gene in ['VGF','SCG2']:
            cols=target[f.loc[target,'gen'].eq(gene)]
            if len(cols)<2:continue
            u=y[cols]
            for item in PRI:
                sign=(1 if gene=='VGF'else -1)if item==PRI[0]else .5
                q=u.sub(main[gene],axis=0).mul(-sign/(len(cols)-1)).add(main[item],axis=0)
                for term,coef,vec,df in vraw.model(m,q):
                    parts.append(dict(analisis=label,gen=gene,eje=item,term=term,n_formas=len(cols),min_sin_una=coef.min(),max_sin_una=coef.max()))
    obs=pd.concat(out,ignore_index=True)
    mask=obs.contraste.eq('VGF_menos_CCK')&obs.origen.eq('espectros')&obs.escala.eq('todos_p70_l2')
    val=orig[orig.contraste.eq('VGF_CCK')&orig.escala.eq('todos_p70_l2')].set_index('term')
    u=obs[mask].set_index('term')
    assert len(u)==4
    np.testing.assert_allclose(u[['b','ee','li','ls','p']],val.loc[u.index,['b','ee','li','ls','p']],atol=1.e-9)
    obs['holm_total']=holm(obs.p)
    q=obs.contraste.isin(PRI)&obs.subgrupo.eq('todos')&obs.analisis.isin(['autores','p70_l2'])&obs.origen.ne('hoja_mismas')
    obs.loc[q,'holm16']=holm(obs.loc[q,'p'])
    assert q.sum()==16
    return dict(grupos=obs,cobertura=pd.DataFrame(counts),lecturas=pd.DataFrame(pair),lotes=pd.concat(sensitivity,ignore_index=True),formas=pd.DataFrame(parts))
def run(root,output):
    m,x,f,a,b=loadq([root/'fuentes'])
    g,z,_=group_public(m,x,f,matrix(a,b))
    slots=pd.get_dummies(g,dtype=float).drop(columns=['*']).sort_index(axis=1)
    slots/=slots.sum(axis=0)
    link,Q,report=joint_products(z,slots)
    for k in range(10):synthetic(k+100)
    B=axes(basis(g)[['VGF','SCG2','SCG3','CCK','PRE','estructura']])
    ref=pd.read_csv(root/'ref/vf_dentro_puestos.tsv',sep='\t')
    c,v=continuous(z,link,B,ref)
    selected=f.index[f.codigo.isin(g.index)&f.unica&f.gen.isin(['VGF','SCG2','SCG3','CCK','CHGA','CHGB','APP','SST','TAC1'])]
    tables=tech(root,m,x,f,selected)
    tables.update(continuo=c,correlacion=v,identidad=report)
    for name,y in tables.items():emit(output/'res','chsc_'+name,y)
    print(c[c.holm8.notna()][['grupo','termino','eje','r','pendiente','p','holm8']].round(5).to_string(index=False),flush=True)
    print(tables['grupos'][lambda d:d.holm16.notna()&d.term.eq('media')][['analisis','contraste','b','li','ls','p','holm16']].round(6).to_string(index=False),flush=True)
if __name__=='__main__':run(Path(sys.argv[1]),Path(sys.argv[2]))
