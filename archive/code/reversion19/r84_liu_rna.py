"""Matriz procesada de ARN de Liu. Validar escala y medir soporte sin inventar ceros."""
from r84_liu_lectura import *
from r84_liu import table
from r84_gen_control import GENES
def names_in(h):
    x=obs(h['var'],'_index');genes=np.array(x).astype('U')
    assert len(genes)==36601
    print('Símbolos',len(set(genes)),sum(np.isin(genes,GENES)),flush=True)
    full=set(table('liu_lista').gen)
    extras=['ATP8B1-AS1','NARS1','NARS','ONECUT2','CCBE1','FECH','LMAN1','MALT1','SEC11C','ST8SIA3','TXNL1','WDR7','ZNF532',
           'DSCAM','ASTN2','VCAN','RORA','CLU','BCAM','CTSB','JAZF1','APOE','TMEM106B','BACE1','APP','MAPT','SNCA','CPLX1','DOC2A','GADL1','CALB1','CALB2',
           'SARM1','NAMPT','NMNAT1','NMNAT2','NMNAT3','WWC1','GABBR1','RIMS1','RIMS2','UNC13A','RAB3A','RAPGEF4','RAB27A','BDNF','PLP1','DCC','LPAR1','SNAP25','RORB','CUX2','GRIA1','GRIA2','NEDD4','NPTX1','NPTXR','GABBR1','GABBR2','GABRA1','GABRA5',
           'SSTR2','KCNJ3','KCNJ6','KCNJ9','KCNJ5','DLG4','SYT7','SCG5','CHGA','CHGB','PCSK1','PCSK2','HTR4','SULF1',
           'CA8','MAFB','ATP8A1','ATP8B2','ATP8B3','ATP8B4','CDC50A','TMEM30A','TMEM30B','SATB2','CTGF','CPLX3',
           'SNCG','B2M','GAD1','GAD2','SLC17A7','SLC17A6','PENK','NPY','PAM','NEUROD6','CAMK2A','MEF2C','YWHAZ','SLC12A5']
    ref=table('sea_control_seleccion')
    refs=set(ref[ref.region.eq('DFC')&ref.posicion.le(100)].gen)
    names=sorted(full|set(extras)|refs)
    support=[]
    for g in names:
        w=np.flatnonzero(genes==g)
        support.append(dict(gen=g,catalogo=g in full,control=g in refs,extra=g in extras,n=len(w),fila0=w[0]if len(w)==1 else -1))
    u=pd.DataFrame(support)
    assert u[u.gen.isin(['VGF','SCG2','RUNX2'])].n.eq(1).all()
    return u
def rna():
    with h5py.File(DB/'02.h5ad','r',rdcc_nbytes=6<<20)as h:
        q=names_in(h)
        emit(OUT,'liu_cobertura_arn',q)
        d=obs_table(h,'RNA')
        assert len(d)==2263395
        use=q[q.fila0.ge(0)];idx=use.fila0.to_numpy(dtype=np.int64)
        print('ARN, forma',len(d),len(idx),len(idx)*len(d)*4,'bytes',flush=True)
        assert len(idx)<1100
        data,row,u,g,freq=read_species(h,idx,True,3000)
        orig=d.total_counts.to_numpy(float)
        k=d.n_genes_by_counts.to_numpy(float)
        d['suma_ARN']=u;d['genes']=g
        row.update(igual_suma=int(np.isclose(orig,u,atol=.01,rtol=0).sum()),igual_genes=int((g==k).sum()),
            mediana=np.median(u),mediana_observada=np.median(orig),mediana_relativa=np.median(u/np.maximum(orig,.1)),
            p05=np.quantile(u,.05),p95=np.quantile(u,.95),min_suma=u.min(),max_suma=u.max())
        print('Nivel',row,flush=True)
        emit(OUT,'liu_arn_medidas',[row])
        can16=data.max()<65536 and data.min()>=0 and row['no_enteros']==0
        if can16:data=data.astype(np.uint16)
        np.testing.assert_array_equal((data>0).sum(axis=0),freq[idx])
        safe_parquet(DB/'rna.parquet',pd.concat([d,pd.DataFrame(data,columns=use.gen)],axis=1))
        print('Matriz de ARN comprobada',flush=True)
if __name__=='__main__':rna()
