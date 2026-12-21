"""Cobertura de la comparación prefrontal de ventanas del 18."""
from r84_pfc_repro import *
from r84_liu_modelo import layout,M18
TAG18=['ATP8B1','NEDD4L','SEC11C','CCBE1','LMAN1','FECH','ONECUT2','MALT1','WDR7','ZNF532','TXNL1','ST8SIA3','NARS','ATP8B1-AS1','NARS1']
def locate(root):
    q=load_private(root,'pfc_frecuencias')
    s,pr,u,v=layout()
    assert len(q)==521217 and q.pico.is_unique
    z=q[q.chr.eq('chr18')].copy()
    rows=[]
    for site,point in M18.items():
        key=site if site in pr else 'vecina_'+site
        w=s[s.columna.eq(pr[key])].iloc[0]
        y=z.copy()
        y['dist']=np.maximum(0,np.maximum(y.lo-(point-1),point-y.hi))
        y['hit']=y.lo.lt(point)&y.hi.ge(point)
        y['center']=(y.lo+y.hi-w.lo-w.hi).abs()
        y['sol']=np.maximum(0,np.minimum(y.hi,w.hi)-np.maximum(y.lo,w.lo))
        for cat,b in [('exacta',y[y.hit]),('interseccion',y[y.sol.gt(0)]),('cercana',y)]:
            k=b.sort_values(['dist','center','lo']if cat=='cercana'else ['sol','center','lo'],ascending=[cat=='cercana',True,True]).head(1)
            out=dict(rs=site,posicion=point,referencia=key,desde=w.lo,hasta=w.hi,modo=cat,total=len(b))
            if len(k):
                h=k.iloc[0]
                out.update(pico=h.pico,fila=k.index[0],lo=h.lo,hi=h.hi,solape=h.sol,distancia=h.dist,contiene=h.hit,indicador_inn=h.n,
                           uno_menos=(h.lo<point-1 and h.hi>=point-1),uno_mas=(h.lo<point+1 and h.hi>=point+1))
            rows.append(out)
    return pd.DataFrame(rows)
def counts(root):
    a=load_private(root,'pfc_ejes_rna')
    q=load_private(root,'pfc_qc_atac')
    t=q.set_index('fila').loc[a.fila]
    for k in ['pid','ct','sub']:np.testing.assert_array_equal(a[k].to_numpy(),t[k].to_numpy())
    with h5py.File(root/RNA,'r')as f:
        names=pd.Index(getstr(f['var/_index']))
        valid=[x for x in TAG18 if x in names]
        assert len(names)==38606 and set(TAG18[:3])<=set(valid)
        pos=names.get_indexer(valid)
        sel=a.ct.eq('ExN').to_numpy()
        info=a.loc[sel].copy().reset_index(drop=True)
        for k in ['picos','cuenta','fr','cis']:info[k]=t[k].to_numpy()[sel]
        assert not info.fila.duplicated().any()
        print('ExN',len(info),info.pid.nunique(),info['sub'].value_counts().to_dict(),flush=True)
        z=np.empty((len(info),len(valid)),np.uint16)
        n=0
        clock=watch()
        for i,j,x in matrix_blocks(f['X'],5000):
            ids=np.flatnonzero(sel[i:j])
            y=selected(x,ids,pos)
            assert y.dtype.kind in 'iu' and (not len(y)or y.max()<65536)
            z[n:n+len(ids)]=y;n+=len(ids)
            clock('Prefrontal ExN',j)
    assert n==373139
    # Verificación independiente por las sumas ya calculadas para S3.
    m,nm,cnt,det=readpacked(root)
    b=m.loc[m.ct.eq('ExN')]
    ion=nm.get_indexer(valid)
    for (typ,code),r in info.groupby(['sub','pid'],observed=True):
        ind=b.index[(b['sub']==typ)&b.pid.eq(code)].item()
        np.testing.assert_array_equal(z[r.index].sum(0),cnt[ind,ion])
        np.testing.assert_array_equal((z[r.index]>0).sum(0),det[ind,ion])
    for j,k in enumerate(valid):info[k]=z[:,j]
    f=store_private(info,root,'pfc_18_arn')
    emit(root/'res','pfc_18_arn',[dict(n=len(info),genes=len(valid),local_sha256=f)])
    print('Guardado',len(info),len(valid),f,flush=True)
if __name__=='__main__':
    root=Path(sys.argv[1])
    y=locate(root)
    emit(root/'res','pfc_18_cobertura',y)
    print(y[['rs','modo','total','pico','solape','distancia','contiene']].to_string(index=False),flush=True)
    if 'rna'in sys.argv:counts(root)
