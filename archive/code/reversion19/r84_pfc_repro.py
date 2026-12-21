"""Comprobación de las 270 filas de S3 y barrido de todas las clases, sin exportar observaciones individuales."""
from r84_pfc_suma import *
from scipy.stats import false_discovery_control
def pseudobulk(meta,counts,det,d,kind):
    g=meta.loc[meta.ct.eq(kind)if kind in TYPES else meta['sub'].eq(kind)].copy()
    req=g.groupby('pid',sort=True).agg(n=('n','sum'),total=('total','sum'),batch=('batch','first'),Nl=('batch','nunique'))
    assert req.Nl.max()==1 and req.n.min()>0 and req.total.min()>0
    q=d.loc[req.index].join(req)
    k=q.index.get_indexer(g.pid)
    assert k.min()==0 and k.max()==len(q)-1
    def sums(arr):
        z=np.zeros((len(q),arr.shape[1]),np.int64)
        for ix,id0 in zip(g.index.to_numpy(),k,strict=True):z[id0]+=arr[ix]
        return z
    y=sums(counts)
    f=sums(det)
    np.testing.assert_array_equal(y.sum(axis=1),q.total)
    for col in ['mt','rb','doble']:
        q[col]=np.bincount(k,weights=g.n*g[col])/q.n
    q['depth']=q.total/q.n
    return q,y,f
def covars(q,how='lote'):
    a=study_design(q)
    if how=='banco':return a
    z=np.column_stack([a,pd.get_dummies(q.batch,dtype=float,drop_first=True).to_numpy()])
    if how=='lote':return z
    w=np.column_stack([z,np.log(q.n),np.log(q.depth)])
    if how=='profundidad':return w
    if how=='calidad':return np.column_stack([w,q.mt,q.rb,q.doble])
    raise ValueError(how)
def bh(p):
    z=np.asarray(p,float)
    ok=np.isfinite(z)
    r=np.full(len(z),np.nan)
    if ok.any():r[ok]=false_discovery_control(z[ok])
    return r
def independent(x,adj,y,names):
    z=np.c_[x,np.ones(len(y)),adj]
    u,s,vt=np.linalg.svd(z,full_matrices=False)
    rank=(s>s[0]*1.e-10).sum()
    assert rank==15 and len(y)>rank
    beta=np.linalg.lstsq(z,y,rcond=1.e-10)[0]
    resid=y-z@beta
    rss=(resid**2).sum(axis=0)
    se=(rss/(len(x)-rank))**.5*np.linalg.norm(np.linalg.pinv(z,rcond=1.e-10)[0])
    ss=((y-y.mean(axis=0))**2).sum(0)
    return beta[0],se,1.-rss/ss
def variants(count,total):
    raw=count.astype(float);dep=total.astype(float).to_numpy()[:,None]
    yield 'doble',raw*1.e6/dep
    yield 'float_final',(raw*1.e6/dep).astype(np.float32).astype(float)
    y=raw.astype(np.float32);u=dep.astype(np.float32)
    yield 'float_divide',(y/u*np.float32(1.e6)).astype(float)
    yield 'float_separa',(y/(u/np.float32(1.e6))).astype(float)
    yield 'float_producto',(y*(np.float32(1.e6)/u)).astype(float)
    yield 'float_numerador',(y*np.float32(1.e6)/u).astype(float)
def reference(d,meta,names,count,det,truth):
    out=[]
    assert len(truth)==270 and not truth.duplicated(['cell_type','gene']).any()
    for typ,grp in truth.groupby('cell_type'):
        q,y,f=pseudobulk(meta,count,det,d,typ)
        ix=names.get_indexer(grp.gene)
        assert ix.min()>=0 and len(np.unique(ix))==len(grp)
        z=covars(q)
        for how,repl in variants(y[:,ix],q.total):
            r=regress(q.Age,repl,z)
            assert r is not None and r['predictores']==14
            a,b,c=independent(q.Age.to_numpy(),z,repl,grp.gene.tolist())
            for x1,x2 in [(a,r['beta']),(b,r['se']),(c,r['r2'])]:np.testing.assert_allclose(x1,x2,atol=2.e-10,rtol=2.e-10)
            r['dif_logp']=np.log(r['p_clasica'])-np.log(grp.p_value.to_numpy())
            for j,g in enumerate(grp.itertuples()):
                item=dict(tipo=typ,gen=g.gene,escala=how,n=len(q),lotes=q.batch.nunique(),rango=1+r['predictores'],df=r['df'],
                      original=g.slope,error_original=g.standard_error,r2_original=g.r_squared,p_original=g.p_value,bh_original=g.p_value_bh,
                      beta=r['beta'][j],se=r['se'][j],r2=r['r2'][j],p=r['p_clasica'][j],hc3=r['hc3'][j],p_hc3=r['p'][j],
                      e_beta=abs(r['beta'][j]-g.slope),e_se=abs(r['se'][j]-g.standard_error),e_r2=abs(r['r2'][j]-g.r_squared),
                      e_adj=abs(r['r2adj'][j]-g.adjusted_r_squared),e_logp=abs(r['dif_logp'][j]),
                      e_relbeta=abs(r['beta'][j]/g.slope-1.),e_relse=abs(r['se'][j]/g.standard_error-1.))
                item['coincide']=max(item[k]for k in ['e_beta','e_se','e_r2'])<1.e-6
                item['mismo_signo']=item['beta']*item['original']>0
                out.append(item)
        print(typ,len(q),len(grp),flush=True)
    t=pd.DataFrame(out)
    g=[]
    for how,z in t.groupby('escala'):
        for typ,mask in [('todos',z.tipo.notna()),('fuera_InN',z.tipo.ne('InN'))]+[(k,z.tipo.eq(k))for k in TYPES]:
            h=z[mask]
            g.append(dict(tipo=typ,escala=how,filas=len(h),iguales=h.coincide.sum(),signo=h.mismo_signo.sum(),
                **{'max_'+s:h[s].max()for s in ('e_beta','e_se','e_r2','e_adj','e_logp','e_relbeta','e_relse')}))
    return t,pd.DataFrame(g)
def loadt(root):
    t=pd.read_excel(root/list(INDEX)[2],sheet_name='Significant Genes',engine='calamine')
    peaks=pd.read_excel(root/list(INDEX)[2],sheet_name='Significant Peaks',engine='calamine')
    return t,peaks
def exact_atac(root,peaks):
    w=load_private(root,'pfc_frecuencias')
    assert len(w)==521217 and w.pico.is_unique
    z=[]
    for c,block in w.groupby('chr',observed=True):
        if pd.isna(c):continue
        part=peaks[peaks.peak.str.startswith(str(c)+':')]
        for v in part.itertuples():
            l,h=map(int,v.peak.split(':')[1].split('-'))
            t=block[(block.lo<h)&(block.hi>l)].copy()
            k=np.maximum(0,np.minimum(t.hi,h)-np.maximum(t.lo,l)).sum()
            t['lo']=np.maximum(t.lo,l);t['hi']=np.minimum(t.hi,h)
            n=combined_width(t)
            assert 0<=n<=min(k,h-l)
            z.append(dict(tipo=v.cell_type,pico=v.peak,bases=h-l,exacto=v.peak in set(t.pico),n_solapan=len(t),recuperadas=n,fraccion=n/(h-l)))
    a=pd.DataFrame(z)
    assert len(a)==len(peaks)==555 and not a.exacto.any()
    return a
def main(root):
    unit_age()
    t,peaks=loadt(root)
    meta,names,cnt,det=readpacked(root)
    d=demographics(root)
    x,y=reference(d,meta,names,cnt,det,t)
    emit(root/'res','pfc_repro_270',x)
    emit(root/'res','pfc_repro_escalas',y)
    print(y[y.tipo.eq('fuera_InN')].to_string(index=False),flush=True)
    z=exact_atac(root,peaks)
    emit(root/'res','pfc_repro_555',z)
    print('ATAC exactos',z.exacto.sum(),'alguno',z.n_solapan.gt(0).sum(),'todo',z.fraccion.eq(1).sum(),flush=True)
if __name__=='__main__':main(Path(sys.argv[1]))
