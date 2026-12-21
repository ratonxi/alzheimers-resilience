"""Lectura por bloques de las matrices públicas de corteza prefrontal. Todo registro individual queda en local."""
from r84_ejes import *
MARKERS='SST VGF RUNX2 RAB3B NRXN3 NRN1 SCG2 SCG3 FOS EGR1 FOSB JUNB ARC BDNF NPAS4 CREB1 BACH1 BAG3 HSPA1A HSPA1B MALAT1 GAPDH RBFOX3 PVALB VIP LAMP5 CCK TTR HES4 RPH3A SYT1 SYP NPTX2 GAD1 GAD2 SLC32A1 SLC17A7 IGF1R NR4A3'.split()
def reference_genes(root):
    t=pd.read_csv(root/'res/r84_sea_control_seleccion.tsv',sep='\t',low_memory=False)
    g=t[(t.region=='DFC')&t.tipo.isin(['Sst','Pvalb','Vip','Lamp5'])&(t.posicion<=100)]
    require(len(g)==800,'Panel de Seattle')
    return g.copy()
def basic(root,mode):
    f=root/KEYS[mode]
    tag=pd.read_csv(root/f'res/r84_pfc_ejes_{mode}.tsv',sep='\t')
    require(f.stat().st_size==INDEX[KEYS[mode]][0]and sha(f)==tag.origen.iat[0],'Cambio de matriz')
    a=load_private(root,'pfc_ejes_'+mode)
    good=a.ct.eq('InN').to_numpy()
    a['inner']=np.where(good,np.cumsum(good)-1,-1).astype(np.int32)
    return f,a,good
def selected(x,index,columns):
    if not len(index):return np.empty((0,len(columns)),dtype=x.data.dtype)
    return x[index,:][:,columns].toarray()
def quantity(x):
    return np.diff(x.indptr).astype(np.int32),row_sums(x)
def lookup_rna(root,names):
    refs=reference_genes(root)
    s3=load_features(root,'rna')
    v=MARKERS+sorted(set(refs.gen).union(s3)-set(MARKERS))
    require(len(v)==len(set(v)),'Panel duplicado')
    q=pd.DataFrame({'gen':v,'presente':np.isin(v,names),'s3':np.isin(v,s3),'marcador':np.isin(v,MARKERS)})
    emit(root/'res','pfc_genes',q)
    genes=[k for k in v if k in names]
    require(set(['VGF','RUNX2','SST','GAD1','GAD2']).issubset(genes),'Dianas')
    return genes,[k for k in s3 if k in names]
def audit_saved(t,root,kind):
    h=h5py.File(root/RNA,'r',rdcc_nbytes=4<<20)
    try:
        g=h[kind]
        names=pd.Index(getstr(h['raw/var/_index' if kind=='raw/X'else'var/_index']))
        raw_genes=[k for k in load_features(root,'rna')if k in names]
        require(set(['VGF','RUNX2','SST']).issubset(raw_genes),'Matriz flotante')
        ix=names.get_indexer(raw_genes)
        a=load_private(root,'pfc_ejes_rna')
        good=a.ct.eq('InN').to_numpy()
        require(np.array_equal(a.fila.values[good],t.fila.values),'Orden de ARN')
        look=np.where(good,np.cumsum(good)-1,-1)
        vals=np.empty((good.sum(),len(ix)),np.float32)
        sampled=np.full(len(good),np.nan)
        detected=np.zeros(len(good),np.int32)
        mark=watch()
        for i,j,x in matrix_blocks(g,3500):
            k=np.flatnonzero(good[i:j])
            vals[look[i:j][k]]=selected(x,k,ix)
            detected[i:j],sampled[i:j]=quantity(x)
            mark('raw/X',j)
        raw_table=t[['fila','pid']].copy()
        counts=t[raw_genes].to_numpy(dtype=np.float64)
        u=t.U.to_numpy(dtype=np.float64)
        require(np.min(u)>0,'UMI')
        supp=counts>0
        row=dict(n=len(t),positivos=int(supp.sum()),genes=len(raw_genes),diferencias_soporte=int(np.count_nonzero(supp!=(vals>0))),
                 nucleos_soporte_distinto=int(np.count_nonzero(np.any(supp!=(vals>0),1))),mediana_suma=float(np.median(sampled)),
                 iguales_genes=int(np.sum(detected[good]==t.G.to_numpy())))
        for key,b in [('cuentas',counts),('log1p',np.log1p(counts)),('log1p10k',np.log1p(counts*1.e4/u[:,None])),
                     ('log1p1m',np.log1p(counts*1.e6/u[:,None]))]:
            err=np.abs(vals[supp]-b[supp])
            row[key+'_max']=np.max(err)
            row[key+'_mediana']=np.median(err)
            row[key+'_cerca']=np.mean(err<1.e-5)
        for k,pos in zip(raw_genes,range(len(raw_genes))):raw_table[k]=vals[:,pos]
        row['local_sha256']=store_private(raw_table,root,'pfc_flotante')
        emit(root/'res','pfc_flotante',[row])
        print({k:v for k,v in row.items()if k!='local_sha256'},flush=True)
    finally:h.close()
def capture_rna(root):
    file,a,good=basic(root,'rna')
    print('Leyendo X de ARN',flush=True)
    with h5py.File(file,'r',rdcc_nbytes=8<<20)as h:
        names=pd.Index(getstr(h['var/_index']))
        genes,s3=lookup_rna(root,names)
        ix=names.get_indexer(genes)
        counts=np.empty((NINN,len(ix)),np.uint16)
        u=np.zeros(len(a),np.int64);div=np.zeros(len(a),np.int32)
        marks=[k for k in MARKERS if k in names]
        panel=np.empty((len(a),len(marks)),np.uint16)
        mm=names.get_indexer(marks)
        slot=a.inner.values
        watch0=watch()
        for i,j,x in matrix_blocks(h['X'],4200):
            rows=np.flatnonzero(good[i:j])
            g,total=quantity(x)
            require(np.all(total==np.floor(total))and np.max(x.data)<65536,'Cuentas ARN')
            u[i:j]=total.astype('int64');div[i:j]=g
            counts[slot[i:j][rows]]=selected(x,rows,ix)
            panel[i:j]=x[:,mm].toarray()
            watch0('ARN',j)
    np.testing.assert_array_equal(counts[:,pd.Index(genes).get_indexer(marks)],panel[good])
    a['U']=u;a['G']=div
    row=dict(n=len(a),inn=good.sum(),genes=len(genes),s3=len(s3),umi=u.sum(),genes_totales=div.sum(),
             sin_umi=int((u==0).sum()),umi_distintas=int((a.U_reportadas!=u).sum()),g_distintas=int((a.G_reportados!=div).sum()),
             mayor_dif_u=np.max(np.abs(a.U_reportadas-u)),mayor_dif_g=np.max(np.abs(a.G_reportados-div)),
             mediana_umi_InN=np.median(u[good]),min_umi_InN=u[good].min(),mediana_g_InN=np.median(div[good]))
    print(row,flush=True)
    t=pd.concat([a.loc[good].reset_index(drop=True),pd.DataFrame(counts,columns=genes)],axis=1)
    require(not t.columns.duplicated().any()and len(t)==NINN and np.array_equal(t.inner,np.arange(NINN)),'Censo')
    row['local_sha256']=store_private(t,root,'pfc_arn')
    allct=pd.concat([a[['fila','pid','ct','sub','U','G']].reset_index(drop=True),pd.DataFrame(panel,columns=marks)],axis=1)
    allinfo=dict(n=len(allct),local_sha256=store_private(allct,root,'pfc_otras'))
    emit(root/'res','pfc_otras',[allinfo]);emit(root/'res','pfc_arn',[row])
def profiles(root):
    t=load_private(root,'pfc_ejes_atac')
    good=t.ct.eq('InN').to_numpy()
    return t,good
def combined_width(t):
    if t.empty:return 0
    total=0;last=0
    for v in t.sort_values('lo').itertuples():
        total+=max(0,int(v.hi)-max(last,int(v.lo)))
        last=max(last,int(v.hi))
    return total
def indexset(p):
    exact=p.index[p.pico.eq(PEAK)].to_numpy()
    overlap=p.index[p.solape.gt(0)].to_numpy()
    tss=p.index[p.tss].to_numpy()
    target=exact if len(exact)else overlap
    return exact,overlap,tss,target
def scan_atac(root):
    file,a,good=basic(root,'atac')
    stamp=watch()
    with h5py.File(file,'r',rdcc_nbytes=6<<20)as h:
        names=pd.Index(getstr(h['var/_index']))
        p=coordinates(names)
        exact,over,tss,target=indexset(p)
        n=len(names)
        hits=np.zeros(n,np.int64);umi=np.zeros(n,np.float64)
        hit_t=0;hit_o=0;hit_i=0
        all_t=np.zeros(len(a),np.int64);all_g=np.zeros(len(a),np.int32)
        top=0
        for i,j,x in matrix_blocks(h['X'],3600):
            count,total=quantity(x)
            require((total==np.floor(total)).all()and x.data.max()<65536,'Cuentas ATAC')
            all_t[i:j]=total.astype('int64');all_g[i:j]=count
            top=max(top,int(x.data.max()))
            b=x[good[i:j],:]
            hits+=np.bincount(b.indices,minlength=n)
            umi+=np.bincount(b.indices,weights=b.data,minlength=n)
            if len(target):hit_t+=np.count_nonzero(np.diff(b[:,target].indptr))
            if len(tss):hit_i+=np.count_nonzero(np.diff(b[:,tss].indptr))
            if len(over):hit_o+=np.count_nonzero(np.diff(b[:,over].indptr))
            stamp('ATAC frecuencias',j)
    require(np.max(hits)<=NINN and hits.sum()==all_g[good].sum(),'Soporte')
    require(umi.sum()==all_t[good].sum()and np.all(umi>=hits),'Fragmentos')
    p['n']=hits;p['suma']=umi.astype('int64')
    a['picos']=all_g;a['cuenta']=all_t
    info=dict(n=len(a),inn=good.sum(),sin_cuentas=int((all_t==0).sum()),picos=len(p),valores_positivos=all_g.sum(),
         picos_inn=hits.sum(),total_inn=umi.sum(),max_cuenta=top,mediana_picos_inn=np.median(all_g[good]),
         mediana_cuenta_inn=np.median(all_t[good]),igual_a_unicos=int(np.sum(a.fr==all_t)),
         igual_a_cis=int(np.sum(a.cis==all_t)),coinciden_ambos=int(np.sum(a.cis==a.fr)),con_fr=int(a.fr.gt(0).sum()),
         con_cis=int(a.cis.gt(0).sum()),longitud_objetivo=RIGHT-LEFT,inicio=START,
         exactos=len(exact),picos_solape=len(over),picos_inicio=len(tss),universo=combined_width(p.loc[over]),
         interseccion=combined_width(p.loc[over].assign(lo=lambda q:q.lo.clip(lower=LEFT),hi=lambda q:q.hi.clip(upper=RIGHT))),
         positivos_union=hit_o,positivos_inicio=hit_i,positivos_prueba=hit_t)
    print(info,flush=True)
    loc=store_private(a,root,'pfc_qc_atac')
    info['local_sha256']=loc
    emit(root/'res','pfc_qc_atac',[info])
    saved=store_private(p,root,'pfc_frecuencias')
    emit(root/'res','pfc_frecuencias',[dict(picos=len(p),positivos=hits.sum(),local_sha256=saved)])
def choose_atac(root,p):
    qc=pd.read_csv(root/'res/r84_pfc_qc_atac.tsv',sep='\t').iloc[0]
    exact,over,tss,target=indexset(p)
    left=p[(p['chr']=='chr7')&(p.hi<=LEFT)&(p.hi>LEFT-30000)].nlargest(2,'hi')
    right=p[(p['chr']=='chr7')&(p.lo>=RIGHT)&(p.lo<RIGHT+30000)].nsmallest(2,'lo')
    broad=p.loc[p.amplia.gt(0)&p.solape.eq(0)]
    public=load_features(root,'atac')
    hit=p.loc[p.pico.isin(public)]
    parts=[left.index,right.index,broad.index,p.index[over],p.index[tss],hit.index]
    lookup={}
    for key,idx in zip(['izquierda','derecha','resto_amplio','solape','tss','s3'],parts):
        lookup[key]=p.index.isin(idx)
    z=p.copy()
    for k,j in lookup.items():z[k]=j
    z['objetivo']=p.index.isin(target)
    z['control']=False
    z['distancia']=np.nan
    if len(target):
        width=combined_width(p.loc[target])
        freq=qc.positivos_prueba
        pool=p.loc[p['chr'].ne('chr7')&p.n.gt(0)&p['chr'].str.fullmatch(r'chr[1-9][0-9]?')].copy()
        pool['distancia']=np.hypot(np.log2(pool.bp/width),np.log2((pool.n+.5)/(freq+.5)))
        ctl=pool.sort_values(['distancia','pico'],kind='stable').iloc[:50]
        require(len(ctl)==50 and not ctl.index.isin(target).any(),'Controles')
        z.loc[ctl.index,'control']=True;z.loc[ctl.index,'distancia']=ctl.distancia
    keep=z[['objetivo','control',*lookup]].any(axis=1)
    sheet=z.loc[keep].copy()
    sheet['columna']=['p'+str(j).zfill(3)for j in range(len(sheet))]
    require(sheet.columna.is_unique and sheet.pico.is_unique,'Anotaciones')
    return sheet
def capture_atac(root):
    a=load_private(root,'pfc_qc_atac')
    good=a.ct.eq('InN').to_numpy()
    p=load_private(root,'pfc_frecuencias')
    sheet=choose_atac(root,p)
    emit(root/'res','pfc_seleccion_atac',sheet)
    idx=sheet.index.to_numpy()
    slot=a.inner.values
    vals=np.empty((NINN,len(idx)),np.uint16)
    stamp=watch()
    with h5py.File(root/ATAC,'r',rdcc_nbytes=6<<20)as h:
        require(np.array_equal(getstr(h['var/_index']),p.pico.to_numpy()),'Filas de picos')
        for i,j,x in matrix_blocks(h['X'],3600):
            g,u=quantity(x)
            require(np.array_equal(a.picos.values[i:j],g)and np.array_equal(a.cuenta.values[i:j],u),'Repetición')
            rows=np.flatnonzero(good[i:j])
            vals[slot[i:j][rows]]=selected(x,rows,idx)
            stamp('ATAC relectura',j)
    np.testing.assert_array_equal(vals.sum(axis=0),sheet.suma.to_numpy())
    np.testing.assert_array_equal((vals>0).sum(axis=0),sheet.n.to_numpy())
    t=pd.concat([a.loc[good].reset_index(drop=True),pd.DataFrame(vals,columns=sheet.columna.to_list())],axis=1)
    out={}
    for key in ['objetivo','tss','solape','izquierda','derecha','resto_amplio','control']:
        g=sheet.loc[sheet[key],'columna']
        if not len(g):continue
        n=t[g].sum(axis=1)
        t['suma_'+key]=n
        t['abre_'+key]=n.gt(0)
        out[key+'_positivos']=n.gt(0).sum()
    out.update(inn=len(t),picos=len(sheet),local_sha256=store_private(t,root,'pfc_atac'))
    emit(root/'res','pfc_atac',[out])
def run(root,actions):
    for action in actions:
        if action=='rna':capture_rna(root)
        elif action=='raw':audit_saved(load_private(root,'pfc_arn'),root,'raw/X')
        elif action=='atac_frecuencia':scan_atac(root)
        elif action=='atac_ventana':capture_atac(root)
        else:raise ValueError(action)
if __name__=='__main__':run(Path(sys.argv[1]),sys.argv[2:])
