"""Vinculo de núcleos públicos SEA-AD con ARN y ATAC de diciembre. Solo los agregados se exportan."""
from r84_sea_celulas import *
from r84_captura import coordinates,indexset,combined_width,store_private,load_private,LEFT,RIGHT,BROAD,START
ATTR=dict(key='sample_id',person='Donor ID',r='Brain Region',cl='Subclass',assay='method',
          sub='Supertype',load='load_name',batch='batch_vendor_name',atacfail='experiment_component_failed',
          f='Number of fragments',picos='Number of detected peaks',used='Used in ATAC analysis')
def linked(root,h,cl):
    t=pd.DataFrame({k:meta(h,j)for k,j in ATTR.items()})
    require(t.key.notna().all() and t.key.is_unique and t.cl.eq(cl).all(),'Ejes')
    t['j']=np.arange(len(t))
    d=retrieve(root,cl,[k for k in COLS if k!='person']+['pid']+ACT)
    d['i']=np.arange(len(d))
    people=clin()['Donor ID']
    t['pid']=pd.Index(sorted(people)).get_indexer(t.person)
    require(min(t.pid)>=0,'Persona del estudio')
    counts=np.diff(h['X/indptr'][:])
    np.testing.assert_array_equal(t.picos,counts)
    require((t.picos>0).all() and(t.f>0).all()and t.used.notna().all()and t.atacfail.notna().all(),'Controles de calidad')
    keys=['pid','r','sub','cl','assay','load','batch']
    m=d.merge(t,on='key',validate='1:1',how='inner',sort=False,suffixes=('','_b'))
    require(m.i.is_monotonic_increasing and m.j.is_unique,'Vínculo')
    info=dict(tipo=cl,atac=len(t),rna=len(d),enlazados=len(m),con_uso=t.used.sum(),fallos=t.atacfail.sum(),con_uso_en_pares=m.used.sum())
    for col in keys:
        same=m[col].astype(str).to_numpy()==m[col+'_b'].astype(str).to_numpy()
        info['coinciden_'+col]=int(same.sum())
    print(info,flush=True)
    require(all(info['coinciden_'+col]==len(m)for col in ['pid','r','sub','cl']),'Revisar muestra o anotación')
    m['limpio']=(~m.failure)&(~m.atacfail)
    m['seleccion']=m.u.between(4000,35000)&m.g.ge(1500)&m.f.ge(5000)
    m['principal']=m.seleccion&m.limpio
    if cl=='Sst':
        a=m[m.seleccion]
        require(len(a)==27746 and len(m)==45982,'Soporte anterior')
        p=root.parent/'r75/sst_todos/local_todos.parquet'
        if p.exists():
            ref=pd.read_parquet(p).set_index('j').loc[a.j].reset_index()
            for u,v in [('i','i'),('j','j'),('person','pid'),('f','f'),('picos','picos'),('genes','g'),('u','u'),('u_VGF','VGF'),('u_SST','SST')]:
                np.testing.assert_array_equal(ref[u],a[v],err_msg=u)
            info['previos']=len(ref)
    info.update(limpios=m.limpio.sum(),seleccion=m.seleccion.sum(),principal=m.principal.sum(),
                personas=m.loc[m.principal,'pid'].nunique(),sin_uso=(~m.used&m.principal).sum())
    return m.drop(columns=['person','key','pid_b','sub_b','r_b','cl_b']),info
def peaks(region):
    c=region
    exact,over,start,base=indexset(c)
    broad=c.index[(c['chr']=='chr7')&(c.lo.ge(BROAD[0]))&(c.hi.le(BROAD[1]))&c.solape.eq(0)]
    left=c[(c['chr']=='chr7')&c.hi.le(LEFT)&c.hi.gt(LEFT-30000)].nlargest(2,'hi').index
    right=c[(c['chr']=='chr7')&c.lo.ge(RIGHT)&c.lo.lt(RIGHT+30000)].nsmallest(2,'lo').index
    groups=dict(objetivo=base,tss_idx=start,amplio=broad,izquierda=left,derecha=right)
    length=combined_width(c.loc[base])
    within=combined_width(c.loc[base].assign(lo=lambda q:q.lo.clip(lower=LEFT),hi=lambda q:q.hi.clip(upper=RIGHT)))
    return groups,dict(exactos=len(exact),toca=len(over),cubre_inicio=len(start),en_resto=len(broad),izquierda=len(left),derecha=len(right),
              inicio=START,longitud=length,bases=within,por_medir=RIGHT-LEFT-within,adicional=length-within)
def clip_controls(p,g,n):
    tar=g['objetivo']
    keep=p.copy()
    for col,idx in g.items():keep[col]=keep.index.isin(idx)
    keep['control']=False
    keep['distancia']=np.nan
    if len(tar):
        width=combined_width(p.loc[tar])
        pool=p[(p['chr']!='chr7')&p['chr'].str.fullmatch(r'chr[1-9][0-9]?')&p.n.gt(0)].copy()
        pool['distancia']=np.hypot(np.log2(pool.bp/width),np.log2((pool.n+.5)/(n+.5)))
        ctl=pool.sort_values(['distancia','pico'],kind='stable').iloc[:50]
        require(len(ctl)==50 and ctl.pico.is_unique,'Referencia')
        keep.loc[ctl.index,'control']=True;keep.loc[ctl.index,'distancia']=ctl.distancia
    sel=keep.loc[keep[[*g,'control']].any(axis=1)].copy()
    sel['columna']=['p'+str(j).zfill(3)for j in range(len(sel))]
    return sel

def read_region(root,cl):
    code=cl+'_ATAC'
    file=src(root,code)
    print('Verificando',code,flush=True)
    identity=validate(code,file)
    with h5py.File(file,'r',rdcc_nbytes=6<<20)as h:
        names=pd.Index(h['var/_index'].asstr()[:])
        require(names.is_unique,'Coordenadas repetidas')
        p=coordinates(names)
        groups,ranges=peaks(p)
        print(cl,ranges,flush=True)
        data,info=linked(root,h,cl)
        print(cl,'Núcleos',len(data),'principal',data.principal.sum(),flush=True)
        n,k=h['X'].attrs['shape']
        require(k==len(names)and n==info['atac'],'Ejes')
        hit=np.zeros(k,np.int64);counts=np.zeros(k,np.int64);nucleus=np.zeros(n,bool)
        nucleus[data.j[data.principal]]=True
        nt=0;top=0;ann=groups['objetivo']
        watch=time.monotonic()
        for i in range(0,n,1600):
            j=min(n,i+1600)
            x=matrix(h,'X',i,j)
            require(x.has_canonical_format and np.isfinite(x.data).all() and (x.data>0).all() and (x.data==np.floor(x.data)).all(),'Cuentas')
            z=x[nucleus[i:j]]
            hit+=np.bincount(z.indices,minlength=k)
            counts+=np.bincount(z.indices,weights=z.data,minlength=k).astype('int64')
            top=max(top,int(x.data.max()))
            if len(ann):nt+=int((np.diff(z[:,ann].indptr)>0).sum())
            if time.monotonic()-watch>65 or j==n:
                print(cl,'Frecuencias',j,flush=True);watch=time.monotonic()
        require(hit.sum()==data.loc[data.principal,'picos'].sum()and top<65536,'N.º de picos')
        p['n']=hit;p['suma']=counts
        cols=clip_controls(p,groups,nt)
        cc=cols.index.to_numpy()
        valid=data.j.to_numpy()
        pos=np.full(n,-1,dtype=int);pos[valid]=np.arange(len(valid))
        panel=np.zeros((len(data),len(cc)),np.uint16)
        done=np.zeros(len(data),bool)
        for i in range(0,n,1600):
            j=min(n,i+1600)
            rows=np.flatnonzero(pos[i:j]>=0)
            if not len(rows):continue
            x=matrix(h,'X',i,j)
            out=pos[i:j][rows]
            require(not done[out].any(),'Duplicado')
            panel[out]=x[rows][:,cc].toarray()
            done[out]=True
            if time.monotonic()-watch>65 or j==n:
                print(cl,'Lectura',j,flush=True);watch=time.monotonic()
        require(done.all(),'Núcleo omitido')
    np.testing.assert_array_equal((panel[data.principal]>0).sum(axis=0),cols.n)
    np.testing.assert_array_equal(panel[data.principal].sum(axis=0),cols.suma)
    table=pd.concat([data.reset_index(drop=True),pd.DataFrame(panel,columns=cols.columna.to_list())],axis=1)
    for name in groups:
        subset=cols.loc[cols[name],'columna']
        if not len(subset):continue
        table[name]=table[subset].sum(axis=1)
    if len(ann):require(int(((table.objetivo>0)&table.principal).sum())==nt,'Total')
    if cl=='Sst':
        q=table[table.seleccion]
        prev=root.parent/'r75/sst_todos/local_todos.parquet'
        if prev.exists():
            u=pd.read_parquet(prev).set_index('j').loc[q.j]
            np.testing.assert_array_equal(q.objetivo,u.s_VGF)
            info['previos_VGF']=len(u)
    by=[]
    for (r,method),w in table.groupby(['r','assay'],observed=True):
        t=w[w.principal]
        z=dict(tipo=cl,region=r,ensayo=method,enlaces=len(w),seleccion=w.seleccion.sum(),limpios=w.limpio.sum(),
               usados=w.used.sum(),principal=len(t),personas=t.pid.nunique(),subtipos=t['sub'].nunique())
        if 'objetivo'in w:z['atac']=t.objetivo.gt(0).sum()
        by.append(z)
    emit(root/'res','sea_ventanas_'+cl,cols)
    emit(root/'res','sea_enlaces_'+cl,by)
    tag='sea_atac_'+cl
    key=store_private(table,root,tag)
    emit(root/'res',tag,[dict(**info,**ranges,origen=identity['sha256'],local_sha256=key,rasgos=k,maximo=top,positivos=nt)])
    print('Terminado',cl,len(table),nt,flush=True)
if __name__=='__main__':
    for cl in sys.argv[2:]:read_region(Path(sys.argv[1]),cl)
