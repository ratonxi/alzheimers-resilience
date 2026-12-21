"""Reunir objetos públicos de ARN de SEA-AD sin mezclar personas o técnicas. Comprobación frente a las matrices anteriores."""
from r90_sea_origen import *
from r84_liu_lectura import safe_parquet
import gc
QC0={'exon':'GEX_Reads_mapped_confidently_to_exonic_regions','intron':'GEX_Reads_mapped_confidently_to_intronic_regions',
     'genome':'GEX_Reads_mapped_confidently_to_genome','q30':'GEX_Q30_bases_in_read_2','rinlocal':'RIN'}
K90=['pid','zona','metodo']
VARS90=['VGF','SCG2','RUNX2','ATP8B1','NEDD4L','BDNF','SYP','RPH3A','RAB3B','NRN1','CPLX1','CPLX3','NMNAT2','SARM1','WWC1','NAMPT','EGR1','FOS',
      'ARC','GAD1','GAD2','SLC17A7','PVALB','VIP','SST','LAMP5','JUN','NPAS4','SV2A','BAG3','CHGA','CHGB','NEFM','PENK','CRTC1','SLC32A1']
def weighted(v,ids,wts):
    a=np.asarray(v,float)
    ok=np.isfinite(a)
    up=np.bincount(ids[ok],weights=a[ok]*wts[ok],minlength=ids.max()+1)
    down=np.bincount(ids[ok],weights=wts[ok],minlength=ids.max()+1)
    return np.divide(up,down,where=down>0,out=np.full_like(up,np.nan))
def read90(f,name):
    key,pheno=npdata()
    h=f['obs']
    pid=key.get_indexer(obs(h,'Donor ID'))
    assert np.min(pid)>=0
    d=pd.DataFrame({'pid':pid,'zona':obs(h,'Brain Region'),'metodo':obs(h,'method'),'n':obs(h,'Number of nuclei'),
                     'fallo':obs(h,'experiment_component_failed'),'sub':obs(h,'Supertype')})
    for k,j in QC0.items():d[k]=pd.to_numeric(pd.Series(obs(h,j)),errors='coerce')
    d['sub']=d['sub'].astype(str)
    d['zona']=d.zona.astype(str)
    d['metodo']=d.metodo.astype(str)
    d['ad']=pd.Series(obs(h,'Overall AD neuropathological Change')).astype(str)
    d['etapa']=d.ad.map({'Not AD':'nonAD','Low':'nonAD','Intermediate':'earlyAD','High':'lateAD'})
    d['ordinal']=d.ad.map({'Not AD':0,'Low':1,'Intermediate':2,'High':3})
    assert d.fallo.dtype.kind=='b'and d.n.notna().all()and d.n.min()>=1
    assert set(d.zona)<=set(AREA) and d.etapa.notna().all(),d.ad.value_counts().to_dict()
    assert d.groupby('pid').ad.nunique().max()==1
    assert set(d.metodo)<=set(['10Xv3.1','10xV3.1_HT','10xMulti'])
    names=pd.Index(obs(f['var'],'index'))
    assert names.is_unique and len(names)==36601
    x=f['X']
    assert x.shape==(len(d),len(names))
    use=d.loc[~d.fallo].copy()
    ids=use.groupby(K90,sort=True,observed=True).ngroup().to_numpy()
    tally=len(np.unique(ids))
    assert np.array_equal(np.unique(ids),np.arange(tally))
    v=use[K90+['ad','etapa','ordinal']].drop_duplicates().sort_values(K90).reset_index(drop=True)
    assert len(v)==tally
    for k in K90:np.testing.assert_array_equal(v[k].to_numpy()[ids],use[k].to_numpy())
    assert len(v)>0
    w=use.n.to_numpy()
    v['n']=np.bincount(ids,weights=w).astype(np.int64)
    for k in QC0:v[k]=weighted(use[k],ids,w)
    v['balance']=np.log(v.intron/v.exon)
    pert=use.groupby('sub',observed=True).n.sum().sort_values(ascending=False)
    subset=pert[pert/pert.sum()>=.05].head(min(3,max(0,len(pert)-1)))
    for i,k in enumerate(subset.index):v['mix'+str(i+1)]=weighted(use['sub'].eq(k),ids,w)
    v['tipo']=name
    v=v.join(pheno.set_index(['pid','zona']),on=['pid','zona'],validate='many_to_one')
    total=np.zeros((tally,len(names)),np.int64)
    rowgroup=np.full(len(d),-1,dtype=np.int32);rowgroup[use.index]=ids
    step=x.chunks[0]*max(1,270//x.chunks[0])if x.chunks else 128
    start=time.monotonic();last=start
    for i in range(0,len(d),step):
        g=rowgroup[i:i+step]
        ar=x[i:i+step,:]
        y=ar.astype(np.uint32)
        np.testing.assert_array_equal(ar,y)
        for ii in np.unique(g[g>=0]):
            total[ii]+=y[g==ii].sum(axis=0,dtype=np.int64)
        if time.monotonic()-last>60:
            last=time.monotonic()
            print(name,i,len(d),round(last-start,1),flush=True)
    v['total']=total.sum(axis=1)
    assert (v.total>0).all()and total.max()<2**31
    v['prof']=np.log(v.total/v.n)
    v['logcells']=np.log(v.n)
    v['multi']=v.metodo.eq('10xMulti').astype(float)
    v['ht']=v.metodo.eq('10xV3.1_HT').astype(float)
    return v,names,total.astype(np.int32),subset
def check(name,v,names,x):
    info=dict(tipo=name,filas=len(v),personas=v.pid.nunique(),region=v.zona.nunique(),nucleos=v.n.sum(),matriz=False,nuevo=0,genes=0,
              celdas=0,filas_4=0,nucleos_4=0,solapadas=0)
    if name in TEN:
        ref=pd.read_csv(SA/(name+'.tsv'),sep='\t').rename(columns={'indice':'pid','region':'zona','tecnica':'metodo'})
        ix=pd.MultiIndex.from_frame(v[K90])
        ids=ix.get_indexer(pd.MultiIndex.from_frame(ref[K90]))
        assert ids.min()>=0 and len(set(ids))==len(ids)
        u=v.iloc[ids].reset_index(drop=True)
        for a,b in [('n','n'),('suma_X','total'),('prof','prof'),('AT8','AT8'),('NeuN','NeuN'),('placas','placas'),('rinlocal','rinlocal'),('balance','balance')]:
            np.testing.assert_allclose(ref[a],u[b],rtol=1.e-9,atol=1.e-11,equal_nan=True)
        with np.load(SA/(name+'.npz'),allow_pickle=False)as data:
            assert labels()[name]['sha256']==data['source'].item()
            np.testing.assert_array_equal(names.to_numpy(),data['labs'])
            np.testing.assert_array_equal(x[ids],data['m'])
        info.update(matriz=True,nuevo=len(v)-len(ref),genes=len(names),celdas=len(ids)*len(names),solapadas=len(ids))
    if name in FOUR:
        raw=pd.read_parquet(SA.parent/(name+'_UMI.parquet'),columns=['pid','r','assay','failure','u','VGF','SCG2','RUNX2'])
        t=raw[~raw.failure].rename(columns={'r':'zona','assay':'metodo'})
        by=t.groupby(K90,observed=True).agg(n=('u','size'),total=('u','sum'),VGF=('VGF','sum'),SCG2=('SCG2','sum'),RUNX2=('RUNX2','sum'))
        assert len(by)==len(v)
        z=by.loc[pd.MultiIndex.from_frame(v[K90])]
        for k in ('n','total'):np.testing.assert_array_equal(v[k].to_numpy(),z[k].to_numpy())
        for k in ['VGF','SCG2','RUNX2']:np.testing.assert_array_equal(x[:,names.get_loc(k)],z[k].to_numpy())
        info.update(filas_4=len(z),nucleos_4=len(t))
    return info
def store90(file,**d):
    if not file.exists():
        aux=file.with_suffix('.nuevo.npz')
        np.savez_compressed(aux,**d);aux.rename(file)
    with np.load(file,allow_pickle=False)as v:
        assert set(d)==set(v.files)
        for k,y in d.items():np.testing.assert_array_equal(v[k],y)
def file90(name):
    m=SD/(name+'.parquet');p=SD/(name+'.npz')
    ctrl=SD/(name+'.revision.json')
    if ctrl.exists():
        a=json.loads(ctrl.read_bytes())
        assert a['tabla']==hexdig(m)and a['matriz_sha']==hexdig(p)
        return a
    path=SD/(name+'.h5ad')
    assert path.is_file()and hexdig(path)==labels()[name]['sha256'],name
    with h5py.File(path,'r',rdcc_nbytes=6<<20)as f:
        v,names,x,subset=read90(f,name)
    row=check(name,v,names,x)
    row['subtipos']=','.join(str(s)for s in subset.index)
    safe_parquet(m,v)
    store90(p,genes=names.to_numpy(dtype=str),valor=x)
    row['tabla']=hexdig(m);row['matriz_sha']=hexdig(p)
    row['origen']=labels()[name]['origen'];row['original_sha']=labels()[name]['sha256']
    ctrl.write_text(json.dumps(row,default=lambda a:int(a),sort_keys=True))
    print(name,len(v),row['celdas'],row['nucleos_4'],row['region'],flush=True)
    return json.loads(ctrl.read_bytes())
def read90file(name):
    info=file90(name)
    d=pd.read_parquet(SD/(name+'.parquet'))
    with np.load(SD/(name+'.npz'),allow_pickle=False)as f:
        nm=pd.Index(f['genes']);x=f['valor']
    np.testing.assert_array_equal(x.sum(axis=1),d.total)
    return d,nm,x
def combine(d,x):
    keys=['pid','zona']
    gi=d.groupby(keys,observed=True,sort=True)
    e=gi.ngroup().to_numpy()
    q=gi[['tipo','ad','etapa','ordinal','AT8','placas','NeuN']].first().reset_index()
    for k in ['pid','zona','tipo','etapa','ordinal']:
        np.testing.assert_array_equal(q[k].to_numpy()[e],d[k].to_numpy())
    q['n']=np.bincount(e,weights=d.n).astype(np.int64)
    q['total']=np.bincount(e,weights=d.total).astype(np.int64)
    q['logcells']=np.log(q.n)
    q['prof']=np.log(q.total/q.n)
    q['metodo']='reunido'
    for k in [*QC0,'multi','ht',*[l for l in d if l.startswith('mix')]]:q[k]=weighted(d[k],e,d.n.to_numpy())
    q['balance']=np.log(q.intron/q.exon)
    merged=np.zeros((len(q),x.shape[1]),np.int64)
    for row,i in enumerate(e):merged[i]+=x[row]
    np.testing.assert_array_equal(merged.sum(axis=1),q.total)
    return q,merged
def scores(v,nm,x,mods):
    q=v.copy()
    total=q.total.to_numpy()
    features=activity(x,nm,total,mods,whole=True)
    for k,y in features.items():q[k]=y
    for g in VARS90:
        if g not in nm:continue
        val=x[:,nm.get_loc(g)].astype(float)
        q['log'+g]=np.log2(.5+val*1.e6/total)
        if g in ['VGF','SCG2','RUNX2']:q[g]=val
    q['suma']=np.log2(.5+(q.VGF+q.SCG2)*1.e6/total)
    q['coef']=np.log2((q.VGF+.5)/(q.SCG2+.5))
    q['coef0']=np.log2(q.VGF.where(q.VGF.gt(0))/q.SCG2.where(q.SCG2.gt(0)))
    q['dif']=q.logVGF-q.logSCG2
    q['ambos']=q.VGF.gt(0)&q.SCG2.gt(0)
    return q
def calculate(names,out):
    mods=lists(module_table())
    records=[]
    d=[];common=None
    for k in names:
        records.append(file90(k))
        x,nm,y=read90file(k)
        if common is not None:assert nm.equals(common)
        else:common=nm
        w,t=combine(x,y)
        d.extend([scores(x,nm,y,mods),scores(w,nm,t,mods)])
        gc.collect()
    tab=pd.concat(d,ignore_index=True)
    assert not tab.duplicated(K90+['tipo']).any()
    assert tab.groupby('pid').ad.nunique().max()==1
    safe_parquet(SD/('valores_'+out+'.parquet'),tab)
    emit90('sea_origen_'+out,records)
    emit90('sea_cobertura_'+out,support(mods,common))
    count=tab.groupby(['tipo','zona','metodo'],observed=True).agg(n=('pid','nunique'),nucleos=('n','sum'),n50=('n',lambda a:int((a>=50).sum())),
          n100=('n',lambda a:int((a>=100).sum())),ambos=('ambos','sum'),con_AT8=('AT8','count'),con_NeuN=('NeuN','count')).reset_index()
    emit90('sea_disponibles_'+out,count)
if __name__=='__main__':
    args=sys.argv[1:]
    if 'todos'in args:calculate(list(dict.fromkeys(TEN+list(labels()))),'total')
    elif 'cuatro'in args:calculate(FOUR,'cuatro')
    else:
        for name in args:file90(name)
