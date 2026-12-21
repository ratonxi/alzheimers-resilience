"""Catching et al. Verificar los ejes públicos antes de medir. Las etiquetas quedan en local."""
from r84_diseno import *
from scipy.sparse import csr_matrix
import h5py, re
RNA,ATAC=list(INDEX)[4:]
KEYS={'rna':RNA,'atac':ATAC}
LEFT,RIGHT=101165142,101166235
START=101165568
BROAD=(101159531,101171997)
NOBS=1501089
NINN=197917
def sha(f):
    with open(f,'rb')as r:return hashlib.file_digest(r,'sha256').hexdigest()
def getstr(x):
    return x.asstr()[:] if x.dtype.kind in 'SO'else x[:]
def getcol(h,k):
    obj=h['obs'][k]
    if not isinstance(obj,h5py.Group):return getstr(obj)
    if 'codes'in obj:
        categories=getstr(obj['categories'])
        codes=obj['codes'][:]
        if codes.min()<0:
            out=categories[codes].astype(object)
            out[codes<0]=None
            return out
        return categories[codes]
    if 'mask'in obj:
        t=getstr(obj['values']).astype(object)
        t[obj['mask'][:]]=None
        return t
    raise ValueError('Codificación desconocida de '+k)
def clean_str(x):return pd.Series(x,copy=False).astype(str).to_numpy()
def three_equal(a,b):
    # Comparar números preservados o etiquetas tras quitar espacios y normalizar mayúsculas.
    return (pd.Series(a).astype('string').str.strip().str.lower()==pd.Series(b).astype('string').str.strip().str.lower()).fillna(False).to_numpy(dtype=bool)
def paired_index(h,mode,a):
    # La clave se exige exacta y única. La prueba por separado de cada campo evita aceptar un emparejamiento por posición.
    s=clean_str(getcol(h,'SampleID' if mode=='rna'else'sample_id'))
    idx=clean_str(getcol(h,'_index'))
    t=getcol(h,'cell_type')
    names=pd.Index(a.SampleID.unique())
    require(len(idx)==len(s)==len(t)==len(a)==NOBS and pd.Index(s).isin(names).all(),'Muestra sin referencia')
    require(a.cell_barcode.str.fullmatch('[ACGT]+-[0-9]+').all(),'Formato de etiquetas')
    src=pd.Index((a.cell_barcode+'_'+a.SampleID).to_numpy())
    require(src.is_unique and pd.Index(idx).is_unique,'Unicidad')
    original=src.get_indexer(idx)
    if mode=='rna':
        require(original.min()>=0,'Clave de ARN')
        barcode=np.array([v.split('_',1)[0]for v in idx],object)
    else:
        barcode=clean_str(getcol(h,'barcode'))
    target=pd.Index((pd.Series(barcode)+'_'+pd.Series(s)).to_numpy())
    match=src.get_indexer(target)
    print(mode,'claves directas',int((original>=0).sum()),'par exacto',int((match>=0).sum()),'códigos únicos',len(pd.unique(barcode)),flush=True)
    require(np.min(match)>=0 and target.is_unique,'Revisar el formato de la clave de acceso por modalidad')
    if np.min(original)>=0:require(np.array_equal(match,original),'Dos claves diferentes')
    require(np.array_equal(a.SampleID.to_numpy()[match],s)and np.array_equal(a.cell_barcode.to_numpy()[match],barcode),'Muestra y código')
    require(np.array_equal(np.sort(match),np.arange(NOBS)),'Faltan registros')
    after=a.cell_type.to_numpy()[match]
    same=three_equal(t,after)
    info=dict(modalidad=mode,nucleos=len(s),muestras=len(pd.unique(s)),muestra_por_orden=int(np.sum(s==a.SampleID.to_numpy())),
         misma_clave_por_orden=int(np.sum(match==np.arange(len(match)))),mismo_tipo_por_orden=int(three_equal(t,a.cell_type.to_numpy()).sum()),
         clave_identica=int((original>=0).sum()),enlace_doble=int((match>=0).sum()),tipo_tras_enlace=int(same.sum()),
         inhibidoras=int(np.sum(after=='InN')),inhibidoras_verificadas=int(np.sum((after=='InN')&same)))
    print(info,flush=True)
    # No aceptar discrepancias de anotación sin investigarlas.
    require(same.all(),'Tipos discrepantes tras enlazar')
    require(info['inhibidoras']==NINN,'Censo')
    return match,info
def axis_data(h,mode,a,d):
    t,info=paired_index(h,mode,a)
    did=pd.Index(sorted(pd.unique(a.SampleID)))
    sample_ids=did.get_indexer(a.SampleID)
    require(min(sample_ids)==0 and max(sample_ids)==356,'Identidad de participante')
    # Guardar solo índices locales y evitar escribir las etiquetas originales.
    table=pd.DataFrame({'fila':t.astype(np.int32),'pid':sample_ids[t].astype(np.int32),'ct':pd.Categorical(a.cell_type.to_numpy()[t]),
            'sub':pd.Categorical(a.subtype.to_numpy()[t]),'coh':pd.Categorical(a.cohort.to_numpy()[t])})
    if mode=='rna':
        for name,src in [('U_reportadas','total_counts'),('G_reportados','n_genes_by_counts'),('mt','pct_counts_mt'),('rb','pct_counts_rb'),('doble','doublet_score')]:
            table[name]=pd.to_numeric(pd.Series(getcol(h,src)),errors='raise')
        table['batch']=pd.factorize(getcol(h,'batch'),sort=True)[0].astype(np.int32)
        info.update(lotes=table.batch.nunique(),con_varios_lotes=table.groupby('pid').batch.nunique().gt(1).sum())
        data=d.set_index('SampleID').loc[did]
        for src,ref in [('Age','Age'),('PMI','PMI'),('Brain_bank','BrainBank'),('Sex','Sex')]:
            vals=getcol(h,src)
            expected=data[ref].to_numpy()[table.pid.to_numpy()]
            if ref in ['Age','PMI']:
                actual=pd.to_numeric(pd.Series(vals),errors='coerce').to_numpy(float)
                ok=np.isclose(actual,expected.astype(float),rtol=1.e-6,atol=1.e-5,equal_nan=True)
            else:ok=three_equal(vals,expected)
            info['coinciden_'+ref]=ok.sum()
            info['muestras_discrepantes_'+ref]=table.loc[~ok,'pid'].nunique()
            diff=pd.DataFrame({'pid':table.pid,'v':vals}).groupby('pid').v.nunique(dropna=False)
            info['no_constante_'+ref]=diff.gt(1).sum()
    else:
        for name,src in [('fr','Unique_nr_frag'),('cis','cisTopic_nr_frag')]:
            table[name]=pd.to_numeric(pd.Series(getcol(h,src)),errors='raise')
    info['cohortes_iguales']=int(three_equal(table.coh,getcol(h,'cohort')).sum())
    return table,info
def load_features(root,mode):
    f=list(INDEX)[2]
    book=pd.read_excel(root/f,sheet_name=None,engine='calamine')
    q=book['Significant Genes' if mode=='rna'else'Significant Peaks']
    w=q[q.cell_type=='InN']
    names=w.iloc[:,1].values.tolist()
    require(len(names)==len(set(names))==(53 if mode=='rna'else 8),'S3 marcadores')
    return names
def input_file(root,kind):
    name=KEYS[kind]
    f=root/name
    info=hashes(f)
    require(f.is_file()and f.name==name,'Falta archivo definitivo')
    return info
def store_private(data,root,key):
    path=root/'local'/(key+'.parquet')
    path.parent.mkdir(exist_ok=True,parents=True)
    if path.exists():
        pd.testing.assert_frame_equal(data,pd.read_parquet(path),check_exact=True,check_dtype=False,check_categorical=False)
    else:
        tmp=path.with_suffix('.nuevo.parquet')
        data.to_parquet(tmp,index=False,compression='zstd')
        tmp.replace(path)
    return sha(path)
def load_private(root,key):
    table=pd.read_csv(root/f'res/r84_{key}.tsv',sep='\t')
    f=root/'local'/(key+'.parquet')
    require(sha(f)==table.local_sha256.iat[0],'Cambio en copia interna')
    return pd.read_parquet(f)
def validate_schema(root,mode):
    print(mode,'Verificando la descarga',flush=True)
    orig=input_file(root,mode)
    a,d=load_design(root)
    with h5py.File(root/KEYS[mode],'r')as h:
        table,info=axis_data(h,mode,a,d)
        info['origen']=orig['sha256']
        q=h['X']
        shape=q.attrs['shape']
        f=pd.Index(getstr(h['var/_index']))
        require(q.attrs['encoding-type']=='csr_matrix'and q['data'].dtype==np.uint16,'CSR')
        require(shape[0]==NOBS and shape[1]==len(f) and f.is_unique,'Dimensión o nombres')
        info.update(rasgos=len(f),valores=len(q['data']),tipo_dato=q['data'].dtype.name)
        s3=load_features(root,mode)
        info.update(esperados_s3=len(s3),exactos_s3=np.sum(f.isin(s3)))
        if mode=='atac':
            p=coordinates(f)
            info.update(miden_500=int(p.bp.eq(500).sum()),pico_exacto=int(PEAK in f),intersecciones=int(p.solape.gt(0).sum()))
            emit(root/'res','pfc_entorno',p[(p['chr']=='chr7')&(p.hi>LEFT-30000)&(p.lo<RIGHT+30000)])
        else:
            r=h['raw/X']
            info['raw_tipo']=r['data'].dtype.name
            info['raw_valores']=len(r['data'])
            info['raw_iguales']=np.array_equal(getstr(h['raw/var/_index']),f)
            info['mismo_indptr']=np.array_equal(q['indptr'][:],r['indptr'][:])
        print(info,flush=True)
    key='pfc_ejes_'+mode
    info['local_sha256']=store_private(table,root,key)
    emit(root/'res',key,[info])
def coordinates(names):
    split=names.to_series(index=np.arange(len(names))).str.extract(r'^([^:]+):([0-9]+)-([0-9]+)$')
    require(split.notna().all().all(),'Formato de regiones')
    t=pd.DataFrame({'pico':names.to_numpy(),'chr':split[0],'lo':split[1].astype(int),'hi':split[2].astype(int)})
    t['bp']=t.hi-t.lo
    require(t.bp.min()>0,'Intervalo inverso')
    t['solape']=np.where(t['chr']=='chr7',np.maximum(0,np.minimum(RIGHT,t.hi)-np.maximum(LEFT,t.lo)),0)
    t['amplia']=np.where(t['chr']=='chr7',np.maximum(0,np.minimum(BROAD[1],t.hi)-np.maximum(BROAD[0],t.lo)),0)
    t['tss']=(t['chr']=='chr7')&(t.lo<=START)&(t.hi>START)
    return t
def check_pair(root):
    a=load_private(root,'pfc_ejes_rna')
    b=load_private(root,'pfc_ejes_atac')
    ia=a.sort_values('fila',ignore_index=True);ib=b.sort_values('fila',ignore_index=True)
    for k in ['fila','pid','ct','sub','coh']:require(np.array_equal(ia[k],ib[k]),'Núcleos distintos')
    emit(root/'res','pfc_enlace',[dict(n=len(a),misma_posicion=int(np.sum(a.fila==b.fila)),mismo_tipo_orden=int(np.sum(a.ct.to_numpy()==b.ct.to_numpy())),
         misma_persona_orden=int(np.sum(a.pid==b.pid)),mismo_subtipo_orden=int(np.sum(a['sub'].to_numpy()==b['sub'].to_numpy())),
         mismo_tipo_ajustado=len(a),mismo_subtipo_ajustado=len(a),misma_persona_ajustada=len(a))])
def matrix_blocks(group,n=5000,complete=True):
    ptr=group['indptr'][:]
    data=group['data'];idx=group['indices']
    rows,cols=group.attrs['shape']
    require(len(ptr)==rows+1 and ptr[0]==0 and ptr[-1]==len(data)==len(idx),'Matriz no coherente')
    require(np.all(np.diff(ptr)>=0),'Punteros desordenados')
    for i in range(0,rows,n):
        j=min(rows,i+n);a,b=ptr[i],ptr[j]
        p=(ptr[i:j+1]-a).astype(np.int32)
        indices=idx[a:b]
        require(indices.min()>=0 and indices.max()<cols,'Posiciones no válidas')
        indices=indices.astype(np.int32)
        values=data[a:b]
        x=csr_matrix((values,indices,p),shape=(j-i,cols),copy=False)
        if complete:
            require(np.isfinite(values).all() and (values>=0).all(),'Dato negativo o no finito')
            if not x.has_canonical_format:
                x=x.astype(np.float64);x.sum_duplicates();x.sort_indices()
            if x.nnz and x.data.min()==0:x.eliminate_zeros()
        yield i,j,x
def row_sums(x):
    y=np.zeros(x.shape[0],np.float64)
    nz=np.diff(x.indptr)>0
    if np.any(nz):y[nz]=np.add.reduceat(x.data,x.indptr[:-1][nz],dtype=np.float64)
    return y
def watch():
    start=last=time.monotonic()
    def report(s,j):
        nonlocal last
        now=time.monotonic()
        if now-last>=75 or j==NOBS:
            print(s,j,'de',NOBS,'s',round(now-start,1),flush=True)
            last=now
    return report
if __name__=='__main__':
    root=Path(sys.argv[1])
    for mode in sys.argv[2:]:
        if mode=='--unir':check_pair(root)
        else:validate_schema(root,mode)
