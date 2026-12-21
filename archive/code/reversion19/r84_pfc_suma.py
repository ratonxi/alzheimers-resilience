"""Matriz agregada por muestra y tipo de neurona del prefrontal, para comprobar S3 sin limitar el análisis a su selección."""
from r84_pfc_escala import *
from numba import njit
@njit(cache=True)
def add_sparse(v,det,x,cols,ptr,k):
    for i in range(len(k)):
        j=k[i]
        for offset in range(ptr[i],ptr[i+1]):
            col=cols[offset]
            v[j,col]+=x[offset]
            det[j,col]+=1
def keyref(a):
    s=a[['pid','ct','sub','batch']].copy()
    s.ct=s.ct.astype(str);s['sub']=s['sub'].astype(str)
    assert not s.isna().any().any()
    assert s.groupby('pid').batch.nunique().max()==1
    s['indice']=s.groupby(['pid','ct','sub'],sort=True).ngroup().astype(np.int32)
    info=s.drop_duplicates().set_index('indice').sort_index().copy()
    np.testing.assert_array_equal(info.index,np.arange(len(info)))
    ix=s.indice.to_numpy()
    info['n']=np.bincount(ix)
    info['total']=np.bincount(ix,weights=a.U_reportadas).astype(np.int64)
    info['detecciones']=np.bincount(ix,weights=a.G_reportados).astype(np.int64)
    assert info.n.sum()==1501089 and info.total.sum()==12672352028 and info.detecciones.sum()==4050255842
    for v in ['mt','rb','doble']:info[v]=np.bincount(ix,weights=a[v].to_numpy(float))/info.n
    return info,ix
def folderkey(root):return root/'local'/'por_muestra84'
def atomicarray(dst,arr):
    assert not dst.exists()and arr.dtype.kind!='O',dst
    tmp=dst.with_suffix('.nuevo.npy')
    with tmp.open('wb')as f:np.save(f,arr,allow_pickle=False)
    assert tmp.stat().st_size>=arr.nbytes
    tmp.rename(dst)
def run(root):
    folder=folderkey(root)
    folder.mkdir(exist_ok=True,parents=True)
    file,a,good=basic(root,'rna')
    info,ix=keyref(a)
    assert len(info)<15000
    print('grupos y lotes',len(info),info.batch.nunique(),flush=True)
    clock=watch()
    with h5py.File(file,'r',rdcc_nbytes=6<<20)as h:
        names=pd.Index(getstr(h['var/_index']))
        print('ARN',len(names),names.is_unique,names[:2].tolist(),flush=True)
        assert names.is_unique
        v=np.zeros((len(info),len(names)),dtype=np.int64)
        det=np.zeros(v.shape,dtype=np.int32)
        checked=0
        for i,j,x in matrix_blocks(h['X'],5000):
            assert x.has_canonical_format and x.data.min()>0 and x.data.dtype.kind in 'iu'
            np.testing.assert_array_equal(np.diff(x.indptr),a.G_reportados.values[i:j])
            np.testing.assert_array_equal(row_sums(x),a.U_reportadas.values[i:j])
            add_sparse(v,det,x.data,x.indices,x.indptr,ix[i:j])
            checked+=len(x.data)
            clock('Lectura por muestra',j)
    np.testing.assert_array_equal(v.sum(axis=1),info.total)
    np.testing.assert_array_equal(det.sum(axis=1),info.detecciones)
    assert checked==4050255842 and np.all(v>=det)and det.min()>=0 and v.max()<2**32
    assert (det.max(axis=1)<=info.n).all()
    # Segundo cálculo de todas las cuentas de los marcadores ya medidos en los núcleos inhibidores.
    known=load_private(root,'pfc_arn')
    np.testing.assert_array_equal(known.fila,a.fila[good])
    cols=names.intersection(known.columns)
    assert len(cols)>=703
    z=known[list(cols)].groupby(ix[good]).sum()
    np.testing.assert_array_equal(z.values,v[z.index.to_numpy(),:][:,names.get_indexer(cols)])
    print('Controles de igualdad',z.shape,flush=True)
    info.to_parquet(folder/'clave.parquet',index=False)
    atomicarray(folder/'genes.npy',np.asarray(names,dtype=str))
    atomicarray(folder/'cuentas.npy',v.astype(np.uint32))
    atomicarray(folder/'det.npy',det)
    print('Guardado',v.shape,len(cols),flush=True)
    items=[]
    for typ,sub in info.groupby('ct'):
        q=sub.index.to_numpy()
        items.append(dict(tipo=typ,muestras=sub.pid.nunique(),subtipos=sub['sub'].nunique(),agrupaciones=len(sub),nucleos=sub.n.sum(),cuentas=sub.total.sum(),
                    genes=len(names),activos=(v[q].max(0)>0).sum(),lotes=sub.batch.nunique()))
    emit(root/'res','pfc_suma_clase',items)
def readpacked(root):
    f=folderkey(root)
    meta=pd.read_parquet(f/'clave.parquet')
    names=pd.Index(np.load(f/'genes.npy',allow_pickle=False))
    count=np.load(f/'cuentas.npy',mmap_mode='r',allow_pickle=False)
    det=np.load(f/'det.npy',mmap_mode='r',allow_pickle=False)
    assert det.shape==count.shape==(len(meta),len(names))
    np.testing.assert_array_equal(count.sum(axis=1),meta.total)
    np.testing.assert_array_equal(det.sum(axis=1),meta.detecciones)
    return meta,names,count,det
if __name__=='__main__':run(Path(sys.argv[1]))
