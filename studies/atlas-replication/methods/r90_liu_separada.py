"""Suma exacta del ARN en preparaciones separadas de todas las clases analizadas en la entrega de Liu. Salida individual solo en el espacio de trabajo."""
from r84_liu_regiondatos import *
from r90_programa import module_table,lists,activity,emit90,support
from r84_liu_lectura import njit,obs
@njit(cache=True)
def addcounts(row1,row2,ptr,col,x,mat,det):
    for i in range(len(row1)):
        k=row1[i]
        l=row2[i]
        if k<0 and l<0:continue
        for j in range(ptr[i],ptr[i+1]):
            h=col[j];v=x[j]
            if v<=0 or int(v)!=v:raise ValueError('UMI')
            if k>=0:
                mat[k,h]+=int(v)
                det[k,h]+=1
            if l>=0:
                mat[l,h]+=int(v)
                det[l,h]+=1
def extract(root):
    d=pull('r90_filas')
    m=pull('reg_rna')
    q=m[m.procedencia.eq('separadas')&m.profundidad.eq(0)].reset_index(drop=True)
    inx=pd.MultiIndex.from_frame(q[KEY])
    assert inx.is_unique
    def where(c):
        return inx.get_indexer(pd.MultiIndex.from_arrays([d.pid,d.zona,c])).astype(np.int32)
    a=where(d.cl);b=where(d.tipo)
    b[~d.tipo.isin(NAMES).to_numpy()]=-1
    a[d.multi.to_numpy()]=-1
    b[d.multi.to_numpy()]=-1
    assert (a>=0).sum()==q[q.tipo.isin(['Inh','Exc'])].nR.sum()
    assert (b>=0).sum()==q[q.tipo.isin(NAMES)].nR.sum()
    assert ((a>=0)|(b<0)).all()and ((a!=b)|(b<0)).all()
    np.testing.assert_array_equal(np.bincount(np.r_[a[a>=0],b[b>=0]]),q.nR.to_numpy())
    with h5py.File(DB/'02.h5ad','r',rdcc_nbytes=6<<20)as h:
        x=h['X'];ptr=x['indptr'][:]
        assert ptr[-1]==7040871008 and len(d)==len(ptr)-1
        names=pd.Index(np.array(obs(h['var'],'_index')).astype('U'))
        assert len(names)==36601
        cols=x['indices'];values=x['data']
        totals=np.zeros((len(q),len(names)),np.int64)
        det=np.zeros(totals.shape,np.int32)
        clock=time.monotonic();last=clock
        for i in range(0,len(d),3500):
            j=min(len(d),i+3500)
            h0=ptr[i];h1=ptr[j]
            addcounts(a[i:j],b[i:j],ptr[i:j+1]-h0,cols[h0:h1],values[h0:h1],totals,det)
            now=time.monotonic()
            if now-last>65 or j==len(d):
                print('Regional',j,len(d),round(now-clock,2),flush=True);last=now
    assert (det>=0).all()and (det<=totals).all()
    # El agregado original de Liu usaba float32. Comparar primero en esa escala exacta e independientemente con sumas de U enteras.
    t=totals.sum(axis=1)
    assert q.total.dtype==np.dtype(np.float32)
    np.testing.assert_array_equal(t.astype(q.total.dtype),q.total.to_numpy())
    uu=d.U.to_numpy()
    np.testing.assert_array_equal(uu,uu.astype('int64'))
    sums=np.zeros(len(q),np.int64)
    for indices in (a,b):
        ok=indices>=0
        np.add.at(sums,indices[ok],uu[ok].astype(np.int64))
    np.testing.assert_array_equal(sums,t)
    print('Diferencias de redondeo float32',int((q.total!=t).sum()),float(np.max(abs(t-q.total.to_numpy().astype(float)))),flush=True)
    q['total32']=q.total
    q['total']=t
    sel=~names.duplicated(keep=False)
    print('Símbolos únicos',sel.sum(),len(q),flush=True)
    for k in G7+G18:
        pos=np.flatnonzero(names==k).item()
        np.testing.assert_array_equal(totals[:,pos],q[k].to_numpy())
        np.testing.assert_allclose(det[:,pos]/q.nR,q['det'+k].to_numpy(),atol=1.e-10)
    path=root/'sumas.npz'
    if not path.exists():
        temp=path.with_suffix('.nuevo.npz')
        np.savez_compressed(temp,counts=totals.astype(np.int32),det=det,names=names.to_numpy(dtype=str))
        temp.rename(path)
    with np.load(path,allow_pickle=False)as data:
        np.testing.assert_array_equal(data['counts'],totals)
        np.testing.assert_array_equal(data['det'],det)
        np.testing.assert_array_equal(data['names'],names.to_numpy(dtype=str))
    safe_parquet(root/'meta.parquet',q)
def outputs(root):
    q=pd.read_parquet(root/'meta.parquet')
    with np.load(root/'sumas.npz',allow_pickle=False)as data:
        totals=data['counts'];names=pd.Index(data['names'])
    np.testing.assert_array_equal(totals.sum(axis=1),q.total.to_numpy())
    sel=~names.duplicated(keep=False)
    mods=lists(module_table())
    measures=activity(totals[:,sel],names[sel],q.total.to_numpy(),mods,whole=True)
    for k,v in measures.items():q[k]=v
    safe_parquet(root/'valores.parquet',q)
    s=support(mods,names[sel])
    emit90('liu_sep_cobertura',s)
    print(s.groupby(['modulo','lado']).disponible.sum().to_dict(),flush=True)
    stats=[]
    for (k,z),g in q.groupby(['tipo','zona']):
        x=g[g.nR.ge(50)]
        stats.append(dict(tipo=k,zona=z,n=len(g),nucleos=g.nR.sum(),con50=len(x),nucleos50=x.nR.sum(),
                   ambos=x.ambos.sum(),early=x.etapa.eq('earlyAD').sum(),late=x.etapa.eq('lateAD').sum(),
                   detecta_VGF=x.VGF.gt(0).sum(),detecta_SCG2=x.SCG2.gt(0).sum()))
    emit90('liu_sep_disponibilidad',stats)
if __name__=='__main__':
    root=DB/'separada';root.mkdir(exist_ok=True)
    if not (root/'meta.parquet').exists():extract(root)
    outputs(root)
