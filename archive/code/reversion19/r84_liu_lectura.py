"""Lectura acotada de las matrices públicas de Liu. Las filas y claves solo permanecen en la VM."""
from r84_liu_matrices import DB
from r84_liu import table,LOC,OUT,emit,intervals
from pathlib import Path
import numpy as np,pandas as pd,h5py,time,sys,os
from numba import njit
def obs(t,key):
    z=t[key]
    if isinstance(z,h5py.Dataset):
        return z.asstr()[:] if z.dtype.kind=='O'else z[:]
    names=z['categories']
    vals=names.asstr()[:]if names.dtype.kind=='O'else names[:]
    return pd.Categorical.from_codes(z['codes'][:],categories=vals)
def safe_parquet(p,d):
    tmp=p.with_suffix('.nuevo.parquet')
    assert set(['ROSMAP_IndividualID','Sample','_index']).isdisjoint(d)
    d.to_parquet(tmp,index=False)
    assert tmp.stat().st_size>0
    if p.exists():
        from r84_liu_fuentes import sha
        assert sha(p)==sha(tmp)
        tmp.unlink()
    else:tmp.rename(p)
def obs_table(h,mode):
    keys=['LibType','Study','BrainRegion','Sex','Pathology','age_death','pmi']+[mode+'.'+x for x in ['Class','Subclass','Subtype']]
    if mode=='ATAC':keys+=['nFrags','ReadsInTSS','ReadsInPromoter','TSSEnrichment','DoubletScore','DoubletEnrichment','BlacklistRatio','PromoterRatio','NucleosomeRatio']
    else:keys+=['n_genes_by_counts','pct_counts_mt','pct_counts_ribo','total_counts','total_counts_mt','total_counts_ribo']
    r=pd.DataFrame({k:obs(h['obs'],k)for k in keys})
    r.insert(0,'fila',np.arange(len(r),dtype=np.int32))
    return r
@njit(cache=True)
def scan(left,idx,val,freq,uff,features,maximum,nonint,neg,wrong):
    n=len(freq)
    for i in range(len(left)-1):
        m=-1
        for j in range(left[i],left[i+1]):
            k=idx[j];v=val[j]
            if k<0 or k>=n or not np.isfinite(v):raise ValueError('Matriz incorrecta')
            if k<=m:wrong[i]+=1
            if v<0:neg[i]+=1
            if v>0:freq[k]+=1;features[i]+=1
            if v!=int(v):nonint[i]+=1
            if v>maximum[i]:maximum[i]=v
            uff[i]+=v
            m=k
@njit(cache=True)
def extract(left,idx,val,lut,out):
    for i in range(len(left)-1):
        for j in range(left[i],left[i+1]):
            k=lut[idx[j]]
            if k>=0:out[i,k]+=val[j]
def read_species(h,capture=None,check=True,lim=1500):
    x=h['X'];r,c=x.attrs['shape'];ptr=x['indptr'][:]
    assert len(ptr)==r+1 and ptr[-1]==len(x['indices'])==len(x['data'])
    assert ptr[0]==0 and np.all(ptr[1:]>=ptr[:-1])
    freq=np.zeros(c,np.int64);uff=np.zeros(r,float);features=np.zeros(r,np.int32);maximum=np.zeros(r,np.float32)
    nonint=np.zeros(r,np.int32);neg=np.zeros_like(nonint);wrong=np.zeros_like(nonint)
    if capture is not None:
        assert len(np.unique(capture))==len(capture)and np.min(capture)>=0 and np.max(capture)<c
        lut=np.full(c,-1,np.int32);lut[capture]=np.arange(len(capture))
        out=np.zeros((r,len(capture)),np.float32)
    else:out=None
    start=time.monotonic();last=start
    for i in range(0,r,lim):
        j=min(r,i+lim)
        aa=int(ptr[i]);bb=int(ptr[j]);ppm=ptr[i:j+1].astype(np.int64)-aa
        idx=x['indices'][aa:bb];v=x['data'][aa:bb]
        if check:scan(ppm,idx,v,freq,uff[i:j],features[i:j],maximum[i:j],nonint[i:j],neg[i:j],wrong[i:j])
        if capture is not None:extract(ppm,idx,v,lut,out[i:j])
        if i==0 or time.monotonic()-last>40 or j==r:
            last=time.monotonic();print(j,'de',r,'datos',bb,'seg',round(last-start,1),flush=True)
    stats=dict(filas=int(r),columnas=int(c),elementos=int(ptr[-1]),positivos=int(freq.sum()),negativos=int(neg.sum()),
        sin_orden=int(wrong.sum()),no_enteros=int(nonint.sum()),suma=float(uff.sum()),maximo=float(maximum.max()))
    if check:print('Lectura',stats,flush=True)
    assert not neg.any()
    return out,stats,uff,features,freq
def audit(h):
    x=h['X'];n,m=x.attrs['shape']
    v=h['var']
    a=pd.DataFrame({'chr':obs(v,'Chromosome'),'lo':obs(v,'Start'),'hi':obs(v,'End')})
    a['fila0']=np.arange(m)
    assert len(a)==m and (a.hi-a.lo).eq(500).all()and not a.duplicated(['chr','lo']).any()
    bed=intervals(LOC/'03_cCREs'/'Union_PeakSet.bed')
    assert len(bed)==m
    idx=a.merge(bed,on=['chr','lo','hi'],how='inner',validate='one_to_one')
    assert len(idx)==m,(len(idx),m,bed.iloc[0].to_dict(),a.iloc[0].to_dict())
    return a
def choose_regions(a,freq):
    a=a.copy();a['freq']=freq
    ref=table('liu_cercania')
    sites=ref[ref.celula.eq('Union_PeakSet')].copy()
    match=sites[sites.solape].copy()
    union=match.merge(a,left_on=['chr','izquierda','derecha'],right_on=['chr','lo','hi'],how='left',validate='many_to_one')
    assert union.fila0.notna().all()
    z=union[union.clave.eq('VGF_TSS')].iloc[0]
    assert z.izquierda==101165356 and z.derecha==101165856
    tar=z.fila0
    ctrl=union[union.grupo.eq('control')]
    assert ctrl.fila0.nunique()==49 and len(ctrl)==49
    around=a[(a.chr=='chr7')&(a.lo<101165856+15000)&(a.hi>101165356-15000)]
    # Selección por recuentos en todas las células, a ciegas respecto a los pares y sus hábitos de expresión.
    cand=a[~a.chr.isin(['chr7','chrX','chrY','chrM'])&~a.fila0.isin(union.fila0)].copy()
    cand['delta']=abs(cand.freq-z.freq)
    other=cand.sort_values(['delta','fila0']).iloc[:50]
    keep=set(union.fila0)|set(around.fila0)|set(other.fila0)
    # Picos de la región de ATP8B1/NEDD4L y de la señal en el cromosoma 12.
    for c,site,rad in [('chr18',57806419,92000),('chr12',49744682,92000)]:
        keep.update(a.loc[a.chr.eq(c)&a.lo.lt(site+rad)&a.hi.gt(site-rad),'fila0'])
    q=a[a.fila0.isin(keep)].copy().reset_index(drop=True)
    q['indice']=q.fila0.eq(tar);q['externo']=q.fila0.isin(ctrl.fila0);q['frecuencia']=q.fila0.isin(other.fila0)
    q['vecino']=q.fila0.isin(around.fila0)&~q.indice
    q['columna']=['p%04d'%i for i in range(len(q))]
    q['coincide']=q.fila0.map(union.groupby('fila0').clave.agg(lambda v:','.join(sorted(set(v)))))
    print('Selección ATAC',len(q),z.freq,q.externo.sum(),q.frecuencia.sum(),q.vecino.sum(),flush=True)
    return q
def atac():
    with h5py.File(DB/'01.h5ad','r',rdcc_nbytes=6<<20)as h:
        a=audit(h)
        d=obs_table(h,'ATAC')
        print('Columnas',len(a),len(d),flush=True)
        file=DB/'frecuencia_atac.npz'
        if not file.exists():
            _,row,u,g,freq=read_species(h)
            assert row['no_enteros']==0
            tmp=DB/'frecuencia_atac.nuevo.npz'
            np.savez(tmp,u=u,g=g,freq=freq,**row)
            assert not file.exists()
            tmp.rename(file)
        with np.load(file,allow_pickle=False)as data:
            u=data['u'];g=data['g'];freq=data['freq'];row={k:data[k].item()for k in data.files if k not in ('u','g','freq')}
        d['suma_ATAC']=u;d['picos']=g
        assert len(freq)==len(a)and len(d)==len(u)
        q=choose_regions(a,freq)
        emit(OUT,'liu_ventanas_matriz',q)
        emit(OUT,'liu_atac_medidas',[row])
        x,_,_,_,_=read_species(h,q.fila0.to_numpy(),False)
        np.testing.assert_array_equal((x>0).sum(axis=0),q.freq)
        assert np.max(x)<65536 and np.min(x)>=0 and np.equal(x,x.astype(np.int32)).all()
        dest=DB/'atac.parquet'
        z=pd.concat([d,pd.DataFrame(x.astype(np.uint16),columns=q.columna)],axis=1)
        safe_parquet(dest,z)
        print('ATAC',len(z),dest.stat().st_size,flush=True)
if __name__=='__main__':atac()
