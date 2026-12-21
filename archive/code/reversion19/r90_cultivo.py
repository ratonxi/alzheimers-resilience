"""Preparar medidas de ARN y cromatina para cada biblioteca. Los códigos de núcleo no salen de la máquina."""
from r90_captura import *
from r90_comparar import gene_set,emit90
import numpy as np,pandas as pd,h5py,pysam
from scipy import sparse
from r84_liu_modelo import layout
from functools import lru_cache
import gc
GABA=['GAD1','GAD2','SLC32A1'];GLUT=['SLC17A6','SLC17A7']
MAIN=['VGF','SCG2','RUNX2','ATP8B1','NEDD4L']
MORE=['JUN','EGR1','FOS','FOSB','ARC','NEFM','NEFL','NEFH','NEUROD1','GAD1','GAD2','SLC17A6','SLC17A7','SLC32A1',
      'MAP2','RBFOX3','SYN1','AQP4','GFAP','ALDH1L1','PLP1','ALDOC','SOX2','NES','HSPA1A','HSPA1B','DNAJB1','JUNB','DDIT3','ATF3',
      'BDNF','PCSK1','CRTC1','CBX3','SATB2','SYT1','SYP','RPLP0','ACTB','GAPDH','NPTX2','NPTX1','BAG3','CHGB','CHGA','GRIA1',
      'GRIA2','NEDD4','NMNAT1','NMNAT2','NMNAT3','WWC1','GABBR1','SEC11C','SARM1','NAMPT','SULF1','HTR4','MAFB']
def writepack(p,**a):
    if p.exists():
        with np.load(p,allow_pickle=False)as data:
            assert set(a)==set(data.files)
            for k,v in a.items():np.testing.assert_array_equal(v,data[k])
        return
    temp=p.with_suffix('.nuevo.npz')
    assert all(v.dtype.kind not in 'OV'for v in a.values())
    np.savez_compressed(temp,**a)
    with np.load(temp,allow_pickle=False)as data:
        for k,v in a.items():np.testing.assert_array_equal(v,data[k])
    temp.replace(p)
@lru_cache(maxsize=1)
def sites():
    x,probes,u,v=layout()
    assert x.columna.is_unique
    keep=x.indice|x.vecino|x.externo|x.frecuencia|x.chr.eq('chr18')|x.columna.isin(probes.values())
    y=x.loc[keep,['columna','chr','lo','hi']].set_index('columna')
    w={'VGF_breve':('chr7',101165356,101165856),'VGF_completa':('chr7',101165142,101166235),'VGF_tss':('chr7',101165467,101165668)}
    y=pd.concat([y,pd.DataFrame.from_dict(w,orient='index',columns=y.columns)])
    assert len(y)<300 and y.index.is_unique and y.loc[probes['VGF']].to_list()==y.loc['VGF_breve'].to_list()
    return y
def findrefs(d):
    r=json.loads((d/'tar.json').read_text())
    known={q['destino']:q for q in r if q['destino']}
    needed=['conteos.h5','frags.tsv.gz']
    for k in needed:
        assert k in known and (d/k).stat().st_size==known[k]['bytes'],(d.name,k)
    assert hexdig(d/'conteos.h5')==known['conteos.h5']['sha256']
    if 'frags.tsv.gz.tbi'not in known:
        pysam.tabix_index(str(d/'frags.tsv.gz'),seq_col=0,start_col=1,end_col=2,zerobased=True,force=True,keep_original=True)
    else:assert hexdig(d/'frags.tsv.gz.tbi')==known['frags.tsv.gz.tbi']['sha256']
    assert (d/'frags.tsv.gz.tbi').exists()
    return known
def cleantext(arr):
    return pd.Index(arr).str.replace(r'^(GRCh38|hg38|Homo_sapiens)[_-]+','',regex=True)
def reads(d):
    with h5py.File(d/'conteos.h5')as f:
        m=f['matrix'];ft=m['features']
        ids=cleantext(ft['id'].asstr()[:])
        labels=cleantext(ft['name'].asstr()[:])
        genre=pd.Index(ft['feature_type'].asstr()[:])
        genome=pd.Index(ft['genome'].asstr()[:])
        nuclei=pd.Index(m['barcodes'].asstr()[:])
        shape=tuple(map(int,m['shape'][:]))
        assert nuclei.is_unique and shape==(len(labels),len(nuclei))
        print(d.name,shape,len(m['data']),list(genome.unique())[:6],flush=True)
        a=sparse.csr_matrix((m['data'][:],m['indices'][:],m['indptr'][:]),shape=shape[::-1])
        assert a.data.min()>0 and a.dtype.kind in 'iu' and a.has_canonical_format
    orig=genre=='Gene Expression'
    good=orig&ids.str.fullmatch(r'ENSG[0-9]+([.][0-9]+)?')
    assert 18000<good.sum()<90000 and ids[good].is_unique
    full=a[:,good]
    q=labels[good];key=ids[good]
    assert set(GLUT+GABA+MAIN+['NEFM'])<=set(q)
    for g in GLUT+GABA+MAIN+['NEFM']:assert (q==g).sum()==1,g
    peak=(genre=='Peaks')&(genome.str.contains(r'GRCh38|hg38'))
    if peak.sum()==0 and len(genome.unique())==1:peak=genre=='Peaks'
    assert peak.sum()>1000
    count=lambda b:np.asarray(b.sum(axis=1,dtype=np.int64)).ravel()
    gg=count(full)
    uall=count(a[:,orig])
    assert np.all(gg<=uall)
    f=count(a[:,peak])
    pp=np.diff(a[:,peak].indptr)
    mito=count(full[:,q.str.startswith('MT-')])
    fields={'umi':gg,'genes':np.diff(full.indptr),'umi_otra':uall-gg,'f_picos':f,'n_picos':pp,'mt':mito}
    return full,q,key,nuclei,fields
def frags(d,nuclei):
    obs=sites()
    z=np.zeros((len(nuclei),len(obs)),dtype=np.int32)
    tips=np.zeros_like(z)
    codes={s:i for i,s in enumerate(nuclei)}
    hits=np.zeros(len(obs),np.int64)
    with pysam.TabixFile(str(d/'frags.tsv.gz'))as tf:
        contigs={k:src for k,src in zip(cleantext(tf.contigs),tf.contigs,strict=True)if k.startswith('chr')}
        assert {'chr7','chr18'}<=set(contigs),list(contigs)[:9]
        for j,(k,r) in enumerate(obs.iterrows()):
            if r.chr not in contigs:raise KeyError(r.chr)
            l=int(r.lo);h=int(r.hi)
            for data in tf.fetch(contigs[r.chr],l,h):
                s=data.split('\t',5)
                if len(s)<4:raise ValueError('Fragmento')
                left=int(s[1]);right=int(s[2])
                assert left<h and right>l
                hits[j]+=1
                idx=codes.get(s[3])
                if idx is not None:
                    z[idx,j]+=1
                    tips[idx,j]+=int(l<=left<h)+int(l<right<=h)
    assert z.sum()>500 and z.sum()<=hits.sum()
    i,j=obs.index.get_indexer([layout()[1]['VGF'],'VGF_breve'])
    np.testing.assert_array_equal(z[:,i],z[:,j])
    return obs,z,tips,hits
def define(full,q,info):
    def total(genes):
        idx=[np.flatnonzero(q==k).item()for k in genes]
        return np.asarray(full[:,idx].sum(axis=1,dtype=np.int64)).ravel()
    a=total(GABA);b=total(GLUT)
    ix=(info['umi']>=1000)&(info['genes']>=500)
    tags={'original':np.ones_like(ix,dtype=bool),'qc':ix}
    nefm=total(['NEFM'])
    for k in (1,2):
        tags['gaba'+str(k)]=ix&(a>=k)&(b==0)
        tags['glu'+str(k)]=ix&(b>=k)&(a==0)
    tags['doble']=ix&(b>0)&(a>0)
    tags['sin']=ix&(b==0)&(a==0)
    tags['ambiguo']=ix&~(tags['gaba2']|tags['glu2'])
    tags['glu_pos']=tags['glu2']&(nefm>0)
    tags['glu_neg']=tags['glu2']&(nefm==0)
    for tag in ('qc','gaba2','glu2'):
        tags[tag+'4k']=tags[tag]&(info['umi']>=4000)
        tags[tag+'atac']=tags[tag]&(info['n_picos']>=1000)
        tags[tag+'mt']=tags[tag]&(info['mt']<.1*info['umi'])
    assert np.array_equal(ix.astype(int),tags['gaba2'].astype(int)+tags['glu2'].astype(int)+tags['ambiguo'].astype(int))
    return tags
def process(row,prune=False):
    d=prefix(row)
    mark=d/'medido.json'
    if mark.is_file():
        checked=json.loads(mark.read_bytes())
        assert all(hexdig(d/f)==sha for f,sha in checked['productos'].items())
        assert checked['referencia']==row['url']
        if prune:cleanup(row)
        return
    src=findrefs(d)
    full,q,idx,barcodes,fields=reads(d)
    tags=define(full,q,fields)
    pos,frag,ends,hits=frags(d,barcodes)
    groups=np.array(list(tags),dtype=str)
    c=np.vstack(list(tags.values())).astype(np.int32)
    sumc=lambda a:c.astype(np.int64)@a
    totals=np.asarray((sparse.csr_matrix(c,dtype=np.int64)@full).toarray())
    on=full.copy();on.data=np.ones_like(full.data)
    det=np.asarray((sparse.csr_matrix(c,dtype=np.int64)@on).toarray())
    np.testing.assert_array_equal(totals.sum(axis=1),sumc(fields['umi']))
    np.testing.assert_array_equal(det.sum(axis=1),sumc(fields['genes']))
    assert det.shape==totals.shape and (det<=totals).all()
    assert np.all(det<=c.sum(1)[:,None])
    ft=np.array(list(fields),dtype=str)
    gmetrics=np.column_stack(list(fields.values()))
    writepack(d/'sumas.npz',clases=groups,n=c.sum(axis=1),gene=q.to_numpy(dtype=str),ensg=idx.to_numpy(dtype=str),val=totals,det=det,
                    sites=pos.index.to_numpy(dtype=str),frag=sumc(frag),inc=sumc(frag>0),ends=sumc(ends),tip=sumc(ends>0),hits=hits,
                    qc=ft,depth=sumc(gmetrics))
    panel,ctrl=gene_set()
    keep=q.isin(set(MORE)|set(MAIN)|panel|ctrl)
    assert keep.sum()<1450
    writepack(d/'resumen.npz',clases=groups,selection=c.astype(bool),gene=q[keep].to_numpy(dtype=str),ensg=idx[keep].to_numpy(dtype=str),
                  arn=full[:,keep].toarray(),qc=ft,metrics=gmetrics,sites=pos.index.to_numpy(dtype=str),atac=frag,cortes=ends)
    products={k:hexdig(d/k)for k in ['sumas.npz','resumen.npz','tar.json','recepcion.json']}
    cmeta={'referencia':row['url'],'productos':products,'captura':datetime.datetime.now(datetime.timezone.utc).isoformat()}
    tmp=mark.with_suffix('.nuevo')
    tmp.write_text(json.dumps(cmeta));tmp.rename(mark)
    print('Medidos',d.name,len(barcodes),int(tags['qc'].sum()),int(tags['gaba2'].sum()),int(tags['glu2'].sum()),len(q),flush=True)
    if prune:cleanup(row)
def cleanup(row):
    d=prefix(row)
    assert d.parent==ROOT90/'multi'and d.name==('m%03d_t%d'%(row['grupo'],row['dia']))and not d.is_symlink()
    ok=json.loads((d/'medido.json').read_bytes())
    assert ok['referencia']==row['url']and all(hexdig(d/k)==v for k,v in ok['productos'].items())
    manifest=json.loads((d/'recepcion.json').read_text())
    tr=json.loads((d/'tar.json').read_text())
    assert manifest['url']==row['url']and (d/'conteos.h5').is_file()
    sizes={r['destino']:r['bytes']for r in tr if r['destino']}
    sizes['fuente.tar.gz']=manifest['bytes']
    # Liberar solamente copias temporales propias de las descargas reconstruibles.
    for key in ('fuente.tar.gz','frags.tsv.gz','frags.tsv.gz.tbi'):
        path=d/key
        if not path.exists():continue
        assert path.parent.resolve()==d.resolve() and path.is_file()and not path.is_symlink()
        if key in sizes:assert path.stat().st_size==sizes[key]
        path.unlink()
def run():
    rows=cohort()
    for arg in sys.argv[1:]:
        if arg.startswith('-'):continue
        start,sep,end=arg.partition(':')
        for k in range(int(start),int(end)if sep else int(start)+1):
            row=rows[k]
            if '--adquirir'in sys.argv and not (prefix(row)/'tar.json').exists():inspect1(row)
            process(row,'--archivar'in sys.argv)
            gc.collect()
if __name__=='__main__':run()
