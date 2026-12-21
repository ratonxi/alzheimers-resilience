"""Control de los cuatro GWAS públicos de resiliencia NG00156. No usa genotipos particulares."""
from pathlib import Path
from r84_gen_origen import hash0,G,SRC
from r84_diseno import emit
import numpy as np,pandas as pd,sys,os
from contextlib import ExitStack
from collections import Counter
OUT=Path('d84/res')
GW=('COGRES','COGRES_NC','GLOBALRES','GLOBALRES_NC')
TAB=('S12','S14','S13','S15')
NA=10**9
GENES='SST VGF RUNX2 RAB3B NRXN3 NRN1 SCG2 SCG3 FOS EGR1 FOSB JUNB ARC BDNF NPAS4 CREB1 BACH1 BAG3 HSPA1A HSPA1B MALAT1 GAPDH RBFOX3 PVALB VIP LAMP5 CCK TTR HES4 RPH3A SYT1 SYP NPTX2 GAD1 GAD2 SLC32A1 SLC17A7 IGF1R NR4A3'.split()
THREE=['VGF','SCG2','RUNX2']
def tabla(p):return pd.read_csv(p,sep='\t',low_memory=False)
def panel():
    d=tabla(G/'genes_grch37.tsv')
    assert d.ENSG.is_unique
    z=d[d.gen.isin(GENES)].copy()
    assert len(z)==len(GENES)==39 and set(z.gen)==set(GENES)
    z['c']=pd.to_numeric(z.chr,errors='coerce').fillna(-1).astype(int)
    return z
def prepare():
    if (G/'control_ok.npz').exists():return check()
    origins=tabla(G/'origen_gwas.tsv').set_index('archivo')
    n=4840740
    pos=np.empty(n,np.int64);alleles=np.empty(n,'S12');probs=np.empty((n,4),float)
    switched=Counter()
    with ExitStack()as stack:
        ff=[]
        for key in GW:
            p=SRC/'gwas'/('Meta_autopsy_pet.'+key+'_b37_p-valueonly.txt')
            d=origins.loc[p.name]
            assert p.stat().st_size==d.bytes and hash0(p,'sha256')==d.SHA256 and hash0(p,'md5')==d.MD5_NIAGADS
            f=stack.enter_context(p.open('rb',buffering=2**20))
            assert f.readline().split()==b'CHR SNP BP EffectAllele AlternateAllele P'.split()
            ff.append(f)
        for i,t in enumerate(zip(*ff,strict=True)):
            head,v=t[0].rstrip().rsplit(None,1)
            c,snp,b,r,a=head.split()
            assert r!=a and 1<=int(c)<=22 and 0<int(b)<NA and len(r+a)<=12
            pos[i]=int(c)*NA+int(b)
            alleles[i]=min(r,a)+max(r,a)
            probs[i,0]=float(v)
            for j in (1,2,3):
                h,v=t[j].rstrip().rsplit(None,1)
                if h!=head:
                    assert h.split()==[c,snp,b,a,r]
                    switched[GW[j]]+=1
                probs[i,j]=float(v)
            if i%1000000==0:print(i,flush=True)
    assert i==n-1 and np.isfinite(probs).all()and np.all((probs>0)&(probs<=1))
    order=np.argsort(pos,kind='stable')
    pos=pos[order];alleles=alleles[order];probs=probs[order]
    assert np.all(np.diff(pos)>0)
    snp=np.isin(alleles,np.array([b'AC',b'AG',b'AT',b'CG',b'CT',b'GT']))
    emit(OUT,'gen_control_gwas',[dict(filas=n,posiciones_unicas=n,SNP=int(snp.sum()),cromosomas=len(np.unique(pos//NA)),**{key+'_canje':switched[key]for key in GW})])
    np.savez(G/'control_tmp.npz',pos=pos,pair=alleles,p=probs,snp=snp)
    (G/'control_tmp.npz').replace(G/'control_ok.npz')
    return check()
def load():
    with np.load(G/'control_ok.npz',allow_pickle=False)as z:return tuple(z[k] for k in ['pos','pair','p','snp'])
def check():
    pos,alleles,probs,snp=load()
    paper=tabla(G/'genetica_coeficientes_publicados.tsv')
    assert len(paper)==484
    ii=np.searchsorted(pos,(paper.CHR*NA+paper.BP).to_numpy(np.int64))
    assert np.array_equal(pos[ii],(paper.CHR*NA+paper.BP).to_numpy(np.int64))
    target=paper.meta_P.to_numpy()[:,None];p=probs[ii]
    same=np.abs(target-p)<=.005*np.maximum(target,p)
    rows=[]
    for j,k in enumerate(TAB):
        m=(paper.tabla==k).to_numpy()
        cnt=same[m].sum(0)
        assert cnt[j]==m.sum() and cnt.sum()==m.sum()
        rows.append(dict(suplemento=k,n=m.sum(),**dict(zip(GW,cnt,strict=True)),N_min=paper.meta_N[m].min(),N_max=paper.meta_N[m].max(),err_max=np.max(abs(target[m,0]/p[m,j]-1))))
    print(rows,flush=True)
    emit(OUT,'gen_control_poblaciones',rows)
    rows=[]
    for r in panel().itertuples():
        for margin in [0,10000,100000]:
            if 1<=r.c<=22:
                a,b=np.searchsorted(pos,[r.c*NA+max(1,r.inicio-margin),r.c*NA+r.fin+margin+1])
                sel=np.flatnonzero(snp[a:b])+a
            else:
                a=b=0;sel=[]
            for j,k in enumerate(GW):
                t=dict(gen=r.gen,ENSG=r.ENSG,chr=r.chr,desde=max(1,r.inicio-margin),hasta=r.fin+margin,margen=margin,prueba=k,n_total=b-a,n=len(sel))
                if len(sel):
                    ix=sel[np.argmin(probs[sel,j])]
                    t.update(b37=pos[ix]%NA,alelos=alleles[ix].decode(),p=probs[ix,j],p_region=min(1.,probs[ix,j]*len(sel)),p_panel=min(1.,probs[ix,j]*len(sel)*39*3*4))
                rows.append(t)
    emit(OUT,'gen_intervalos',rows)
if __name__=='__main__':prepare()
