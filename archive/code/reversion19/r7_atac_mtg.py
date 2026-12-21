from r7_sst_lector import *
from r7_bw_lector import refs
from r7_atac_sst import MARKS
BOTH=MARKS+'CCK SSTR4 AL049651.1 AL049651.2 SSTR2 LAMP5 LHX6 GABBR1 GABBR2 VIP PVALB KCNJ3 KCNJ6'.split()
def scan(path,cache,mode,names=None):
 out=cache/('mtg_'+mode+'_locus.parquet')
 if out.exists():
  print('Ya existe',out.name,flush=True)
  return
 with h5py.File(path)as h:
  start=time.monotonic()
  meta={'grupo':'Donor ID','clase':'Subclass','sub':'Supertype','u':'Number of UMIs','tipo':'method','ad':'Overall AD neuropathological Change','referencia':'Neurotypical reference','falla':'experiment_component_failed','key':'sample_id'}
  if mode=='atac':meta.update({'aceptada':'Used in ATAC analysis','peaks':'Number of detected peaks','frag':'Number of fragments'})
  else:meta.update({'aceptada':'Used in analysis','g':'Genes detected'})
  top=pd.DataFrame({k:field(h,key)for k,key in meta.items()})
  top['grupo']=pd.factorize(top.grupo,sort=True)[0]
  assert top.key.is_unique and top.grupo.ge(0).all()
  if mode=='rna':
   X=h['layers/UMIs'];genes=pd.Index(h['var/index'].asstr()[:]);names=BOTH
  else:
   X=h['X'];genes=pd.Index(h['var/_index'].asstr()[:])
  ptr=X['indptr'][:];n=len(ptr)-1
  assert n==len(top)
  idx=genes.get_indexer(names);assert idx.min()>=0 and len(set(idx))==len(idx)
  lu=np.full(len(genes),-1,np.int32);lu[idx]=np.arange(len(idx))
  Y=np.zeros((n,len(idx)),np.uint32)
  R=np.zeros(n,np.float64)
  for i in range(0,n,1200):
   j=min(i+1200,n);lo=ptr[i];hi=ptr[j]
   index=X['indices'][lo:hi];q=lu[index];k=np.flatnonzero(q>=0)
   v=X['data'][lo:hi];pick=v[k];y=pick.astype(np.uint32)
   assert np.array_equal(pick,y)
   ins=ptr[i:j+1]-lo
   row=np.searchsorted(ins,k,side='right')-1+i
   np.add.at(Y,(row,q[k]),y)
   ok=np.diff(ins)>0
   if ok.any():R[np.flatnonzero(ok)+i]=np.add.reduceat(v,ins[:-1][ok])
   if i%60000==0:print(mode,j,'de',n,'en',round(time.monotonic()-start,1),flush=True)
  top['suma']=R
  top['distintos']=np.diff(ptr)
  print(mode,'QC',np.mean(top.peaks==top.distintos)if mode=='atac'else np.mean(R==top.u),len(idx),flush=True)
  z=pd.concat([top,pd.DataFrame(Y,columns=names)],axis=1)
 tmp=out.with_suffix('.tmp')
 z.to_parquet(tmp,index=False)
 tmp.replace(out)
def select(file,src,output):
 r=refs(src)
 with h5py.File(file)as h:
  names=h['var/_index'].asstr()[:]
 p=pd.Series(names).str.extract('([^:]+):([0-9]+)-([0-9]+)')
 p.columns=['c','a','b'];p.a=p.a.astype(int);p.b=p.b.astype(int)
 ans=[]
 for row in r.itertuples():
  tss=row.tss-1;rad=8000 if row.chr=='chr20'else 2000
  for k in p[(p.c==row.chr)&(p.a<tss+rad)&(p.b>tss-rad)].itertuples():
   ans.append(dict(pico=names[k.Index],gen=row.gen,tss=row.tss,sentido=row.hebra,delta_inicio=k.a-tss,delta_fin=k.b-1-tss,abs_centro=abs((k.a+k.b-1)/2-tss),contiene=k.a<=tss<k.b))
 a=pd.DataFrame(ans).sort_values(['gen','abs_centro'])
 a.to_csv(output/'r7_sstr_atac_coordenadas.tsv',sep='\t',index=False)
 return sorted(a.pico.unique())
if __name__=='__main__':
 from origenes import C,F,R,OLD
 import sys
 folder=C/'r7_auditoria';at=OLD/'SEAAD_MTG_ATACseq_all-nuclei.2026-12-08.h5ad'
 if sys.argv[1]=='rna':scan(C.parent/'resiliencia_20261216/regiones'/MTG,folder,'rna')
 else:scan(at,folder,'atac',select(at,F,R))
