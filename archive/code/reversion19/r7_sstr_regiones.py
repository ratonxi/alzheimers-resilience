"""Lectura reproducible de las 29 matrices SEA-AD, incluidas todas las subclases y regiones."""
from r7_sstr_lector import *
from r7_sst_lector import TARGET
RTS=TARGET+['RELN','LAMP5','LHX6','PROX1','ADARB2','HCRTR1','HCRTR2','SST','SSTR3','BDNF','CUX2','SCG5','SLC17A6','BCL11B','GFAP','LPL','GHRHR','CXCL14','SLC18A2','SLC6A4','CRHR1','IL7R','HTR1A','OXTR','HTR2A','NPY1R','NPY2R','NPY5R','GALR1','GALR2','GALR3','GPR17','VIPR1','VIPR2','ADCYAP1R1','ADCYAP1','GRP','GRPR','NTSR1','NTSR2','PENK','OPRM1','OPRK1','OPRD1','TACR1','TACR2','TACR3','CACNA1B','CACNA1A','KCNJ2','KCNJ12','GRIK1','GABRG2','SLC17A8','RORB','FEZF2','PAX6','GADL1','GFRAL']
RTS=list(dict.fromkeys(RTS))
def scan(folder,cache,entries):
 if cache.exists():return
 blocks=[]
 start=time.monotonic();known=None
 for rel,item in entries.sort_index().iterrows():
  file=folder/rel
  with file.open('rb') as f:assert file.stat().st_size==item.bytes and hashlib.file_digest(f,'sha256').hexdigest()==item.sha256
  with h5py.File(file)as h:
   g=pd.Index(h['var/index'].asstr()[:]);assert g.is_unique
   if known is None:known=g
   else:assert known.equals(g)
   genes=[k for k in RTS if k in g]
   obs={'region':'Brain Region','clase':'Subclass','sub':'Supertype','n':'Number of nuclei','tipo':'method','falla':'experiment_component_failed','neurona':'Class','id':'Donor ID'}
   tab=pd.DataFrame({k:np.asarray(field(h,t))for k,t in obs.items()})
   X=h['X'];ix=g.get_indexer(genes)
   assert X.shape==(len(tab),len(g)) and tab.n.min()>0 and set(tab.falla).issubset({True,False})
   b=X.chunks[0]*max(1,270//X.chunks[0])
   n=len(tab);data=np.empty((n,len(genes)),np.uint32);tot=np.zeros(n,np.int64)
   for i in range(0,n,b):
    v=X[i:i+b];vals=v.astype(np.uint32)
    assert np.array_equal(v,vals)
    data[i:i+b,:]=vals[:,ix];tot[i:i+b]=vals.sum(axis=1)
   tab['u']=tot
   blocks.append(pd.concat([tab,pd.DataFrame(data,columns=genes)],axis=1))
   print(file.stem,len(tab),int(tab.n.sum()),round(time.monotonic()-start,1),flush=True)
 join=pd.concat(blocks,ignore_index=True);assert join.n.sum()==6013346 and len(join)==117743
 join['grupo']=pd.factorize(join.pop('id'),sort=True)[0]
 assert join.grupo.min()>=0 and join.grupo.nunique()==84
 tmp=cache.with_suffix('.tmp')
 join.to_parquet(tmp,index=False)
 tmp.replace(cache)
 print('No disponibles',sorted(set(RTS)-set(genes)),flush=True)
if __name__=='__main__':
 from origenes import C
 folder=Path('../datos16/sea')
 a=pd.read_csv(folder/'descargas.tsv',sep='\t').set_index('ruta')
 a=a.loc[a.index.str.startswith('pseudobulk/')]
 assert len(a)==29
 scan(folder,C/'r7_auditoria/regiones_receptores.parquet',a)
