"""Lectura acotada de una selección de columnas de SEA-AD. No exporta identificadores."""
from pathlib import Path
import numpy as np,pandas as pd,h5py,time,hashlib
MTG='SEAAD_MTG_RNAseq_final-nuclei.2026-06-22.h5ad'
GENES=('SSTR1 SSTR2 SSTR3 SSTR4 SSTR5 CCKAR CCKBR C3AR1 NTRK2 KCNJ3 KCNJ5 KCNJ6 KCNJ9 GNAI1 GNAI2 GNAI3 GNAO1 '
       'VGF CCK SST TAC1 NPY CRH PNOC CORT VIP PVALB RPH3A RAB3A CADPS CADPS2 SCG2 SCG3 PCSK1 PCSK2 CPE KIF1A CHGA CHGB '
       'CAP2 DDIT3 RSRP1 LONP1 NRXN3 NRXN2 NRXN1 NPTX2 NPTXR SYP SYN1 SYT1 SNAP25 STXBP1 GAD1 GAD2 SLC32A1 SLC17A7 '
       'ATP6V1D ATP6V1A ATP6V0A1 GRIN2A DLG4 GRIN2B SLC12A5 SLC12A2 GABBR1 GABBR2 GABRA1 GABRA2 GABRA5 '
       'FOS NPAS4 EGR1 ARC JUNB EGR2 FOSB BDNF DUSP4 DUSP6 ACTB GAPDH MALAT1 RBFOX3 SYN2 SLC6A1').split()
def field(h,key):
 col=h['obs'][key]
 if isinstance(col,h5py.Group):
  keys=col['categories']
  tags=keys.asstr()[:]if keys.dtype.kind in 'SO'else keys[:]
  idx=col['codes'][:]
  return pd.Categorical.from_codes(idx,tags)
 return col.asstr()[:] if col.dtype.kind in 'SO'else col[:]
def extract(path,dest):
 t0=time.monotonic()
 if dest.exists():
  print('Ya existe',dest.name);return
 with h5py.File(path)as h:
  names=pd.Index(h['var/index'].asstr()[:])
  assert names.is_unique
  node=h['layers/UMIs']
  assert node.attrs['encoding-type']=='csr_matrix'
  ptr=node['indptr'][:].astype(np.int64)
  n=len(ptr)-1
  assert n==1178694 and np.all(np.diff(ptr)>0)
  meta={'clase':'Subclass','sub':'Supertype','u':'Number of UMIs','g':'Genes detected','tipo':'method','ad':'Overall AD neuropathological Change','referencia':'Neurotypical reference','falla':'experiment_component_failed','aceptada':'Used in analysis','mito':'Fraction mitochondrial UMIs','doblete':'Doublet score','neurona':'Class'}
  top=pd.DataFrame({k:field(h,key)for k,key in meta.items()})
  top['grupo']=pd.factorize(field(h,'Donor ID'),sort=False)[0]
  assert top.grupo.min()>=0 and top.groupby('grupo').referencia.nunique().max()==1
  print('Donantes',top.grupo.nunique(),'núcleos',len(top),flush=True)
  print(top.groupby(['referencia','tipo'],observed=True).grupo.nunique().to_dict(),flush=True)
  genes=[k for k in GENES if k in names]
  print('Ausentes',sorted(set(GENES)-set(genes)),flush=True)
  idx=names.get_indexer(genes)
  lookup=np.full(len(names),-1,np.int16);lookup[idx]=np.arange(len(idx))
  counts=np.zeros((n,len(genes)),np.uint32)
  tot=np.zeros(n,np.uint32)
  step=2400
  for i in range(0,n,step):
   j=min(n,i+step);a=ptr[i];b=ptr[j]
   col=node['indices'][a:b]
   data=node['data'][a:b]
   out=lookup[col];take=np.flatnonzero(out>=0)
   rows=np.searchsorted(ptr[i:j+1]-a,take,side='right')-1+i
   vals=data[take].astype(np.uint32)
   assert np.array_equal(data[take],vals) and vals.min()>0
   np.add.at(counts,(rows,out[take]),vals)
   sums=np.add.reduceat(data,ptr[i:j]-a)
   tot[i:j]=sums.astype(np.uint32)
   assert np.array_equal(tot[i:j],sums)
   if i%(step*75)==0:print(j,'de',n,'en',round(time.monotonic()-t0,1),'s',flush=True)
  top['total']=tot
  print('Coincidencias UMI',(top.total==top.u).mean(),'genes detectados',(top.g==np.diff(ptr)).mean(),flush=True)
  assert (counts.sum(axis=1)<=tot).all() and (top.g==np.diff(ptr)).mean()>.95
  all0=pd.concat([top,pd.DataFrame(counts,columns=genes)],axis=1)
 temp=dest.with_suffix('.partial')
 all0.to_parquet(temp,index=False)
 temp.replace(dest)
 print('Segundos',round(time.monotonic()-t0,1),flush=True)
if __name__=='__main__':
 from origenes import C
 cache=C/'r7_auditoria';cache.mkdir(parents=True,exist_ok=True)
 extract(C.parent/'resiliencia_20261216/regiones'/MTG,cache/'mtg_sstr.parquet')
