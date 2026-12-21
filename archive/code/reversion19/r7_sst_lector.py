from r7_sstr_lector import *
SST='SEAAD_Sst_HIP_MEC_LEC_ITG_MTG_FI_STG_DFC_AnG_V1C_RNAseq_final-nuclei.2026-06-22.h5ad'
ATAC='SEAAD_Sst_HIP_LEC_MTG_FI_DFC_AnG_V1C_ATACseq_final-nuclei.2026-12-08.h5ad'
TARGET=GENES+'CREB1 BDNF GAD1 GABBR2 FOSL2 JUN MEF2C STMN2 CAMK2A NR4A1 GRIA2 GRIA4 NLGN2 SLC17A6 GPHN NRXN1 SYT7 RIMS1 VAMP2 TBC1D24 PCSK1N C1QA RIMS2 STX1A NSF SYT4 FURIN PLAT NPTX1 KIF5A CHRM2 KCNB1 KCNIP1 GABRA3 PCLO BSN UNC13A UNC13B UNC13C UNC13D RAB27A RAB27B RAB3C RAB3D NCALD SCAMP5 NAPB NAPEPLD ADCY1 GRM1 CALB1 CALB2 NEFL SNAP91 GPHN ARF1 GNAS GNAZ MAN2A1 SYT9 VAMP1 SYT2 SYT10 SCGN INA CAMK2B PDE4B PDE4D FOSL1 KLF2 NR4A2 NR4A3 EGR3 EGR4 NPAS3 ETV5 DUSP1 ATF3 HSPA1A HSPB1 HIF1A'.split()
TARGET=list(dict.fromkeys(TARGET))
def nuclei(file,out):
 if out.exists():return
 start=time.monotonic()
 with h5py.File(file)as h:
  genes=pd.Index(h['var/index'].asstr()[:]);assert genes.is_unique
  ix=genes.get_indexer(TARGET)
  assert min(ix)>=0
  raw=h['layers/UMIs'];x=h['X'];ptr=raw['indptr'][:]
  assert np.array_equal(ptr,x['indptr'][:])
  n=len(ptr)-1
  meta={'region':'Brain Region','sub':'Supertype','u':'Number of UMIs','g':'Genes detected','tipo':'method','ad':'Overall AD neuropathological Change','referencia':'Neurotypical reference','falla':'experiment_component_failed','aceptada':'Used in analysis','mito':'Fraction mitochondrial UMIs','doblete':'Doublet score','neurona':'Class','key':'sample_id'}
  top=pd.DataFrame({k:field(h,key)for k,key in meta.items()})
  top['grupo']=pd.factorize(field(h,'Donor ID'),sort=True)[0]
  assert top.grupo.min()>=0 and top.key.is_unique
  lib=top.u.to_numpy()
  lookup=np.full(len(genes),-1,np.int32);lookup[ix]=np.arange(len(ix))
  result=np.zeros((n,len(ix)),np.uint32);tot=np.zeros(n,np.float64)
  delta=[];delta_log=[];step=1800
  for i in range(0,n,step):
   j=min(n,i+step);a=ptr[i];b=ptr[j]
   cols=raw['indices'][a:b];counts=raw['data'][a:b]
   off=ptr[i:j+1]-a
   v=lookup[cols];sel=np.flatnonzero(v>=0)
   rows=np.searchsorted(off,sel,side='right')-1+i
   vals=counts[sel]
   assert np.array_equal(vals,vals.astype(np.uint32)) and (vals>0).all()
   np.add.at(result,(rows,v[sel]),vals.astype(np.uint32))
   tot[i:j]=np.add.reduceat(counts,off[:-1])
   assert np.array_equal(cols,x['indices'][a:b])
   z=x['data'][a:b][sel];dz=np.log1p(vals*1.e4/lib[rows])
   delta.append(np.max(abs(z-vals)));delta_log.append(np.max(abs(z-dz)))
   if i%(step*30)==0:print(j,'de',n,'en',round(time.monotonic()-start,1),'s',flush=True)
  print(len(top),'UMI frente a total',np.mean(lib==tot),'genes',np.mean(np.diff(ptr)==top.g),'escala log',max(delta_log),'escala cruda',max(delta),flush=True)
  top['total']=tot
  t=pd.concat([top,pd.DataFrame(result,columns=TARGET)],axis=1)
 tmp=out.with_suffix('.partial')
 t.to_parquet(tmp,index=False)
 tmp.replace(out)
if __name__=='__main__':
 from origenes import C,OLD
 nuclei(OLD/SST,C/'r7_auditoria'/'sst_amplio.parquet')
