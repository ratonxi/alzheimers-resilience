from r7_syp_perfiles import *
FIVE=['TMSB4X','RAB3B','NDRG4','NELL2','RBMS3']
RABS=['RAB3A','RAB3B','RAB3C','RAB3D','RAB27A','RAB27B','RPH3A','RIMS1','RIMS2','SYP','SYT1','STXBP1','SNAP25','SCG2','SCG3','CADPS','SYT7','VAMP2','VAMP1','GAD1','GAD2','SLC32A1','CCK','GAPDH','MALAT1','ACTB','NTRK2']
PANEL=list(dict.fromkeys(FIVE+RABS+MARKS+'''RAB3GAP1 RAB3GAP2 RAB3IP RAB3IL1 RABIF RABEP1 RABEP2 MADD DENND1A GDI1 GDI2 RAB26 RAB11A RAB5A RAB5B RAB7A RAB10 STMN2 SNRPN SCAMP1 SCAMP2 SCAMP5 RABAC1 RAPGEF4 RPH3AL
UNC13A UNC13B UNC13C UNC13D RIMS3 RIMS4 CPLX1 CPLX2 SYT2 SYT10 SV2A SV2B SV2C SLC17A7 ATP6V1A ATP6V1D ATP6V0A1 ATP6V0C ATP6V0D1 ATP6V0E1 ATP6V1B2 ATP6AP1 CNR1 DAGLA MGLL ABHD6 NAPEPLD FAAH RGS4 GABBR1 GABBR2 ADORA1
RELN CALB1 NPY CRH PNOC PVALB VIP NDNF SLC6A1 GRIA2 GRIK1 ERBB4 NRG1 SLITRK3 GPHN DLG4 ARC SHANK1 HOMER1 SNAP91 NPTX1 NPTX2 NRXN1 NRXN2 NRXN3 NR4A1 GRIN2A CAMK2A
LAMP5 LHX6 SSTR2 SSTR4 VGF SST AL049651.2 AL049651.1 NEFL MAPT SLC17A8 ADARB2 KCNIP1 SATB2 RBFOX3 JUNB FOSL1 DUSP1 TUBB3 SYN2 SLC12A5 CX3CL1 DDIT3 CAP2 RSRP1 RPLP0 PPIA RPL13A RBFOX1 RPLP1 B2M HSPA1A HSPB1 NEAT1 BDNF EGR3 NTRK2 GRIA1
STX1A STX1B PCLO SYNGR1 SYNGR3 SYT11 SNAP23 SLC6A11 HTR1A TNR CPLX3 RAB11B CALM1 CALM2 GRIA4 NLGN2 ROBO1 TBR1 CHODL TAC1 TAC3 NRGN SLC1A3 GFAP MBP AIF1'''.split()))
def run(src,cache):
 p=cache/'sst_rab_plus.parquet'
 if p.exists():return
 start=time.monotonic();t=load(cache)
 with h5py.File(src)as h:
  genes=pd.Index(h['var/index'].asstr()[:]);gg=[k for k in PANEL if k not in t and k in genes]
  print('Genes adicionales',len(gg),'no medibles',set(PANEL)-set(genes),flush=True)
  ix=genes.get_indexer(gg)
  n=len(t)
  assert np.array_equal(field(h,'sample_id'),t.key)
  raw=h['layers/UMIs'];ptr=raw['indptr'][:]
  lu=np.full(len(genes),-1,np.int32);lu[ix]=np.arange(len(ix))
  X=np.zeros((n,len(gg)),np.uint32)
  for i in range(0,n,1600):
   j=min(n,i+1600);lo=ptr[i];hi=ptr[j];ii=raw['indices'][lo:hi];v=raw['data'][lo:hi]
   z=lu[ii];k=np.flatnonzero(z>=0)
   rows=np.searchsorted(ptr[i:j+1]-lo,k,side='right')-1+i
   a=v[k].astype(np.uint32);assert np.array_equal(a,v[k])
   np.add.at(X,(rows,z[k]),a)
   if i%40000==0:print(j,'de',n,'en',round(time.monotonic()-start,1),flush=True)
 y=pd.DataFrame(X,columns=gg)
 g=pd.read_parquet(cache/'perfiles_genes.parquet')
 with np.load(cache/'perfiles_anchos.npz')as f:
  idx=f['idx']
  m=sparse.csr_matrix((f['v'].astype(np.int32),f['i'].astype(np.int32),f['tr']),shape=(len(idx),len(g)))
  cols=pd.Index(g.gen).get_indexer(gg)
  assert min(cols)>=0 and np.array_equal(m[:,cols].toarray(),y.loc[idx,gg].to_numpy())
 y.to_parquet(p,index=False)
 print('OK',flush=True)
def load_more(cache):
 a=load(cache)
 b=pd.read_parquet(cache/'sst_rab_plus.parquet')
 assert not set(b.columns)&set(a.columns)
 return pd.concat([a,b],axis=1)
if __name__=='__main__':
 from origenes import C,OLD
 run(OLD/SST,C/'r7_auditoria')
