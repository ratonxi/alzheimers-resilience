from r7_sst_lector import *
from scipy import sparse
DCV='VGF SCG2 SCG3 PCSK1 PCSK2 CPE CADPS CADPS2 RPH3A SYT4 SYT7 SST CHGA CHGB'.split()
SSV='SYP SYN1 SYT1 SNAP25 STXBP1 GAD1 GAD2 SLC32A1'.split()
PROCESS='CREB1 NPAS4 BDNF FOS EGR1 ARC NTRK2 GRIA4 FURIN PLAT'.split()
MARKS=DCV+SSV+PROCESS
OTHER='CCK GABBR1 GABBR2 KCNJ3 KCNJ6 SSTR1 SSTR2 SSTR3 SSTR4 SSTR5 AL049651.2 SLC12A5 GABRA5 DDIT3 CAP2 NRXN3 NRXN1 NPTX2 RAB3A RAB3C SYT2 STX1A BSN RIMS1 VAMP2 GRIN2A RELN GAD2'.split()
ALL=list(dict.fromkeys(MARKS+OTHER))
def build(names,hg):
 bp=pd.DataFrame({'s':names}).s.str.extract('([^:]+):([0-9]+)-([0-9]+)')
 assert not bp.isna().any().any()
 c=bp[0].to_numpy();mid=(bp[1].astype(float)+bp[2].astype(float)).to_numpy()/2.
 cols=[];arr=[]
 if 'AL049651.2'not in hg.gen.to_list():
  hg=pd.concat([hg,pd.DataFrame(dict(gen=['AL049651.2','AL049651.2'],chrom='chr20',start=23030862,end=23039241,tss=[23030862,23037300]))])
 for g in ALL:
  idx=hg[hg.gen==g]
  for k,span in [('cuerpo',50000),('dentro',0),('promotor',2000),('cercano',500)]:
   mask=np.zeros(len(c),bool)
   for v in idx.itertuples():
    a,b=(v.tss,v.tss)if k in ['promotor','cercano']else (v.start,v.end)
    mask|=(c==v.chrom)&(mid>=a-span)&(mid<=b+span)
   cols.append(g+'__'+k);arr.append(mask)
 D=np.column_stack(arr).astype(np.int32)
 return cols,sparse.csr_matrix(D),D.sum(axis=0)
def extract_atac(file,hg,cache,out):
 nm=cache/'atac_sst.parquet'
 if nm.exists():return
 start=time.monotonic()
 with h5py.File(file)as h:
  X=h['X'];ptr=X['indptr'][:];n=len(ptr)-1
  names=h['var/_index'].asstr()[:]
  assert n==102243 and X.attrs['encoding-type']=='csr_matrix'
  a=pd.DataFrame(dict(key=field(h,'sample_id'),region_atac=field(h,'Brain Region'),frag=field(h,'Number of fragments'),observados=field(h,'Number of detected peaks'),leidos=np.diff(ptr)))
  assert (a.key.is_unique and a.frag.gt(0).all() and (a.leidos>0).all())
  cols,M,count=build(names,hg)
  pd.DataFrame(dict(campo=cols,picos=count)).to_csv(out/'r7_sst_picos.tsv',index=False,sep='\t')
  total=np.zeros(n,np.float64);Y=np.empty((n,len(cols)),np.int64)
  for i in range(0,n,1400):
   j=min(i+1400,n);lo=ptr[i];hi=ptr[j]
   v=X['data'][lo:hi];idx=X['indices'][lo:hi]
   assert np.array_equal(v,v.astype(np.int32)) and np.all(v>0)
   U=sparse.csr_matrix((v.astype(np.int32),idx,ptr[i:j+1]-lo),shape=(j-i,len(names)))
   Y[i:j]=(U@M).toarray()
   total[i:j]=np.add.reduceat(v,ptr[i:j]-lo)
   if i%28000==0:print(j,'de',n,'en',round(time.monotonic()-start,1),flush=True)
 a['cuenta_total']=total
 assert (Y>=0).all()and Y.max()<2**31
 a=pd.concat([a,pd.DataFrame(Y.astype(np.int32),columns=cols)],axis=1)
 tmp=nm.with_suffix('.tmp')
 a.to_parquet(tmp,index=False);tmp.replace(nm)
 print('Coinciden las cuentas con picos leídos',np.mean(a.observados==a.leidos),'suma',int(total.sum()),flush=True)
if __name__=='__main__':
 from origenes import C,OLD,R
 extract_atac(OLD/ATAC,pd.read_parquet(OLD/'hg38.parquet'),C/'r7_auditoria',R)
