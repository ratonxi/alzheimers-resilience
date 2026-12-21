from r6_pan_sea_lee import OUT,EXTRA
from r6_maduro_lee import *
from r6_nppc_lee import NPGEN
from r6_geo_in import check
from r6_base import digest
CONTROL='''SYTL1 SYTL2 SYTL3 SYTL4 SYTL5 SYT2 STOML2 SLP2 RAB27A RAB27B RAB3A RAB3B RAB3C RAB3D RAB3IP RAB3GAP1 RPH3A DOC2A DOC2B UNC13A UNC13B GAD1 STXBP1 STXBP6 RIMS1 RIMS2 RIMS3 SV2B CPLX1 CPLX2 VAMP2 NGFR ELAVL3 RBFOX3 DLG4 
AQP4 GFAP SLC1A2 SLC1A3 ALDH1L1 GLUL APOE CLU LPL C1QA CSF1R AIF1 ITGAM LAMP1 MOG MBP PLP1 PDGFRA P2RY12 EGR3 NR4A1 BDNF NEFH NEFL STMN2 SYNGAP1 NTRK2 NTRK3 
LHX6 KCNIP1 RELN LAMP5 ADARB2 TAC1 PENK CALB1 PVALB NPPC NPPA NPPB NPR1 NPR2 NPR3 FURIN CORIN MME PRKG1 GAD2 SLC32A1 GAD1 CRHR2 UNC5C ZZZ3 EXTL2 HSPB1 KCNJ3 KCNJ6 SHC3 FAM171B FAM171A2 GABBR1 GABBR2'''.split()
def dest(name):return OUT/('escala_'+name+'.parquet')
def process():
 t=old(A46)
 markers=sorted(set(tab('r6_pan_cuatro').query('q_global<=0.05').gen))
 wanted=list(dict.fromkeys(GENES+NPGEN+EXTRA+CONTROL+markers))
 with h5py.File(H5,'r',rdcc_nbytes=32*1024**2)as h:
  genes=pd.Index(h['var/genes'].asstr()[:]); assert genes.is_unique
  ix=genes.get_indexer(wanted);used=ix[ix>=0];lab=np.asarray(wanted)[ix>=0]
  print(len(t),len(used),'faltan',np.asarray(wanted)[ix<0].tolist(),flush=True)
  for tag in ['spliced','unspliced','counts']:
   if dest(tag).exists():continue
   g=h['layers'][tag];ip=g['indptr'][:];shape=g.attrs['shape']
   assert g.attrs['encoding-type']=='csr_matrix' and len(ip)==len(t)+1
   cn=np.zeros((len(t),len(used)),np.int32);nn=np.zeros(len(t),np.int64)
   for i in range(0,len(t),4096):
    j=min(i+4096,len(t));sl=slice(ip[i],ip[j])
    v=g['data'][sl];assert np.array_equal(v,v.astype(np.int32)) and v.min()>=0
    x=sparse.csr_matrix((v.astype('int32'),g['indices'][sl],(ip[i:j+1]-ip[i]).astype('int32')),shape=(j-i,len(genes)))
    cn[i:j]=x[:,used].toarray()
    nn[i:j]=x.sum(axis=1).A1
    if i%102400==0:print(tag,j,flush=True)
   q=pd.DataFrame(cn,columns=lab);q['n']=nn
   check(t,q,tag+'_')
   r=pd.read_parquet(file(A46,tag));gs=q.columns.intersection(r.columns)
   assert np.array_equal(q[gs].to_numpy(),r[gs].to_numpy())
   tmp=dest(tag).with_suffix('.partial')
   q.to_parquet(tmp,index=False,compression='zstd');tmp.replace(dest(tag))
   del cn,q,r
 a=pd.read_parquet(dest('counts'))
 for i in range(0,len(a.columns),50):
  g=list(a.columns[i:i+50])
  assert np.array_equal(a[g].values,pd.read_parquet(dest('spliced'),columns=g).values+pd.read_parquet(dest('unspliced'),columns=g).values)
 print('SUMA comprobada',a.shape,flush=True)
 save(pd.DataFrame([dict(capa=k,genes=a.shape[1]-1,n=len(a),huella=digest(dest(k))) for k in ['counts','spliced','unspliced']]),'r6_syt_lee')
if __name__=='__main__':process()
