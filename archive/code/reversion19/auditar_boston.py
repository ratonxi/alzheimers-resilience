"""Independent aggregate audit of Zenodo 13222113. No study-specific modules or identity-level output.
Run python auditar_boston.py manuscript.h5ad Table_S1.xlsx after extracting the authors' archive.
Dependencies are numpy, h5py and openpyxl. Optional --verify-h5 reads the 40 GB file an extra time.
"""
import argparse,hashlib,h5py,itertools,json,math,sys
from pathlib import Path
import numpy as np
from openpyxl import load_workbook
from collections import Counter
FSHA='12fc25df3f20fb3aefafd0c1597f554b4d83dba329b560cd55fb697780a9f175'
TSHA='f0958852e74591cb33c0177d33358e2876cd02e92e83da803f3b79eca8221592'
def sha(p):
 with open(p,'rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def decode(obs,key):
 a=obs[key]
 if isinstance(a,h5py.Group):
  cat=a['categories'].asstr()[:]
  i=a['codes'][:]
  assert i.min()>=0 and i.max()<len(cat)
  return cat[i]
 return a.asstr()[:]
def compute(h5ad,excel,verify=False):
 assert sha(excel)==TSHA,'Check version of Table_S1.xlsx'
 assert Path(h5ad).stat().st_size==40046231122
 if verify:assert sha(h5ad)==FSHA
 book=load_workbook(excel,read_only=True,data_only=True)
 records={}
 for sheet in ['donor_information','sample_information']:
  a=iter(book[sheet].values);cols=next(a)
  records[sheet]=[dict(zip(cols,row)) for row in a if row[0] is not None]
 sx={int(w['Donor ID']):w['Sex']=='F' for w in records['donor_information']}
 assert len(sx)==len(records['donor_information'])==30
 keys=[(int(w['Donor_ID']),w['Brain_Region']) for w in records['sample_information']]
 assert len(keys)==len(set(keys))==125
 book.close()
 with h5py.File(h5ad,'r') as f:
  obs=f['obs'];labels=decode(obs,'celltype')
  counter=Counter(labels)
  assert len(counter)==20 and len(labels)==1111850
  inh=['Lamp5','Vip','Chandelier','Sst','Pvalb','Sncg','Pax6','Lamp5 Lhx6']
  extra=['ITG/PFC L4 RMST','V2/1 L4 LINC02055']
  n8=sum(counter[x] for x in inh);ne=sum(counter[x] for x in extra)
  eight=sum(sum(g)==449016 for g in itertools.combinations(counter.values(),8))
  counts={'all':len(labels),'8_inhibitory':n8,'12_other':len(labels)-n8,'two_L4':ne,'8_plus_two':n8+ne,'sets_of_8':math.comb(len(counter),8),'sets_of_8_equal_to_449016':eight}
  conv={'BA20':'ITG','BA46':'PFC','EC':'EC','V1':'V1','V2':'V2'}
  lookup={k:i for i,k in enumerate(keys)}
  lab=np.array([lookup[int(i),conv[r]] for i,r in zip(decode(obs,'DonorID'),decode(obs,'Region'))],dtype=np.int16)
  assert len(set(lab))==125
  samples=decode(obs,'Sample')
  assert len(set(zip(samples,lab)))==len(set(samples))==125
  umi=obs['total_counts'][:].astype(np.int64)
  tot=np.bincount(lab,weights=umi,minlength=125)
  var=list(f['var']['_index'].asstr()[:]);target=['XIST','RPS4Y1','DDX3Y','KDM5D','UTY','EIF1AY']
  assert all(var.count(g)==1 for g in target)
  translate=np.full(len(var),-1,dtype=np.int8)
  for j,g in enumerate(target):translate[var.index(g)]=j
  X=f['X'];assert X.attrs['encoding-type']=='csr_matrix'
  ptr=X['indptr'][:]
  sums=np.zeros((125,len(target)),dtype=np.int64)
  # Direct indexing into CSR. Each selected entry is mapped by binary search to a nucleus and thence to its sample.
  for lo in range(0,len(lab),4096):
   hi=min(len(lab),lo+4096)
   a,b=ptr[lo],ptr[hi];g=translate[X['indices'][a:b]]
   ix=np.flatnonzero(g!=-1)
   who=np.searchsorted(ptr[lo:hi+1],ix+a,side='right')+lo-1
   values=X['data'][a:b];part=values[ix].astype(np.int64)
   assert np.all(ptr[who]<=ix+a) and np.all(ix+a<ptr[who+1])
   assert np.array_equal(np.add.reduceat(values,ptr[lo:hi]-a,dtype=np.int64),umi[lo:hi])
   np.add.at(sums,(lab[who],g[ix]),part)
   if lo%(4096*64)==0:print('checked',hi,'of',len(lab),file=sys.stderr,flush=True)
 x=sums[:,0];y=sums[:,1:].sum(axis=1)
 calculated=np.array([x0>y0 for x0,y0 in zip(x,y)])
 table=np.array([sx[i] for i,r in keys])
 assert not (x==y).any()
 agree=(calculated==table)
 def summarize(v,actual):
  groups={i:set() for i in sx}
  for (i,_),p in zip(keys,v):groups[i].add(bool(p))
  return {'regions_in_agreement':int((v==actual).sum()),'regions_in_disagreement':int((v!=actual).sum()),'internally_consistent':sum(len(set0)==1 for set0 in groups.values()),'all_regions_disagree':sum(sx[i] not in choices for i,choices in groups.items())}
 tests={'XIST_larger_than_sum_Y':calculated,'XIST_above_16_CPM':x*1.e6>16*tot,'sum_Y_below_16_CPM':y*1.e6<16*tot}
 for j,g in enumerate(target[1:]):tests['XIST_larger_than_'+g]=x>sums[:,1+j]
 return {'source':'10.5281/zenodo.13222113','h5_sha_verified':verify,'n_cells':len(lab),'total_umi':int(tot.sum()),'classes':counts,'donors':len(sx),'samples':len(keys),'diagnostics':{k:summarize(v,table) for k,v in tests.items()},'by_region':{region:int(np.sum((~agree)&np.array([r==region for _,r in keys]))) for region in sorted(set(r for _,r in keys))}}
if __name__=='__main__':
 arg=argparse.ArgumentParser()
 arg.add_argument('h5ad');arg.add_argument('xlsx');arg.add_argument('--verify-h5',action='store_true');arg.add_argument('--output')
 cfg=arg.parse_args()
 result=json.dumps(compute(cfg.h5ad,cfg.xlsx,cfg.verify_h5),indent=2,sort_keys=True)
 print(result)
 if cfg.output:Path(cfg.output).write_text(result+'\n',encoding='utf-8')
