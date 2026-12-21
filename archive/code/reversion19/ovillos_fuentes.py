from base import *
from scipy import sparse
import gzip,tarfile,h5py,io
from functools import lru_cache
TARGET='MAP1B SCG2 NRN1 VGF MPC2 MPC1 DBT PAFAH1B3 S100B GRHPR NDUFS8 SARM1 ATP8A1 MYH10 PRKCG PRKCE PDHA1 PDHB CAMK2A ITPKA DRD1 GRIA2 TSPAN7 MEG3 MAPT APP CCK NPTX2 SST SNCA KIBRA WWC1 DLAT SYP DLG4 ARC EGR1 FOS BDNF GAD1 RBFOX3 SLC17A7 GAD2'.split()
NEURO='MAP2 TUBB3 UCHL1 NEFL NEFH ENO2 NCAM1'.split()
EXC='SLC17A7 SATB2 CUX1 RORB TBR1 SLC17A6 CAMK2B'.split()
INH='GAD1 GAD2 SLC32A1 PVALB VIP SST'.split()
DIR=OLD/'cohortes'/'GSE129308'
def sources():
 prefix='https://ftp.ncbi.nlm.nih.gov/geo/'
 return [(F/'GPL570.annot.gz',prefix+'platforms/GPLnnn/GPL570/annot/GPL570.annot.gz'),
         (F/'GSE4757_series_matrix.txt.gz',prefix+'series/GSE4nnn/GSE4757/matrix/GSE4757_series_matrix.txt.gz'),
         (DIR/'GSE129308_series_matrix.txt.gz',prefix+'series/GSE129nnn/GSE129308/matrix/GSE129308_series_matrix.txt.gz'),
         (DIR/'GSE129308_RAW.tar',prefix+'series/GSE129nnn/GSE129308/suppl/GSE129308_RAW.tar')]
def getfiles():
 d=[]
 for p,url in sources():
  if not p.exists():
   p.parent.mkdir(parents=True,exist_ok=True)
   public(p.name,url,limit=400000000,root=p.parent)
  d.append(dict(archivo=p.name,bytes=p.stat().st_size,sha256=digest(p),origen=url))
 save(d,'ovillos_archivos')
def meta():
 f=DIR/'GSE129308_series_matrix.txt.gz'
 with gzip.open(f,'rt',encoding='utf-8') as fp:a=list(csv.reader(fp,delimiter='\t'))
 def info(tag):return next(r[1:] for r in a if len(r) and r[0]==tag)
 g=pd.DataFrame({'gsm':info('!Sample_geo_accession'),'titulo':info('!Sample_title')})
 for r in a:
  if len(r)>1 and r[0]=='!Sample_characteristics_ch1':
   k=r[1].split(':')[0];g[k]=[v.split(': ',1)[-1] for v in r[1:]]
 h=g.titulo.str.extract(r'^(\d+)-(MAP2|AT8)$');v=g[h[1].notna()].copy()
 v['pair']=h[0].astype('str');v['AT8']=h[1].eq('AT8')
 assert len(v)==16 and v.pair.nunique()==8 and not v.duplicated(['pair','AT8']).any()
 ctrls=g[g.titulo.str.match(r'^Control-\d+-MAP2$')].copy()
 assert len(ctrls)==8
 return v.sort_values(['pair','AT8']).reset_index(drop=True),ctrls.reset_index(drop=True)
def filemat(ar,name):
 with h5py.File(io.BytesIO(ar.extractfile(name).read()),'r') as h:
  s=h['matrix'];a=s['features/name'].asstr()[:];b=s['features/id'].asstr()[:]
  mat=sparse.csr_matrix((s['data'][:].astype('int32'),s['indices'][:],s['indptr'][:]),shape=tuple(s['shape'][:][::-1]))
  assert mat.data.min()>=0 and mat.max()<=1000000
  mat.sum_duplicates();mat.eliminate_zeros()
  return pd.Index(a),pd.Index(b),mat
def units(control=False):
 v,c=meta();v=c if control else v
 ref=None
 with tarfile.open(DIR/'GSE129308_RAW.tar','r') as ar:
  files={Path(x).name.split('_')[0]:x for x in ar.getnames()}
  assert len(files)==27
  for i,t in v.iterrows():
   names,ens,X=filemat(ar,files[t.gsm])
   if ref is None:ref=(names,ens)
   else:assert names.equals(ref[0]) and ens.equals(ref[1])
   yield int(i),names,ens,X
def gviews(names,X):
 depth=X.sum(axis=1).A1
 det=np.diff(X.indptr)
 ok=(det>=250)&(depth<=12000)
 ex=X[:,names.isin(EXC)].sum(axis=1).A1
 inh=X[:,names.isin(INH)].sum(axis=1).A1
 mit=X[:,names.str.startswith('MT-')].sum(axis=1).A1
 clean=ok&(mit/(depth+.1)<.05)
 neuronal=ok&(ex>0)&(inh==0)
 strict=ok&(ex>=2)&(inh==0)
 # Per-soma UMI bins. Keep common support within participant later.
 bins=np.digitize(depth,[500,750,1000,1300,1600,2000,2500,3200,4000,5000,7000,9000])
 return {'inicial':ok,'sin_filtro':depth>0,'mt':clean,'ex':neuronal,'ex2':strict},depth,det,bins
def qcbuild():
 v,c=meta();rows=[];mats={};tot=[];bins_m=[];bins_n=[];bins_tot=[];qc=[]
 for k in ['age','gender','pmi (hr)','rin','brain weight (gr)','brain region','ad stage','other pathology']:
  a=v.groupby('pair')[k].nunique()
  qc.append(dict(rasgo=k,pares=len(a),concordantes=a.eq(1).sum(),no_disponible=a.eq(0).sum()))
 save(qc,'ovillos_pares')
 for i,names,ens,X in units():
  mask,depth,det,bins=gviews(names,X)
  for tag,ok in mask.items():
   mats.setdefault(tag,[]).append(X[ok].sum(axis=0).A1)
   rec=dict(filtro=tag,n=ok.sum(),raw=X.shape[0],umi=depth[ok].sum(),med_umi=np.median(depth[ok]),genes=np.median(det[ok]),at8=bool(i%2))
   tot.append(rec)
  base=mask['inicial']
  u=np.array([X[base&(bins==j)].sum(axis=0).A1 for j in range(13)])
  assert np.array_equal(u.sum(axis=0),mats['inicial'][-1])
  bins_m.append(u);bins_tot.append(u.sum(axis=1))
  bins_n.append(np.bincount(bins[base],minlength=13))
  print('somas',i+1,flush=True)
 nv=pd.DataFrame(tot);out=[]
 for (tag,at),d in nv.groupby(['filtro','at8']):
  out.append(dict(filtro=tag,estado='AT8+' if at else 'AT8-',n=len(d),total_crudo=d.raw.sum(),total=d.n.sum(),min_celulas=d.n.min(),med_celulas=d.n.median(),med_umi=d.med_umi.median(),med_genes=d.genes.median(),umi=d.umi.sum()))
 save(out,'ovillos_cobertura')
 np.savez_compressed(C/'ovillos_somas.npz',genes=names.to_numpy(dtype='str'),ids=ens.to_numpy(dtype='str'),nbin=np.array(bins_n),bins=np.array(bins_m),tbin=np.array(bins_tot),**{s:np.array(v) for s,v in mats.items()})
 print(report(pd.DataFrame(qc)))
 print(report(pd.DataFrame(out).query('filtro in ["inicial","ex","ex2"]')))
def ent():
 with gzip.open(F/'GSE4757_series_matrix.txt.gz','rt',encoding='utf-8') as f:
  for line in f:
   if line.startswith('!Sample_title'):titles=next(csv.reader([line],delimiter='\t'))[1:]
   if line.startswith('!series_matrix_table_begin'):break
  a=pd.read_csv(f,sep='\t',index_col=0,nrows=54675)
 assert a.shape==(54675,20) and np.isfinite(a.values).all() and (a.values>0.).all()
 t=pd.DataFrame({'name':titles})
 t['pair']=t.name.map(lambda x:'-'.join(re.findall(r'\d+',re.split(r'normal|tangle',x)[0])))
 t['pos']=t.name.str.contains('tangle')
 assert t.pair.nunique()==10 and len(t)==20 and not t.duplicated(['pair','pos']).any()
 r=t.sort_values(['pair','pos'])
 with gzip.open(F/'GPL570.annot.gz','rt',encoding='utf-8',errors='replace') as f:
  for line in f:
   if line.startswith('!platform_table_begin'):break
  ann=pd.read_csv(f,sep='\t',usecols=['ID','Gene symbol'],dtype='str',quoting=3,index_col='ID')
 assert ann.index.is_unique and a.index.is_unique
 sym=ann['Gene symbol'].reindex(a.index)
 good=sym.notna()&sym.str.fullmatch(r'[A-Za-z0-9._-]+',na=False)&~sym.isin(['---','--','NA','-'])
 mat=np.log2(a.loc[good].iloc[:,r.index].T).reset_index(drop=True)
 return mat,sym[good]
if __name__=='__main__':
 getfiles();m,s=ent()
 print('sondas',m.shape,s.nunique(),flush=True)
 qcbuild()
