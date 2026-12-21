from extra_l4 import *
from extraer_geo import PANELG,matrix
from transferir import apply,normx,rare
from programas import *
from aprendizaje import encode
def prepare_metadata(h):
 keys=['Donor','Assay','Disease.Group','Brain.Region','Braak.stage','Sex','Age','SORT','PMI.hr.','RIN','Major_celltypes','author_annotation','NP.Diagonis','Amyloid','total_counts','n_genes','pct_counts_mt','sample']
 m=pd.DataFrame({k:readcol(h['obs'],k) for k in keys})
 m.columns=['id','tech','class_dx','reg','Braak','sex','age','sort','pmi','rin','major','label','dx','ab','total','g','mt','sample']
 m['reg']=m.reg.astype(str).map({'Frontal Cx (BA9)':'BA9','Precuneous (BA7)':'BA7','Primary Visual Cx (BA17)':'BA17'})
 m['braak']=m.Braak.astype(str).map({s:j for j,s in enumerate(['0','I','II','III','IV','V','VI'])})
 assert m.reg.notna().all() and m.braak.notna().all()
 for k in ['age','rin','pmi','total','g','mt']:m[k]=pd.to_numeric(m[k],errors='coerce')
 print('metodos',m.groupby(['reg','tech','sort'],observed=True).id.nunique().to_dict())
 print('edad, control de calidad',m[['age','total','mt','g','pmi','rin']].median().to_dict())
 print('coherencia',m.groupby('id',observed=True)[['age','sex','braak','class_dx','dx']].nunique().max().to_dict(),m.groupby(['id','reg'],observed=True)['sample'].nunique().value_counts().to_dict())
 print('categorias inhibidoras',m[m.major.astype(str)=='Inhibitory'].label.astype(str).value_counts().to_dict())
 m.to_parquet(root/'meta.parquet',index=False)
 return m
def features():
 with h5py.File(dst,'r',rdcc_nbytes=32*1024**2) as h:
  m=prepare_metadata(h)
  ann=pd.DataFrame({0:readcol(h['var'],'ENSEMBLE GENE'),1:readcol(h['var'],'genes')})
  print('duplicadas',ann[0].duplicated().sum(),ann[1].duplicated().sum())
  gg='SST GAD1 GAD2 SLC17A7 SLC32A1 LHX6 PVALB VIP GRIA1 GRIA2 NTRK2 NPY RBFOX3'.split()
  cols=[PANELG.index[PANELG.simbolo==g][0] for g in gg]
  res=m.copy()
  for k in ['counts','spliced','unspliced']:
   g=h['layers'][k];ip=g['indptr'][:];shape=g.attrs['shape']
   assert g.attrs['encoding-type']=='csr_matrix' and len(ip)==len(m)+1
   n=[];counts=[];mt=[];det=[];t0=time.time();fn=root/'panel46.bin'
   if k=='counts':f=open(fn,'wb')
   for i in range(0,len(m),8192):
    j=min(i+8192,len(m));sl=slice(ip[i],ip[j])
    values=g['data'][sl]
    assert np.all(values>=0) and np.array_equal(values,values.astype('int32'))
    X=sparse.csr_matrix((values.astype('int32'),g['indices'][sl],(ip[i:j+1]-ip[i]).astype('int32')),shape=(j-i,len(ann)));X.eliminate_zeros()
    p,umis,ugen,mt1,cover,index,nmt=matrix(ann,'spot',X)
    assert set(cols)<=set(cover)
    if i==0:print(k,'panel',len(cover),nmt)
    if k=='counts':p.tofile(f)
    counts.append(p[:,cols]);n.append(umis);det.append(ugen);mt.append(mt1)
    if (i//8192)%10==0:print(k,j,int(time.time()-t0))
   if k=='counts':f.close()
   cnt=np.vstack(counts)
   for jj,gen in enumerate(gg):res[k+'_'+gen]=cnt[:,jj]
   res[k+'_n']=np.concatenate(n)
   if k=='counts':
    res['genes']=np.concatenate(det)
    res['frac_mito']=np.concatenate(mt)/np.maximum(res.counts_n,1)
    print('acuerdo conteo',np.mean(res.counts_n==m.total),np.mean(m.g==res.genes),np.corrcoef(res.counts_n,m.total)[0,1])
    np.save(root/'panel46_cols.npy',cover)
  print('consistencia recuentos',np.mean(res.counts_n==(res.spliced_n+res.unspliced_n)),np.mean(res.counts_SST==(res.spliced_SST+res.unspliced_SST)))
  res.to_parquet(root/'rna46.parquet',index=False)
def classify():
 r=pd.read_parquet(root/'rna46.parquet');x=np.memmap(root/'panel46.bin',mode='r',dtype='uint16',shape=(len(r),len(PANELG)))
 models=[dict(np.load(DATA/f'modelo_rna_{f}.npz')) for f in range(7)]
 pred=[];confidence=[];votes=[];det=[]
 for i in range(0,len(r),8192):
  pp=[];kk=[]
  for nn in models:
   xx=x[i:i+8192][:,nn['sel']]
   z=(normx(xx)-nn['mean'])/nn['sd']
   p=apply(np.maximum(z@nn['W']+nn['b'],0)@nn['U']+nn['d'],nn['cal'])
   pp.append(p);kk.append((xx>0).sum(axis=1))
  ps=np.stack(pp);avg=ps.mean(axis=0);pr=avg.argmax(1)
  votes.append((ps.argmax(axis=2)==pr[None,:]).sum(0))
  det.append(np.min(kk,axis=0));confidence.append(avg.max(axis=1));pred.append(pr)
 r['pred']=np.concatenate(pred);r['votes']=np.concatenate(votes);r['covered']=np.concatenate(det);r['prob']=np.concatenate(confidence)
 r['qc']=(r.counts_n>=1000)&(r.genes>=500)&(r.frac_mito<.05)
 r['ok']=(r.votes>=5)&(r.covered>=10)&(r.prob>=.9)
 r['rare']=rare(r.counts_n.to_numpy(),r.counts_SST.to_numpy(),4000)
 r['rare1500']=rare(r.counts_n.to_numpy(),r.counts_SST.to_numpy(),1500)
 r['authorS']=r.label.astype(str).str.contains(r'SST',regex=False)
 print(r.groupby('tech',observed=True)[['qc','ok','prob','authorS']].mean())
 r.to_parquet(root/'pred46.parquet',index=False)
if __name__=='__main__':
 if '--meta' in sys.argv:
  with h5py.File(dst if dst.exists() else Remote(),'r') as h:prepare_metadata(h)
 else:
  if not (root/'rna46.parquet').exists():features()
  classify()
