from replicar import *
def measure():
 root=DIR/'GSE220442'
 a=pd.read_csv(root/'GSE220442_metadata.csv.gz',index_col=0)
 a['bc']=[str(i).split('-')[0] for i in a.index]
 assert not a.duplicated(['patientID','bc']).any()
 allp=[];allg=[]
 for dest in (root/'panel').glob('*.npz'):
  v=np.load(dest);patient=dest.stem.replace('-','_')
  p=a[a.patientID==patient].set_index('bc').copy();idx=pd.Index([i.split('-')[0] for i in v['bc']]).get_indexer(p.index)
  assert (idx>=0).all() and np.array_equal(v['n'][idx],p.nCount_Spatial)
  name=['SST','PVALB','VIP','LHX6','GAD1','GAD2','SLC32A1','SLC17A7','RBFOX3','NPY','GRIA1','GRIA2','CUX2','RORB']
  for gen in name:p[gen]=v['X'][idx,PANELG.index[PANELG.simbolo==gen][0]].astype(int)
  p['GAD']=p.GAD1+p.GAD2;p['neu']=p.GAD+p.SLC17A7
  p['punto']=1
  t=p.groupby(['patientID','category','Layer'],observed=True)[['punto','nCount_Spatial','GAD','neu']+name].sum().reset_index()
  allp.append(t)
 z=pd.concat(allp,ignore_index=True);save(z,'visium_capas');q=z[z.Layer.str.startswith('Layer')].copy()
 q=q[q.Layer!='Layer 1'].copy()
 assert q.groupby('patientID').Layer.nunique().min()==5
 for gen in ['SST','PVALB','VIP','GAD','LHX6','SLC17A7','NPY','CUX2','RORB']:
  for ref in ['nCount_Spatial','GAD','neu']:
   if gen==ref:continue
   for mode in ['dos_a_seis','superiores','profundas','suma']:
    r=q.copy()
    if mode=='superiores':r=r[r.Layer.isin(['Layer 2','Layer 3'])]
    if mode=='profundas':r=r[r.Layer.isin(['Layer 5','Layer 6'])]
    if mode=='suma':r=r.groupby(['patientID','category'])[[gen,ref]].sum().reset_index()
    r['nivel']=(r[gen]+.5)/(r[ref]+1)
    subj=r.groupby(['patientID','category']).nivel.mean().reset_index()
    logy=np.log(subj.nivel);dx=subj.category.eq('AD')
    rho,p,n=exact(dx,logy)
    allg.append([gen,ref,mode,len(logy),rho,p,n,100*np.expm1(logy[dx].mean()-logy[~dx].mean())])
 o=pd.DataFrame(allg,columns=['gen','denominador','capas','n','rho','p','permutaciones','dif_pct'])
 save(o,'visium');print(o[(o.gen=='SST')].round(4).to_string(index=False))
if __name__=='__main__':measure()
