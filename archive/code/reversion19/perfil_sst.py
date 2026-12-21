from sea_datos import *
from patch_myo import patch,jack,PCH,FEATURES
from sklearn.metrics import roc_auc_score
HIGH={'Sst_2','Sst_9','Sst_11','Sst_20','Sst_22','Sst_23','Sst_25'}
def centers():
 blk=individual('Sst')[0]
 use=(blk['Brain Region'].isin(['MTG','DFC'])&blk.method.eq(V3)&~blk.experiment_component_failed)
 a=blk[use].copy()
 ix=a.groupby(['Brain Region','id','Supertype']).ngroup()
 arr=blk.fila_0.map(ix).fillna(-1).astype(int).to_numpy()
 s=a.assign(group=ix).groupby('group').agg(region=('Brain Region','first'),persona=('id','first'),subtipo=('Supertype','first'),n=('n','sum'),prof=('suma_X','sum'))
 cache=C/'sst_centros.npz'
 keep=s.n>=5
 if cache.is_file():
  raw=np.load(cache)
  assert np.array_equal(raw['ix'],arr)
  y=raw['y']
 else:
  y=np.zeros((len(s),36601),np.uint32)
  with h5py.File(SEA/'pseudobulk/Sst.h5ad') as f:
   X=f['X'];chunk=X.chunks[0]*2
   for lo in range(0,len(arr),chunk):
    b=arr[lo:lo+chunk];h=b>=0
    if not h.any():continue
    M=X[lo:lo+chunk][h].astype(np.uint32)
    assert np.array_equal(blk.suma_X.iloc[lo:lo+chunk].to_numpy()[h],M.sum(axis=1))
    np.add.at(y,b[h],M)
  assert np.array_equal(y.sum(axis=1),s.prof)
  np.savez_compressed(cache,y=y,ix=arr)
 g=genes()
 single=(~g.simbolo.duplicated(keep=False))&g.simbolo.notna()
 z=s[keep].reset_index(drop=True)
 prof=y[keep][:,single]/z.prof.to_numpy()[:,None]*1.e6
 return z,pd.DataFrame(np.log2(prof+.5),columns=g.simbolo[single].to_numpy())
def choose(z,v,allowed):
 p=z.region.eq('MTG')
 f=v.loc[p].groupby(z.subtipo[p]).mean()
 assert len(f)==16 and set(f.index)&HIGH==HIGH
 good=f.columns.isin(allowed)&(f.max(axis=0).to_numpy()>=np.log2(5.5))
 y=f.loc[:,good]
 m=y.index.isin(HIGH)
 r=(y[m].mean()-y[~m].mean()).sort_values(ascending=False)
 return r
def applying(v,h,pos,neg):
 w=v[pos+neg]
 if h is None:h=w
 m=h.mean();s=h.std(ddof=1)
 z=(w-m)/s.where(s>0)
 return z[pos].mean(axis=1)-z[neg].mean(axis=1)
def go():
 z,v=centers()
 d,e=patch()
 t=d[d.correcto&d.tipo.eq('SST')].copy()
 x=e.loc[t.index].astype(float)
 exclude=set(pd.read_csv(PCH/'vgic_genes.csv')['HGNC symbol'].dropna())|{'SST','PVALB','GAD1','GAD2','VIP','SYT2'}
 allowed=[p for p in set(v.columns)&set(x.columns) if p not in exclude and not p.startswith(('MYO','MYH'))]
 y=choose(z,v,allowed)
 marker=[];f=[];assoc=[];loo=[];types=[]
 lengths=[10,25,50,100]
 for k in lengths:
  pos=y.index[:k].tolist();neg=y.index[-k:].tolist()
  for name in pos+neg:marker.append(dict(n=k,gen=name,dif=y[name],signo='alta' if y[name]>0 else 'resto',varia=x[name].std()>0))
  assert len(pos)==len(neg)==k
  t['perfil']=applying(x,None,pos,neg)
  for mode in ['calidad','tipo','ambos','extenso','persona','capa','bruto']:
   for tag,hh in [('completa',t),('cultivo',t[t.condition=='culture'])]:
    if tag=='cultivo' and mode not in ['calidad','tipo']:continue
    for metrics in [FEATURES,['MYO5B']]:
     res=jack(hh,'perfil',mode,ys=metrics,bootstrap=(k==25 and mode in ['calidad','tipo'] and tag=='completa'))
     assoc.extend([dict(genes=k,muestra=tag,**r) for r in res])
  for typ,group in t.groupby('subtipo'):
   types.append(dict(genes=k,tipo=typ,n=len(group),personas=group.Donor.nunique(),perfil=group.perfil.mean(),myo=group.MYO5B.mean()))
 # Independent donor folds when transferring the ordering to DFC.
 cv=pd.Series(np.arange(z.persona.nunique())%5,index=np.sort(z.persona.unique()))
 for fold in range(5):
  train=(z.region=='MTG')&z.persona.map(cv).ne(fold)
  test=(z.region=='DFC')&z.persona.map(cv).eq(fold)
  assert not (set(z.persona[train])&set(z.persona[test]))
  ranking=choose(z[train],v[train],allowed)
  for k in lengths:
   pos=ranking.index[:k].tolist();neg=ranking.index[-k:].tolist()
   ypred=applying(v[test],v.loc[train,pos+neg],pos,neg)
   obs=z.subtipo[test].isin(HIGH)
   myo=v.loc[test,'MYO5B']
   loo.append(dict(genes=k,pliegue=fold,personas=z.persona[test].nunique(),filas=len(ypred),auc=roc_auc_score(obs,ypred),
    balanceado=roc_auc_score(obs,ypred,sample_weight=1/z.subtipo[test].map(z.subtipo[test].value_counts())),
    rho_myo=stats.spearmanr(myo,ypred).statistic))
 a=pd.DataFrame(assoc)
 b=a.loc[(a.muestra=='completa')&(a.ajuste.isin(['calidad','tipo']))&(a.medida!='MYO5B')].copy()
 for label,i in b.groupby('ajuste').groups.items():
  b.loc[i,'holm24']=holm(b.loc[i].p)
 a['holm24']=b.holm24
 a['q_global']=bh(a.p)
 save(pd.DataFrame(marker),'perfil_genes');save(a,'perfil_patch');save(loo,'perfil_dfc');save(types,'perfil_tipos')
 print(pd.DataFrame(loo).groupby('genes')[['auc','rho_myo']].mean())
 print(report(a[(a.muestra=='completa')&a.ajuste.isin(['calidad','tipo'])&a.genes.eq(25)],'ajuste medida r p holm holm24'))
if __name__=='__main__':go()
