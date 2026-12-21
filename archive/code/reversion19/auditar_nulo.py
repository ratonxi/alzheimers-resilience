"""Negative control. Requires auditar_mito.py, auditar_ml.py and their dependencies.
Folds are paired within label permutation. Sigmoidal predictions are held in memory only.
This simulated pipeline fixes feature counts by design. It does NOT estimate the bias
of a fitted model by subtraction and is not the global null of the original study.
"""
from auditar_ml import *
RANDOM=30734
N=96
def matrices(g,i,j):
 a=KNNImputer(n_neighbors=5)
 t=a.fit_transform(g[i]);v=a.transform(g[j])
 assert t.shape[1]==g.shape[1]
 return t,v
def one(u,rep,kcv=8):
 base=30734+rep
 y=np.random.default_rng(base).permutation(u['y'])
 folds=split(u,'aleatoria',42,y)
 cols=u['global'].columns
 XX=u['global'].to_numpy()
 f=KNNImputer(n_neighbors=5).fit_transform(XX)
 G=screen(u,np.arange(len(y)),y)
 mito=G.loc[u['allgenes']]
 targets=sorted(mito.nsmallest(258,'pEB').index)
 forced=u['g'].loc[:,targets].to_numpy(dtype=float)
 zz=KNNImputer(n_neighbors=5).fit_transform(forced)
 res=dict(rep=rep,semilla=base,positivos=int(y.sum()),de_bh=int(G.qEB.lt(.05).sum()),mito_bh=int(mito.qEB.lt(.05).sum()))
 sl=cols.isin(u['lists']['RFE'])
 for name,z in [('permuta_258',f),('fuerza_258',zz)]:
  mask=select_rfe(z,y,n=43)
  for mode,sc in [('sin_rfe',z),('global',z[:,mask]),('fijas',z[:,sl] if name=='permuta_258' else None)]:
   if sc is None:continue
   res[name+'_'+mode]=raw_scores(sc,y,'global')['test_auc'].mean()
  res[name+'_global_cruda']=raw_scores(z[:,mask],y,'raw')['test_auc'].mean()
  if rep<kcv:
   m2=select_rfe(z,y)
   res[name+'_rfecv_genes']=int(m2.sum())
   res[name+'_rfecv_global']=raw_scores(z[:,m2],y,'global')['test_auc'].mean()
   res[name+'_rfecv_global_cruda']=raw_scores(z[:,m2],y,'raw')['test_auc'].mean()
 tmp=[]
 for i,j in folds:
  S=screen(u,i,y).loc[u['allgenes']]
  a=sorted(S.nsmallest(258,'pEB').index)
  g=u['g'][a].to_numpy(dtype=float)
  vals=dict(bh=int(S.qEB.lt(.05).sum()))
  for name,z in [('permuta_258',XX),('fuerza_258',g)]:
   t,v=matrices(z,i,j)
   sel=select_rfe(t,y[i],43)
   for label,xm in [('dentro',sel),('sin_rfe_dentro',np.ones(258,dtype=bool))]:
    b,p=scoring(t[:,xm],v[:,xm],y,i,j)
    vals[name+'_'+label]=b['auc']
   b,p=scoring(t[:,sel],v[:,sel],y,i,j,False)
   vals[name+'_dentro_cruda']=b['auc']
  tmp.append(vals)
 z=pd.DataFrame(tmp)
 res['max_mito_bh_dentro']=int(z.bh.max())
 res.update(z.drop(columns=['bh']).mean().to_dict())
 return res
def summarize(d):
 out=[]
 for c in d.columns:
  if c in ['rep','semilla','positivos']:continue
  t=d[c].dropna()
  if not len(t):continue
  out.append(dict(metodo=c,n=len(t),media=t.mean(),sd=t.std(),mediana=t.median(),p025=t.quantile(.025),p975=t.quantile(.975),minimo=t.min(),maximo=t.max(),ge_080=int(t.ge(.8).sum()),ge_088=int(t.ge(.88).sum())))
 return pd.DataFrame(out)
def nullrun(u,folder,until=N):
 folder.mkdir(exist_ok=True,parents=True)
 dest=folder/'ml_nulo.tsv'
 vals=[]
 if dest.exists():
  d=pd.read_csv(dest,sep='\t')
  assert np.array_equal(d.rep,np.arange(len(d))) and (d.semilla==d.rep+RANDOM).all()
  vals=d.to_dict('records')
 for i in range(len(vals),until):
  start=time.time()
  v=one(u,i)
  vals.append(v)
  print(i+1,round(time.time()-start,1),'s',v['mito_bh'],*(round(v[k],4) for k in ['permuta_258_global','permuta_258_dentro','fuerza_258_global','fuerza_258_dentro']),flush=True)
  df=pd.DataFrame(vals)
  tmp=dest.with_suffix('.tmp')
  df.to_csv(tmp,sep='\t',index=False,float_format='%.12g');tmp.replace(dest)
 if len(vals)==until:
  res=summarize(pd.DataFrame(vals));res.to_csv(folder/'ml_nulo_resumen.tsv',sep='\t',index=False,float_format='%.12g')
  print(res[['metodo','n','media','mediana','p025','p975']].round(5).to_string(index=False))
if __name__=='__main__':
 parser=argparse.ArgumentParser(description=__doc__)
 parser.add_argument('folder',type=Path)
 parser.add_argument('--download',action='store_true')
 parser.add_argument('--out',type=Path,required=True)
 parser.add_argument('--reps',type=int,default=N)
 opt=parser.parse_args()
 if not __debug__:raise SystemExit('Run without -O')
 with threadpool_limits(1):
  u=load(*(get(opt.folder,i,opt.download) for i in [0,1,2]))
  nullrun(u,opt.out,opt.reps)
