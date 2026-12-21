from sea_extreg import *
from razon_teorema import *
from sea_long import meta_l
def genome0(stem='Lamp5',reg='ITG'):
 d,x=row_e(stem,reg)
 gd=genes().copy()
 block,_,labels=individual(stem)
 take=block.method.eq(NREG[reg])&block['Brain Region'].eq(reg)&~block.experiment_component_failed
 path=C/('genoma_'+stem+'_'+reg+'.npz')
 if path.exists():
  z=np.load(path)
  assert np.array_equal(d.suma_X,z['tot']) and np.array_equal(z['use'],take)
  Y=z['Y'].astype(float)
 else:
  file=sea_file('pseudobulk/'+stem+'.h5ad')
  idx=d.index.get_indexer(block.id);idx=np.where(take,idx,-1)
  Y=np.zeros((len(d),len(gd)),np.uint64)
  with h5py.File(file) as h:
   X=h['X'];assert X.shape==(len(block),len(gd))
   for lo in range(0,len(idx),X.chunks[0]):
    k=idx[lo:lo+X.chunks[0]]
    if np.max(k)<0:continue
    M=X[lo:lo+len(k)].astype(np.uint64)
    for j in np.unique(k[k>=0]):Y[j]+=M[k==j].sum(axis=0)
  assert Y.max()<2**32 and np.array_equal(Y.sum(axis=1),d.suma_X)
  np.savez_compressed(path,Y=Y.astype(np.uint32),use=take,tot=d.suma_X)
  Y=Y.astype(float)
 assert np.array_equal(Y.sum(axis=1),d.suma_X)
 names=pd.Index(gd.simbolo.where(~gd.simbolo.duplicated(keep=False)&gd.simbolo.notna(),gd.Ensembl))
 assert names.is_unique
 ids=names.get_indexer(x.columns)
 assert min(ids)>=0 and np.array_equal(Y[:,ids],x.to_numpy())
 meta=gd.set_index(names)
 return d,pd.DataFrame(Y,index=d.index,columns=names),meta
def wide(d,m,meta,cc):
 y=d.dropna(subset=['AT8']+cc)
 x=m.loc[y.index]
 med=x.median(axis=0);zeros=x.eq(0).sum(axis=0)
 cols=x.columns[x.sum(0)>0]
 z=np.log2(x[cols].div(y.suma_X,axis=0)*1.e6+.5)
 inputs=y[['AT8']+cc].join(z)
 t=massfit(inputs,list(cols),'AT8',cc,True,True)
 t['Ensembl']=t.senal.map(meta.Ensembl)
 t['mediana']=t.senal.map(med);t['ceros']=t.senal.map(zeros);t['len']=t.senal.map(meta_l().length)
 t['media']=t.senal.map(z.mean());t['sdt']=t.senal.map(z.std())
 t['p_ols']=2*stats.t.sf(abs(t.r)*np.sqrt(t.gl/(1-t.r**2)),t.gl)
 t['p_rank_ols']=2*stats.t.sf(abs(t.r_rangos)*np.sqrt(t.gl/(1-t.r_rangos**2)),t.gl)
 full=t.copy();w=t[t.mediana>=5].copy()
 for a in [full,w]:
  for key in ['p','p_ols','p_rangos','p_rank_ols']:
   a[key+'_bh']=bh(a[key].fillna(1));a[key+'_holm']=holm(a[key].fillna(1));a[key+'_rank']=a[key].rank(method='min')
  a['r_neg']=(-a.r).rank(method='min',ascending=False)
  a['r_abs']=abs(a.r).rank(method='min',ascending=False)
  a['m']=len(a)
 return full,w
def main():
 d,m,meta=genome0()
 print(m.shape,flush=True)
 cc=['edad','mujer','placas','prof']
 report0=[]
 for key,y,c in [('all',d,cc),('subset',d[d.NeuN.notna()],cc),('NeuN',d,cc+['NeuN']),('calidad',d,cc+['balance','gex_cel','ln'])]:
  a,b=wide(y,m,meta,c);b.to_parquet(C/('MPC2_'+key+'_gen.parquet'),index=False)
  for tag,k in [('todos',a),('min5',b)]:
   u=k[k.senal.isin(['MPC1','MPC2','PDHA1','PDHB','DBT','GRHPR','NDUFS8','VGF','PRKCG','PAFAH1B3'])|(k.p_rank<=10)|(k.p_ols_rank<=10)]
   report0.append(u.assign(muestra=key,universo=tag))
  print(key,len(a),len(b),(b.p_bh<.05).sum(),(b.p_ols_bh<.05).sum(),flush=True)
  print(report(b[b.senal=='MPC2'],'n r r_neg r_abs p p_rank p_holm p_ols p_ols_rank p_ols_holm p_rangos p_rangos_rank p_rangos_holm',8),flush=True)
  print(report(b.nsmallest(4,'p'),'senal r p p_bh',7))
 save(pd.concat(report0,ignore_index=True),'mpc_genoma')
if __name__=='__main__':main()
