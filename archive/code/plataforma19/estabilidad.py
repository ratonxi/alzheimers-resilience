from prediccion import *
import warnings
tech=read(Path('../neuronas17/auditoria/control_donantes.tsv')).set_index('id').loc[ids]
assert np.all(tech.n.to_numpy()==meta.nuc.to_numpy())
Ztec=np.column_stack([np.log(tech.n),np.log(tech.umi_n),tech.mito_med,a.sin_clase])
kernels={'nada':None,'L23-IT':G@G.T/G.shape[1],'composicion':R@R.T/18}
for nm in ['L4-IT','L5-IT','Pvalb','Sst','Astrocyte','Oligodendrocyte','Immune','OPC']:
 h=Path('../neuronas17/matrices')/nm
 meta2=read(h.with_suffix('.tsv')).reset_index().set_index('id').loc[ids]
 with np.load(h.with_suffix('.npz')) as file:
  x=file['X'][meta2['index'].to_numpy()].astype(float)
 assert np.allclose(x.sum(axis=1),meta2.UMI) and x.min()>=0 and x.sum(axis=1).min()>0
 z=np.log2(1+1e6*x/x.sum(axis=1)[:,None])
 kernels[nm]=z@z.T/z.shape[1]
def pred(Z,YY,K,index,valid):
 z=Z[index];yy=YY[index]
 if K is None:return Z[valid]@np.linalg.lstsq(z,yy,rcond=None)[0]
 k=K[index][:,index]
 err=calc(z,yy,k,grid)
 mse=(err*err).mean(axis=1)
 best=grid[np.flatnonzero(mse<=mse.min()+1e-13)[0]]
 if np.isinf(best):return Z[valid]@np.linalg.lstsq(z,yy,rcond=None)[0]
 H=Qproj(z)
 alpha=H@np.linalg.solve(H@k@H+best*np.eye(len(k)),H@yy)
 beta=np.linalg.lstsq(z,yy-k@alpha,rcond=None)[0]
 return Z[valid]@beta+K[valid][:,index]@alpha
def cv2(Z,K,u,groups):
 out=np.zeros(len(y))
 for valid in groups:
  ind=np.setdiff1d(u,valid)
  out[valid]=pred(Z,y,K,ind,valid)
 loss=out[u]-y[u]
 return np.mean(abs(loss)),np.sqrt(np.mean(loss**2)),1-loss@loss/np.sum((y[u]-y[u].mean())**2)
res2=[]
for label,keep in [('todos',np.ones(n,bool)),('sin_graves',tech.grave.to_numpy()==0)]:
 u=np.flatnonzero(keep)
 print(label,len(u),flush=True)
 sets=[[np.array([j]) for j in u]]
 rnd=np.random.default_rng(20261219)
 sets.extend([np.array_split(rnd.permutation(u),5) for i in range(60)])
 for kind,features in [('basico',base),('ampliado',base+['late','lewy','microinfartos','tauLog','pmi','ph','rin'])]:
  for add,tec in [(False,False),(True,False),(True,True)]:
   Z=np.column_stack([np.ones(n),a[features].to_numpy(float)])
   if add:Z=np.c_[Z,a.Sst.to_numpy()]
   if tec:Z=np.c_[Z,Ztec]
   for kn,K in kernels.items():
    if kn not in ['nada','L23-IT'] and (not add or tec or kind=='basico' or label=='sin_graves'):continue
    for j,g in enumerate(sets):
     vals=cv2(Z,K,u,g)
     if j==0 and label=='todos' and not tec and kn in ['nada','L23-IT']:
      target={('nada',False):'referencia',('nada',True):'Sst',('L23-IT',False):'ARN_global',('L23-IT',True):'Sst_ARN'}[(kn,add)]
      assert np.allclose(vals,out[(out.base==kind)&(out.modelo==target)][['MAE','RMSE','R2']].iloc[0].values,rtol=1e-7)
     res2.append([label,len(u),kind,int(add),int(tec),kn,j,*vals])
results=pd.DataFrame(res2,columns=['muestra','n','base','Sst','tec','bloque','iter','MAE','RMSE','R2'])
save(results,'estabilidad_repeticiones')
s=[]
for ks,df in results.groupby(['muestra','base','Sst','tec','bloque']):
 label,kind,add,tec,kn=ks
 ref=results[(results.muestra==label)&(results.base==kind)&(results.Sst==add)&(results.tec==tec)&(results.bloque=='nada')]
 assert np.array_equal(ref['iter'].values,df['iter'].values)
 diff=df.RMSE.to_numpy()-ref.RMSE.to_numpy()
 s.append([*ks,df.n.iloc[0],df.R2.iloc[0],df.MAE.iloc[0],df.RMSE.iloc[0],*np.quantile(df.RMSE.iloc[1:],[.1,.5,.9]),np.median(diff[1:]),(diff[1:]<0).sum()])
summary=pd.DataFrame(s,columns=['muestra','base','Sst','tec','bloque','n','R2','MAE','RMSE','RMSE_p10','RMSE_mediana','RMSE_p90','cambio_mediano','mejor_de_60'])
save(summary,'estabilidad')
print(summary[(summary.base=='ampliado')&(summary.Sst==1)][['muestra','tec','bloque','n','R2','RMSE','RMSE_mediana','cambio_mediano','mejor_de_60']].round(5).to_string(index=False))
