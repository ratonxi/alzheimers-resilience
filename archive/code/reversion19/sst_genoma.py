from sea_datos import *
ADJ=['edad','mujer','pmi','rin','ph','prof']
def byregion(region,stem='Sst',method=V3):
 block,_,labels=individual(stem)
 take=block.method.eq(method)&block['Brain Region'].eq(region)&~block.experiment_component_failed
 v=block.loc[take].copy()
 ids0=pd.Index(sorted(v.id.unique()),name='id')
 key=ids0.get_indexer(block.id)
 idx=np.where(take.to_numpy(),key,-1)
 path=C/('gen_'+stem+'_'+region+'_'+method+'.npz')
 if path.is_file():
  cache=np.load(path)
  assert np.array_equal(cache['idx'],idx)
  Y=cache['Y']
 else:
  gd=genes()
  Y=np.zeros((len(ids0),len(gd)),np.uint64)
  with h5py.File(SEA/'pseudobulk'/(stem+'.h5ad')) as f:
   X=f['X']
   step=X.chunks[0]*2
   for lo in range(0,len(idx),step):
    ix=idx[lo:lo+step]
    if np.max(ix)<0:continue
    M=X[lo:lo+step].astype('uint64')
    for j in np.unique(ix[ix>=0]):
     Y[j]+=M[ix==j].sum(axis=0)
  assert np.array_equal(v.groupby('id').suma_X.sum().loc[ids0],Y.sum(axis=1))
  assert np.max(Y)<2**32
  np.savez_compressed(path,Y=Y.astype(np.uint32),idx=idx)
 z=data(stem,region,method)
 Y=Y[ids0.get_indexer(z.index)]
 assert np.array_equal(z.suma_X.to_numpy(),Y.sum(axis=1))
 return z,Y
def vector(x,y,c):
 W=matrix(c,list(c.columns))
 Q=np.eye(len(c))-W@np.linalg.pinv(W)
 U=Q@x;v=Q@y
 ss=np.sum(U*U,axis=0)
 b=U.T@v/ss;h=np.diag(Q)[:,None]-U*U/ss
 assert h.min()>1.e-7
 e=(v[:,None]-b[None,:]*U)/h
 se=np.sqrt(((e*U/ss)**2).sum(axis=0));p=2*stats.t.sf(np.abs(b)/se,len(y)-len(c.columns)-2)
 r=b*np.sqrt(ss)/np.linalg.norm(v)
 return b,r,p
def scan(region,stem='Sst'):
 z,Y=byregion(region,stem);v=genes();g=v.simbolo.to_numpy()
 keep=(Y>0).sum(axis=0)>=int(np.ceil(len(z)*.70))
 keep&=~v.simbolo.duplicated(keep=False).to_numpy()&v.simbolo.notna().to_numpy()
 t=g[keep]
 idx=np.where(t=='MYO5B')[0].item()
 D=z.suma_X.to_numpy()
 expr=Y[:,keep]/D[:,None]*1.e6
 A=np.log2(expr+.5)
 X=st(A)
 assert np.allclose(z.MYO5B,X[:,idx],atol=1.e-8)
 lens=pd.read_parquet(OLD/'hg38.parquet').set_index('gen').length
 f=pd.DataFrame({'gen':t,'media':A.mean(axis=0),'sd':A.std(axis=0),'mediana':np.median(expr,axis=0)})
 f['longitud']=f.gen.map(lens)
 ok=np.isfinite(f.longitud)&f.longitud.gt(0)
 for k,ad in [('base',ADJ),('carga',ADJ+['ln','AT8_'+region,'placas_'+region])]:
  y='NeuN_'+region
  a=z[ad+[y]].notna().all(axis=1)
  b,r,p=vector(X[a,:],z.loc[a,y].to_numpy(),z.loc[a,ad])
  f['b_'+k]=b;f['r_'+k]=r;f['p_'+k]=p;f['q_'+k]=bh(p);f['orden_'+k]=stats.rankdata(p,method='min').astype(int)
  fit=regress(z,'MYO5B',y,ad)
  assert np.isclose(p[idx],fit['p'],atol=1.e-8)
 f['distancia']=np.nan
 F=f.loc[ok,['media','sd','longitud']].copy()
 F['longitud']=np.log(F.longitud)
 M=pd.DataFrame(st(F),index=F.index)
 f.loc[ok,'distancia']=np.linalg.norm(M-M.loc[idx],axis=1)
 f['vecino']=f.distancia.rank()
 f['region']=region;f['clase']=stem
 return f
def main():
 all_=[];summary=[]
 for stem in ['Sst','Oligodendrocyte']:
  for region in ['MTG','DFC']:
   f=scan(region,stem);all_.append(f)
   for label in ['base','carga']:
    z=f.loc[f.gen.eq('MYO5B')].iloc[0]
    for num in [100,500,0]:
     h=f[f.vecino.le(num+1)] if num else f
     r='r_'+label;p='p_'+label
     summary.append(dict(clase=stem,region=region,ajuste=label,vecinos=num,n=len(h),r=z[r],p=z[p],q=z['q_'+label],
      orden=int(z['orden_'+label]),superan_r=int(h[r].abs().ge(abs(z[r])).sum()),superan_p=int(h[p].le(z[p]).sum()),mediana=h[r].median(),
      q_05=(h['q_'+label]<.05).sum()))
   print(stem,region,len(f),flush=True)
 a=pd.concat(all_,ignore_index=True);d=pd.DataFrame(summary)
 save(a,'sst_genoma');save(d,'sst_posiciones')
 print(report(d[d.vecinos.isin([100,0])&d.ajuste.eq('base')],'clase region vecinos n r q orden superan_r superan_p mediana q_05'))
if __name__=='__main__':main()
