from ovillos_clases import *
def controls():
 m=model();v,c=meta();prior=pd.read_parquet(DIR/'predicciones.parquet')
 ref=np.load(C/'ovillos_somas.npz')
 alln=[];allz=[];info=[];tests=[]
 for i,names,ens,X in units(True):
  assert np.array_equal(ref['genes'],names.to_numpy()) and np.array_equal(ens,ref['ids'])
  mask,depth,det,bins=gviews(names,X)
  features,cov=convert(X,names,ens)
  idx=(depth>=350)&(det>=200)
  pr,prob,votes,ma=predict(features[idx],m)
  expected=prior.loc[prior.codigo.eq(c.loc[i,'gsm'])].sort_values('celdas')
  assert np.array_equal(expected.celdas,np.flatnonzero(idx)) and np.array_equal(expected.pred,pr)
  tests.append((len(expected),np.sum(expected.pred==pr)))
  pred=np.full(len(depth),-1,dtype=np.int16);pred[idx]=pr
  add=~idx
  if add.any():pred[add]=predict(features[add],m)[0]
  best=np.zeros(len(depth),bool);best[idx]=ma
  mt=X[:,names.str.startswith('MT-')].sum(axis=1).A1
  tech=(depth>=1000)&(det>=500)&(mt/np.maximum(depth,1)<.05)
  goal=mask['inicial']
  keep={'principal':goal&tech&best,'calidad':goal&tech,'asignada':goal,'confia':goal&best}
  info.append(dict(total=len(goal),filtradas=goal.sum(),tecnico=(goal&tech).sum(),aceptadas=keep['principal'].sum(),excitadoras=(keep['principal']&np.isin(pred,FOUR)).sum(),med_umi=np.median(depth[goal]),med_genes=np.median(det[goal]),frac_mt=np.median(mt[goal]/depth[goal])))
  B=calc(X[goal],bins[goal],13)
  assert np.array_equal(B.sum(axis=0),X[goal].sum(axis=0).A1)
  alln.append(np.bincount(bins[goal],minlength=13));allz.append(B)
  for tag,ok in keep.items():
   li=pred[ok];arr=calc(X[ok],li,NC);n=np.bincount(li,minlength=NC)
   assert np.array_equal(X[ok].sum(axis=0).A1,arr.sum(axis=0))
   zdict=dict(n=n,y=arr)
   if tag in ['principal','asignada']:
    use=ok&np.isin(pred,FOUR)
    lab=np.asarray([FOUR.index(s)*13+t for s,t in zip(pred[use],bins[use])])
    sub=calc(X[use],lab,52).reshape(4,13,-1)
    ns=np.bincount(lab,minlength=52).reshape(4,13)
    assert np.array_equal(ns.sum(axis=1),n[FOUR]) and np.array_equal(sub.sum(axis=1),arr[FOUR])
    zdict.update(bins=sub,binn=ns)
   np.savez_compressed(ROOTM/f'{tag}_c{i}.npz',**zdict)
  print('controles',i+1,flush=True)
 f=pd.DataFrame(info)
 np.savez_compressed(C/'ovillos_sanos.npz',n=np.stack(alln),y=np.stack(allz))
 q=f.iloc[:,:5].sum().to_dict()
 q.update(f.iloc[:,5:].median().to_dict())
 q['replicadas'],q['confirmadas']=np.array(tests).sum(axis=0)
 save([q],'ovillos_control_cobertura')
 print(q)
if __name__=='__main__':controls()
