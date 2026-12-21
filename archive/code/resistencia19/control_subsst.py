from subsst_asignar import *
from regional_memoria import pull
import itertools,math
def matrix_all():
 t=pd.read_parquet(DATA/'subsst_perfiles.parquet')
 w=read(R/'subsst_panel.tsv')
 a=read(R/'subsst_asignacion.tsv').query("regla=='estricta'").set_index('subtipo')
 names=sorted(a[a.cubierto].index)
 return t,w,a,names
def splits():
 t,w,a,names=matrix_all()
 genes=list(w.gene)
 T=[]
 for area in ['MTG','DFC']:
  h=t[(t.area==area)&~t.id.isin(ids)&t.subtipo.isin(names)&t.n.ge(4)]
  v=np.log2(h[genes].div(h.mol,axis=0)*1.e6+.5)
  m=(v-v.groupby(h.id).transform('mean')).groupby(h.subtipo).mean().loc[names]
  z=(m-m.mean())/m.std()
  T.append(z.to_numpy())
 rgb=np.stack(T)
 M=4999;rng=np.random.default_rng(180)
 ss=[]
 for code in SST:
  ix=np.flatnonzero(w.state.eq(code))
  assert len(ix)==40
  left=(np.argsort(rng.random((M,len(ix))),axis=1)<20)
  left=np.vstack([w.iloc[ix].mitad.eq('A').to_numpy(),left])
  scores=rgb[:,:,ix]@np.stack([left.T,1.-left.T],axis=0)[:,None,:,:]/20.
  ss.append(scores)
 A=np.stack(ss,axis=-1)
 flags=A.reshape((4,len(names),M+1,len(SST)))
 best=np.argmax(flags,axis=-1)
 ok=(np.max(flags,axis=-1)>0).all(axis=0)&(best==best[:1]).all(axis=0)
 codes=np.asarray(SST+['sin_asignar'])[np.where(ok,best[0],4)]
 assert np.array_equal(codes[:,0],a.loc[names,'fuera'].fillna('sin_asignar').to_numpy())
 df=[]
 for nm,u in zip(names,codes):
  f=pd.Series(u[1:]).value_counts()
  row=[nm,u[0],M,*(f.get(k,0)/M for k in (SST+['sin_asignar'])),f.get(u[0],0)/M]
  df.append(row)
 v=pd.DataFrame(df,columns=['subtipo','original','repeticiones',*SST,'sin_asignar','misma'])
 save(v,'subsst_repartos')
 print(v[['subtipo','original','misma','Inh.6']].round(3).to_string(index=False),flush=True)
def excision():
 t,w,a,names=matrix_all()
 results=[];sizes=[]
 for area in ['MTG','DFC']:
  dat=t[(t.area==area)&(t.id.isin(ids))]
  k=dat.groupby(['id','subtipo']).n.sum().unstack(fill_value=0).reindex(columns=names,fill_value=0)
  g=totals(L[(L['Brain Region']==area)&L.method.eq('10Xv3.1')]).loc[k.index]
  assert (k.sum(axis=1)==g.Sst).all() and (g.I>=100).all()
  f=P.loc[k.index,base+['memoria','casi']]
  remove=[('ninguno',[])]+[(z,[z]) for z in names]+[(x,list(a.index[a.fuera.eq(x)])) for x in SST]+[('sin_asignar',list(a.index[a.fuera.isna()]))]
  for y in ['memoria','casi']:
   targetR=None
   for label,sub in remove:
    omit=k[sub].sum(axis=1)
    num=g.Sst-omit
    if num.min()<=0:raise ValueError(label)
    x=np.log(num/g.I)
    v=single(f,x,base,y)
    if label=='Inh.6':targetR=v['r'];targetO=omit.sum()/g.Sst.sum()
    results.append(dict(region=area,variable=y,exclusion=label,tamanos=len(sub),quitados=int(omit.sum()),todos=int(g.Sst.sum()),fraccion=omit.sum()/g.Sst.sum(),**v))
   if area!='MTG':continue
   W=np.column_stack([np.ones(len(g)),f[base].to_numpy(float)])
   resid=np.eye(len(g))-W@np.linalg.pinv(W)
   out=resid@f[y].to_numpy()
   ix=np.array(list(itertools.combinations(range(len(names)),3)))
   sub=k.to_numpy()[:,ix].sum(axis=2)
   vals=g.Sst.to_numpy()[:,None]-sub
   assert vals.min()>0 and len(ix)==560
   X=resid@np.log(vals/g.I.to_numpy()[:,None])
   coef=X.T@out/(np.linalg.norm(X,axis=0)*np.linalg.norm(out))
   frac=sub.sum(axis=0)/g.Sst.sum()
   same=np.flatnonzero(np.array([set(np.array(names)[ii])==set(a.index[a.fuera.eq('Inh.6')]) for ii in ix]))
   assert len(same)==1 and np.isclose(coef[same[0]],targetR)
   for label,mask in [('todas',np.ones(len(ix),bool)),('cerca',abs(frac-targetO)<=.05)]:
    z=coef[mask]
    sizes.append([area,y,label,len(z),targetR,targetO,(z<targetR-1.e-9).sum(),*np.quantile(z,[0,.025,.5,.975,1])])
 v=pd.DataFrame(results);save(v,'subsst_excluir')
 t=pd.DataFrame(sizes,columns='region variable grupo combinaciones r_sin6 fraccion6 menor min li mediana ls max'.split());save(t,'subsst_trios')
 print(v.query("region=='MTG' and variable=='memoria' and exclusion in ['ninguno','Inh.5','Inh.6','Inh.7','sin_asignar']")[['exclusion','fraccion','r','p','mejora']].round(4).to_string(index=False))
 print(t.round(4).to_string(index=False),flush=True)
def selection():
 data,z=pull();d=data.dropna(subset=['MTG','DFC'])
 n=len(d);k=d.MEC.isna().sum()
 assert n==44 and k==4
 A=np.column_stack([np.ones(n),d[base].to_numpy(),d[['MTG','DFC','memoria','casi']].to_numpy()])
 S=A.T@A
 mats=A[:,:,None]*A[:,None,:]
 ix=np.array(list(itertools.combinations(range(n),k)))
 target=np.flatnonzero((ix==np.flatnonzero(d.MEC.isna().to_numpy())).all(axis=1)).item()
 cc=[]
 for i in range(0,len(ix),1500):
  G=S-mats[ix[i:i+1500]].sum(axis=1)
  inv=np.linalg.pinv(G[:,:5,:5],rcond=1e-12)
  cov=G[:,5:,5:]-G[:,5:,:5]@inv@G[:,:5,5:]
  sd=np.sqrt(np.diagonal(cov,axis1=1,axis2=2))
  corr=cov/(sd[:,:,None]*sd[:,None,:])
  cc.append(corr[:,:2,2:])
 allvals=np.concatenate(cc,axis=0)
 v=read(R/'regional_trio.tsv');r=[]
 for i,y in enumerate(['memoria','casi']):
  sub=allvals[:,:,i]
  gap=sub[:,0]-sub[:,1]
  assert abs(v.query("region_a=='MTG' and region_b=='DFC' and variable==@y").dif.item()-gap[target])<1.e-7
  for label,x in [('MTG',sub[:,0]),('DFC',sub[:,1]),('diferencia',gap)]:
   r.append([y,label,len(x),x[target],(x<x[target]).mean(),(x>0).mean(),*np.quantile(x,[0,.025,.5,.975,1])])
 t=pd.DataFrame(r,columns='variable medida combinaciones observado inferiores positivas min li mediana ls max'.split())
 save(t,'regional_excluir4');print(t.round(4).to_string(index=False))
if __name__=='__main__':splits();excision();selection()
