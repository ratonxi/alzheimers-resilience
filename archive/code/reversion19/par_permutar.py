from comparar_pares import *
def distance(v,h,base):
 x,p,q=v
 d=q[h,None]+q[None,base]-2*(x[h]@x[base].T)
 np.maximum(d,1e-22,out=d)
 return np.sqrt(d)
def screen_tail(sets,free,step=231,nkeep=10):
 # Enumerate unordered pairs, then orient towards the higher of the two minima in the fixed set.
 external=[v for i,v in enumerate(sets) if i!=free]
 p=len(sets[0][1])
 best=[];upper=-np.inf;hit=[];total=0
 for s in range(0,p,step):
  h=slice(s,min(p,s+step));b=slice(s,p)
  first=block(external[0],h,b)
  mn=first.copy();mx=first.copy()
  for v in external[1:]:
   q=block(v,h,b)
   np.minimum(q,mn,out=mn);np.maximum(q,mx,out=mx)
  u=block(sets[free],h,b)
  i,j=np.triu_indices(len(first),1,len(first[0]))
  left=mn[i,j];right=-mx[i,j];trial=u[i,j]
  total+=len(i)
  if not len(i):continue
  top=np.maximum(np.minimum(left,trial),np.minimum(right,-trial)).max()
  upper=max(upper,top)
  assert upper>0 or s==0
  z=np.maximum(left,right)
  ix=np.flatnonzero(z>=upper-1.e-10)
  a=np.where(left>=right,i,j)+s;c=np.where(left>=right,j,i)+s
  if len(ix):hit.append(np.column_stack([a[ix],c[ix],z[ix]]))
  take=np.argpartition(z,-min(nkeep,len(z)))[-nkeep:]
  best.append(np.column_stack([a[take],c[take],z[take]]))
 keep=np.vstack(hit)
 hi=keep[keep[:,2]>=upper-1.e-10]
 best=np.vstack(best)
 best=best[np.argsort(-best[:,2],kind='stable')[:nkeep]]
 assert total==p*(p-1)//2 and len(hi)>0
 return upper,hi,best,total
def perm(v,pairs,free,how,cut,reps=99999,seed=206901):
 j,x,z,_=select(free,how)
 return perm_block(v,pairs,j.libre.to_numpy(dtype=float),j.lote.to_numpy(),z,cut,reps,seed)
def perm_block(v,pairs,y,lot,z,cut,reps,seed,check=None):
 X,P,Q=v
 M=np.eye(len(y))-z@np.linalg.pinv(z)
 r=M@y; r/=np.linalg.norm(r)
 h=pairs[:,0].astype(int);b=pairs[:,1].astype(int)
 V=X[h]-X[b]
 V/=np.linalg.norm(V,axis=1,keepdims=True)
 val=V@r
 assert np.max(val)>cut-1.e-8 and np.isclose(np.minimum(val,pairs[:,2]).max(),cut)
 lotidx=np.unique(lot,return_inverse=True)[1]
 names=np.unique(lotidx)
 chunks=[np.where(lotidx==t)[0] for t in names]
 rr=[]
 for trial in ['residuos','etiquetas','signos_lote']:
  gen=np.random.default_rng(seed)
  total=0;bad=0;extreme=0
  for i in range(0,reps,640):
   count=min(640,reps-i)
   if trial=='signos_lote':
    zt=r*(2*gen.integers(0,2,size=(count,len(chunks)))[:,lotidx]-1.)
   else:
    base=y if trial=='etiquetas' else r
    zt=np.empty((count,len(y)))
    for k in chunks:
     zt[:,k]=base[k[np.argsort(gen.random((count,len(k))),axis=1)]]
   q=zt@M
   l=np.linalg.norm(q,axis=1,keepdims=True)
   assert np.min(l)>1.e-8
   q=q/l
   matched=(q@V.T).max(1)
   ok=(matched>=cut-1.e-10)
   if check is not None:
    ex=check
    i0,j0=np.triu_indices(len(X),1)
    true=[]
    for vec in q:
     scores=np.stack([(a[i0]-a[j0])/(np.linalg.norm(ex1[i0]-ex1[j0],axis=1)) for ex1,a,_ in ex]+[((X[i0]-X[j0])@vec)/np.linalg.norm(X[i0]-X[j0],axis=1)])
     true.append(np.max(np.maximum(scores.min(0),-scores.max(0)))>=cut-1.e-10)
    assert np.array_equal(ok,true)
   bad+=ok.sum()
   extreme=max(extreme,matched.max())
   total+=count
  ci=stats.binomtest(bad,total).proportion_ci()
  rr.append(dict(metodo=trial,n=len(y),lotes=len(chunks),posibles=len(pairs),umbral=cut,reps=total,igual_mejor=bad,
    p_mc=(bad+1)/(total+1),ic_mc_li=ci.low,ic_mc_ls=ci.high,maximo_perm_centro=extreme))
 return rr
def toy():
 rng=np.random.default_rng(99876311)
 for k in [1,3]:
  inds=np.repeat(np.arange(6),6)
  y=np.tile([0.,0.,1.,0.,1.,1.],6)
  u=np.c_[pd.get_dummies(inds,dtype=float),rng.normal(size=36)]
  H=np.eye(36)-u@np.linalg.pinv(u)
  r=H@y;r/=np.linalg.norm(r)
  b=[]
  for j in range(k+1):
   t=H@rng.normal(size=(36,44))
   t[:,1]+=r*1.1;t[:,3]-=r*1.2
   b.append((t.T,t.T@r,(t**2).sum(0)))
  obs,used,_,_=screen_tail(b,0,step=9)
  perm_block(b[0],used,y,inds,u,obs,93,1059,check=b[1:])
def main():
 toy()
 u=[];picked=[];matches=[]
 lab=labels()
 for group in ['frontal','cuatro','ocho']:
  for how in ['local','simple']:
   zones=MULTI[group];ids,sets=shared(zones,how)
   for held in (FR if group=='frontal' else ['banner']):
    i=zones.index(held)
    mx,short,best,N=screen_tail(sets,i)
    print(group,how,held,N,len(short),mx,flush=True)
    tag=dict(grupo=group,modelo=how,omitida=held,pares=N)
    if how=='local' or group=='frontal':
     j=tab('par_primero').query("grupo==@group and modelo==@how and orden==1").iloc[0]
     assert np.isclose(mx,j.margen)
    free,xx,Z,_=select(held,how)
    pp=perm(sets[i],short,held,how,mx)
    u.extend(dict(**tag,**t) for t in pp)
    for k,(a,b,score) in enumerate(best):
     left=ids[int(a)];right=ids[int(b)]
     y=xx[left]-xx[right]
     fit=run_matrix(y.to_numpy()[:,None],free.libre.to_numpy(),Z).iloc[0]
     tr=routine(fit,'observacion')
     assert np.isclose(fit.r,vector(sets[i],int(a),int(b)))
     picked.append(dict(**tag,orden=k+1,izq=left,der=right,gen1=lab.get(left,left),gen2=lab.get(right,right),
         r_demas=score,**tr))
    matches.append(dict(**tag,n_posibles=len(short),umbral=mx,fraccion=len(short)/N,minima_fija=short[:,2].min(),maxima_fija=short[:,2].max()))
    save(u,'par_permutacion');save(matches,'par_restantes')
 z=pd.DataFrame(picked)
 z['holm']=holm(z.p)
 save(z,'par_prueba_excluida')
 print(report(pd.DataFrame(u).query("metodo=='residuos'"),'grupo modelo omitida posibles umbral igual_mejor p_mc ic_mc_ls',6))
 print(report(z.query("modelo=='local' and orden<=3"),'grupo omitida orden gen1 gen2 r_demas r p holm',6))
if __name__=='__main__':main()
