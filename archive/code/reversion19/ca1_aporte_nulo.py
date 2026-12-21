from ca1_aporte import *
# Only rows with observed activity in the interval shared with tracking enter the selection.
def design(z,idx):
 i,j=idx
 a=z['Z'][i];q=a-a.mean(0)
 e=z['Z'][j]-a.mean(0)
 # Fitted value operators without multiplication by the full n*n smoother.
 Q=solve(q.T@q+np.eye(q.shape[1])*6,q.T,assume_a='pos')
 Q-=Q.mean(1,keepdims=True)
 y=z['Y'][i];c=y.mean(0);t=Q@y
 return i,j,q,e,Q,y-c-q@t,z['Y'][j]-c-e@t,c+e@t
def manyfit(b,X):
 i,j,q,e,Q,y,v,w=b
 x=X[:,i,:];m=x.mean(1,keepdims=True)
 coef=Q@x
 res=(x-m)-q@coef
 test=(X[:,j,:]-m)-e@coef
 scale=np.maximum(.10,np.sqrt((res*res).mean(1,keepdims=True)))
 u=res/scale
 u=u-u.mean(1,keepdims=True)
 n=u.shape[-1]
 ut=u.transpose(0,2,1)
 b=np.linalg.solve(ut@u+np.eye(n)*n,ut@y)
 return test/scale,b
def metrics(p,t,y):
 a=t[None,:,:]+p
 c=np.sum(a*y,2)/np.maximum(np.linalg.norm(a,axis=2),1.e-14)
 angle=error_angle(t,y).mean()-np.degrees(np.arccos(c.clip(-1,1))).mean(1)
 mse=np.mean(np.sum((y-t)**2,axis=1))-np.mean(np.sum((y-a)**2,axis=2),axis=1)
 r=y-t;r=r-r.mean(0)
 q=p-p.mean(1,keepdims=True)
 cos=np.sum(q*r,axis=(1,2))/np.maximum(np.sqrt(np.sum(q*q,axis=(1,2))*np.sum(r*r)),1.e-14)
 return np.column_stack([angle,mse,cos])
def timing(z,H,offsets):
 X=z['X'];ind=np.arange(len(X));o=[]
 for offs in np.array_split(offsets,1+len(offsets)//24):
  pop=X[(ind[None,:]+offs[:,None])%len(X)]
  pred=np.zeros((len(offs),len(ind),2));base=np.zeros((len(ind),2))
  for ext,small in H:
   accum=np.zeros((len(offs),2))
   for w in small:
    s,b=manyfit(w,pop)
    p=s@b
    accum[:,0]+=np.sum(p*w[6],axis=(1,2))
    accum[:,1]+=np.sum(p*p,axis=(1,2))
   alpha=(accum[:,0]/np.maximum(accum[:,1],1.e-14)).clip(0,1)
   t,h=manyfit(ext,pop)
   pred[:,ext[1]]=alpha[:,None,None]*(t@h)
   base[ext[1]]=ext[7]
  o.append(metrics(pred,base,z['Y']))
 return np.vstack(o)
def labels(z,H,perms):
 X=z['X']
 pop=X[None]
 pred=np.zeros((len(perms),len(X),2));base=np.zeros((len(X),2))
 for ext,small in H:
  v=[];y=[]
  for w in small:
   s,b=manyfit(w,pop);v.append((s@b)[0]);y.append(w[6])
  p,r=np.vstack(v),np.vstack(y)
  alpha=np.clip(np.sum(p*r)/max(1.e-14,np.sum(p*p)),0,1)
  t,h=manyfit(ext,pop)
  pred[:,ext[1]]=alpha*(t[0]@h[0][perms])
  base[ext[1]]=ext[7]
 return metrics(pred,base,z['Y'])
def run(n=499):
 rng=np.random.default_rng(885121);d=tabla()
 ctrl=tab('ca1_aporte_control').query("grupo=='sin'").set_index('raton')
 accum=[];raw=[];tic=time.time()
 for ii,(animal,td) in enumerate(d.groupby('raton')):
  a=triplet(td);s,r,rate=splitd(a[0])
  z=area(a[2]);z['X']=z['X'][:,s]
  H=[(design(z,t),[design(z,v) for v in subs]) for t,subs in parts(z)]
  offsets=np.r_[0,rng.integers(len(z['X']),size=n)]
  perms=np.array([np.arange(len(s))]+[rng.permutation(len(s)) for j in range(n)])
  w=timing(z,H,offsets);v=labels(z,H,perms)
  assert np.allclose(v[0],w[0],atol=1.e-9) and np.allclose(w[0],ctrl.loc[animal,['grados','mse','cos']].to_numpy(float),atol=1.e-9)
  if ii==0:
   for j in [1,2,3]:
    z1=z|dict(X=np.roll(z['X'],-int(offsets[j]),axis=0))
    u=score(prepare(z1),z1['Y'],np.arange(len(s)))
    assert np.allclose(w[j],[u['grados'],u['reduce'],u['cos']],atol=1.e-9)
  accum.append(np.array([w,v]))
  print(ii,round(time.time()-tic,2),flush=True)
 a=np.mean(accum,axis=0)
 out=[]
 for k,name in enumerate(['tiempo','identidad']):
  for j,key in enumerate(['grados','mse','cos']):
   z=a[k,:,j];q=z[0];b=z[1:]
   p=min(1.,2*min(np.mean(z<=q+1.e-10),np.mean(z>=q-1.e-10)))
   out.append(dict(hipotesis=name,medida=key,real=q,media=b.mean(),li=np.quantile(b,.025),ls=np.quantile(b,.975),p=p,repeticiones=n))
 f=pd.DataFrame(out)
 f['holm6']=holm(f.p)
 save(f,'ca1_aporte_nulo')
 print(f.round(6).to_string(index=False))
if __name__=='__main__':run()
