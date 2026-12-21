"""Frozen spatial prediction with cross-day occupancy normalization. Every population contrast is computed within animal."""
from c74_secuencia import *
from scipy.sparse import csr_matrix
from scipy.spatial.distance import cdist
def nearest(t,b):
 k=np.searchsorted(b,t).clip(1,len(b)-1)
 return k-(t-b[k-1]<=b[k]-t)
def ofseries(z,ib=None,start=5,end=665):
 # Use midpoint frame support. Retain the nearest measured position, not the frame number.
 t=z['t'];b=z['bt'];i=nearest(t,b)
 assert (np.diff(t)>0).all()and(np.diff(b)>0).all()
 ok=(t>=start)&(t<end)&(abs(b[i]-t)<.05)
 assert np.all(ok[(t>=start)&(t<end)])
 assert np.array_equal(b,z['st'])
 xy=z['xy'][i][ok]
 center=z['arena'].mean(axis=1);radius=np.diff(z['arena'],axis=1).ravel()/2.
 assert np.all((radius>44)&(radius<55)),radius
 xy=(xy-center)/radius
 speed=z['speed'][i][ok]
 assert np.isfinite(xy).all()and np.isfinite(speed).all()
 T=t[ok];dt=np.diff(np.r_[start,(T[1:]+T[:-1])*.5,end])
 assert abs(dt.sum()-(end-start))<1.e-6
 if ib is None:ib=z['accepted']
 lookup=np.full(len(ib),-1);lookup[ib]=np.arange(sum(ib))
 at=np.full(len(t),-1);at[ok]=np.arange(len(T))
 use=ok[z['frame']]&ib[z['com']]
 u=at[z['frame'][use]];v=lookup[z['com'][use]]
 assert np.all(u>=0)and np.all(v>=0)
 assert np.array_equal(np.bincount(v,minlength=sum(ib)),counts(z,start,end)[ib])
 assert len(T)>0
 return dict(t=T,dt=dt,xy=xy,r=np.sqrt((xy**2).sum(1)),speed=speed,frame=u,com=v,n=int(sum(ib)),start=start,end=end)
def spatial(x,nb=6):
 a=x['xy']
 if nb=='polar':
  kd=np.floor(((np.arctan2(a[:,1],a[:,0])+np.pi)/(2*np.pi))%1*12).astype(int).clip(0,11)
  rd=np.floor(3*x['r']**2).astype(int).clip(0,2)
  bins=rd*12+kd
  phi=(np.arange(12)+.5)*2*np.pi/12
  loc=(np.stack([np.cos(phi),np.sin(phi)],1)[None,:,:]*np.sqrt((np.arange(3)+.5)/3)[:,None,None]).reshape(-1,2)*3
  rot=[(np.arange(36)//12)*12+(np.arange(36)+k)%12 for k in (3,6,9)]
 else:
  j=np.floor((a+1)*nb*.5).astype(int).clip(0,nb-1)
  bins=j[:,0]*nb+j[:,1]
  loc=np.stack(np.indices((nb,nb)),axis=2).reshape(-1,2)
  rot=[np.rot90(np.arange(nb**2).reshape(nb,nb),k).ravel()for k in (1,2,3)]
 return bins,loc,rot
def tabulate(x,nb=6,mask=None,offset=0):
 bins,loc,rot=spatial(x,nb)
 n=x['n'];m=len(loc)
 if mask is None:mask=np.ones(len(bins),bool)
 a=x['frame'];j=x['com']
 if offset:
  T=x['t'];h=x['end']-x['start']
  a=nearest(x['start']+np.mod(T[a]-x['start']+offset,h),T)
 return pack(bins[mask],x['dt'][mask],j[mask[a]],bins[a[mask[a]]],n,m,loc,rot)
def pack(q,dt,j,bin0,n,m,loc,rot):
 w=np.bincount(q,weights=dt,minlength=m);w/=w.sum()
 p=np.bincount(j*m+bin0,minlength=n*m).reshape(n,m)
 return w,p,loc,rot
def model(train,h=.65,prior=2):
 w,c,loc,rot=train
 K=np.exp(-.5*cdist(loc,loc,'sqeuclidean')/(h*h))
 v=w@K;p=c@K
 n=c.sum(1)
 g=(p+prior*v)/((n[:,None]+prior)*np.maximum(v,1.e-14))
 g[:,v<1.e-14]=1.
 assert np.isfinite(g).all()and np.min(g)>0
 return g,n
def neighbors(n,k=10):
 # Weight ties uniformly for the k-th closest active map.
 ix=np.nonzero(n>0)[0];m=len(n)
 if len(ix)<2:return csr_matrix((m,m))
 x=np.log(np.maximum(n,1))
 d=abs(x[:,None]-x[ix][None,:]);d[ix,np.arange(len(ix))]=np.inf
 k=min(k,len(ix)-1)
 cap=np.partition(d,k-1,axis=1)[:,k-1,None]
 lt=d<cap-1.e-12;eq=(abs(d-cap)<1.e-12)
 w=(lt+eq*((k-lt.sum(1))/(eq.sum(1)))[:,None])/k
 a,b=np.nonzero(w)
 z=csr_matrix((w[a,b],(a,ix[b])),shape=(m,m))
 assert np.allclose(z.sum(1),1)and not z.diagonal().any()
 return z
def basis(train,test,h=.65,prior=2):
 g,n=model(train,h,prior);w,p,loc,rot=test
 # Rows correspond to the same component across days, columns to space.
 l=np.log2(g)
 ll=l-np.log2(g@w)[:,None]
 cn=neighbors(n);cc=cn@ll
 rs=[]
 for ix in rot:
  zz=g[:,ix];rs.append(np.log2(zz)-np.log2(zz@w)[:,None])
 return n,(ll,cc,np.mean(rs,axis=0))
def score(p,read):
 n=p.sum(1);return np.sum(p*read,axis=1)/np.maximum(1,n)
def metrics(train,test,h=.65,prior=2):
 n,(a,b,c)=basis(train,test,h,prior)
 q=test[1];m=q.sum(1)
 y=score(q,a);u=score(q,b);r=score(q,c)
 return dict(ini=n,dst=m,valida=(n>0)&(m>0),propio=y,otros=u,giro=r,ventaja=y-u,orientacion=y-r)
def pool(me,mask):
 ok=me['valida']&mask
 return dict(n=int(ok.sum()),n0=int(sum(mask)),**{k:float(me[k][ok].mean())if ok.any()else np.nan for k in ['propio','otros','giro','ventaja','orientacion']})
def states(y):
 a,b,c=y.T
 q=dict(aceptadas=np.ones(len(a),bool),tres=(a>0)&(b>0)&(c>0),tres5=(a>=5)&(b>=5)&(c>=5),tres15=(a>=15)&(b>=15)&(c>=15),
   cero=(a>0)&(b==0)&(c>0),cinco=(a>=5)&(b==0)&(c>=5),quinto=(a>=5)&(5*b<=a)&(c>=5),dos=(a>=5)&(b<=2)&(c>=5))
 return q
def measure():
 rr=[];zz=[];geo=[];segments=[]
 for meta,g,ix in groups():
  sel=g[0]['accepted'];q=[ofseries(z,sel)for z in g]
  y=number(g)[sel]
  for day,x in enumerate(q,1):
   geo.append(dict(**meta,dia=day,exterior=np.mean(x['r']>1),extremo=np.mean(x['r']>1.10),pared=np.mean(x['r']>.8),
      rapido=np.mean(x['speed']>5),lento=np.mean(x['speed']<2),distancia=np.sum(x['dt']*x['speed']),velocidad=np.mean(x['speed']),
      velocidad_max=x['speed'].max(),radio=np.mean(x['r'])))
  for nb in (6,4,8,'polar'):
   a,b,c=[tabulate(x,nb)for x in q]
   assert np.array_equal(y,np.stack([u[1].sum(1)for u in [a,b,c]],axis=1))
   v=states(y);raw={}
   for which,src,dst in [('12',a,b),('13',a,c),('23',b,c),('21',b,a),('31',c,a),('32',c,b)]:
    z=metrics(src,dst);raw[which]=z
    for name,mask in v.items():
     rr.append(dict(**meta,malla=str(nb),par=which,seleccion=name,**pool(z,mask)))
   for name,mask in v.items():
    if name not in ('tres','tres5','tres15','quinto','dos'):continue
    for first,later in [('12','13'),('23','13'),('21','31'),('32','31')]:
     left,right=raw[first],raw[later]
     h=mask&left['valida']&right['valida']
     change={k:right[k]-left[k]for k in ('propio','otros','giro','ventaja','orientacion')}
     zz.append(dict(**meta,malla=str(nb),delta=later+'-'+first,seleccion=name,**pool(dict(**change,valida=h),mask)))
  for day,x in enumerate(q,1):
   m=np.floor((x['t']-5)/30).astype(int)%2==0
   train,test=tabulate(x,6,m),tabulate(x,6,~m)
   v0,v1=metrics(train,test),metrics(test,train)
   both={k:(v0[k]+v1[k])*.5 for k in ('propio','otros','giro','ventaja','orientacion')}
   for name,mask in states(y).items():
    segments.append(dict(**meta,dia=day,seleccion=name,**pool(dict(**both,valida=v0['valida']&v1['valida']),mask)))
  print(meta['animal']+1,flush=True)
 for key,r in [('prediccion',rr),('ganancia',zz),('arena',geo),('mismo_dia',segments)]:private(r,key)
if __name__=='__main__':measure()
