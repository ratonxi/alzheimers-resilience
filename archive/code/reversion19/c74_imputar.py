"""Blind EOF image registration. Never changes the distributed labels. Match with geometry only."""
from c74_recorte import *
from scipy.spatial import cKDTree
def lookup(x):
 v=x['tag'];i=np.flatnonzero(x['good'])
 assert (v[i]>0).all()and len(np.unique(v[i]))==len(i)
 return dict(zip(v[i],i))
def trainset():
 return set(np.random.default_rng(739708).permutation(16)[:8])
def predict(a,b,held,k):
 ma,mb=lookup(a),lookup(b);anchors=sorted(ma.keys()&mb.keys()-set(held))
 assert set(anchors).isdisjoint(held)and len(anchors)>=1
 row=lambda x,y,labels:x['coord'][[y[j]for j in labels]]
 u=row(a,ma,anchors);v=row(b,mb,anchors);pred=row(a,ma,k)
 trans=np.median(v-u,axis=0)
 # Robust affine fit using iterated reweighting, then locally correct the shift.
 def design(a):return np.c_[a,np.ones(len(a))]
 A=design(u);delta=v-u-trans
 if len(u)<3 or np.linalg.matrix_rank(A)<3:
  p=pred+trans;return np.stack([p,p,p]),len(u),cdist(pred,u).max(1)
 w=np.ones(len(u))
 for _ in range(12):
  g=np.sqrt(w[:,None])
  beta=np.linalg.lstsq(A*g,delta*g,rcond=None)[0]
  r=delta-A@beta
  err=np.linalg.norm(r,axis=1)
  # 2.5 robust marginal SD, with a 1px minimum.
  w=np.minimum(1,max(1.,np.median(err)/np.sqrt(2*np.log(2))*2.5)/np.maximum(err,1.e-10))
 d,i=cKDTree(u).query(pred,k=min(12,len(u)))
 local=np.median(r[i],axis=1)
 p=pred+trans
 f=p+design(pred)@beta
 return np.stack([p,f,f+local]),len(anchors),d[:,-1]
def position(x,y,z,keys,seed):
 cv=np.random.default_rng(seed).permutation(len(keys))%5
 p=np.zeros((3,len(keys),2));q=np.zeros_like(p)
 info=np.zeros((len(keys),4))
 for i in range(5):
  k=keys[cv==i]
  for a,h,j in [(x,p,0),(z,q,1)]:
   r,n,d=predict(a,y,k,k)
   h[:,cv==i]=r
   info[cv==i,j]=n
   info[cv==i,j+2]=d
 return p,q,np.column_stack([cv,info])
def rms2(a,b,v):
 # d^2 relative to both endpoints, not just their midpoint.
 return cdist((a+b)*.5,v,'sqeuclidean')+np.sum((a-b)**2,axis=1,keepdims=True)*.25
def candidate(d2,sim,avoid=None):
 score=sim-d2/128.
 ix=np.arange(len(score))
 if avoid is not None:
  valid=avoid>=0
  score[ix[valid],avoid[valid]]=-np.inf
 best=score.argmax(1);reversed_ok=score.argmax(0)[best]==ix
 margin=score[ix,best].copy()
 score[ix,best]=-np.inf
 margin-=score.max(1)
 return dict(j=best,dist=np.sqrt(d2[ix,best]),sim=sim[ix,best],margen=margin,reciproco=reversed_ok)
def trio(triple,animal,start):
 x,y,z=triple
 a,b,c=map(lookup,triple)
 k=np.array(sorted(a.keys()&c.keys()))
 u=np.array([a[j]for j in k]);v=np.array([c[j]for j in k])
 truth=np.array([b.get(j,-1)for j in k])
 p,q,data=position(x,y,z,k,741306+animal*10+start)
 yn=y['coord']
 assert np.isfinite(yn).all() and np.isfinite(p).all() and np.isfinite(q).all()
 # Patches are normalized in c74_recorte.
 sim=((x['patch'][u].astype(float)+z['patch'][v])*.5)@y['patch'].astype(float).T
 main=rms2(p[-1],q[-1],yn)
 g=candidate(main,sim);neg=candidate(main,sim,truth)
 ii=np.arange(len(k));j=g['j']
 r=dict(animal=animal,uso='calibrar'if animal in trainset()else'probar',terna=str(123+start*111),clave=k,
        extremo0=u,extremo1=v,medio=truth,pliegue=data[:,0],anclas0=data[:,1],anclas1=data[:,2],
        radio0=data[:,3],radio1=data[:,4],conocida=truth>=0,coincide=j==truth,
        referencia_aceptada=y['good'][j],enlace0=np.isin(y['tag'][j],list(a)),enlace1=np.isin(y['tag'][j],list(c)),
        centro_x=(p[-1]+q[-1])[:,0]*.5,centro_y=(p[-1]+q[-1])[:,1]*.5,
        desacuerdo=np.linalg.norm(p[-1]-q[-1],axis=1),**g,
        **{'sin_'+h:w for h,w in neg.items()})
 assert not np.any((truth>=0)&(neg['j']==truth))
 for e,label in enumerate(['traslacion','afin','local']):
  r[label]=np.where(truth>=0,np.sqrt(rms2(p[e],q[e],yn)[ii,truth]),np.nan)
 r['forma_real']=np.where(truth>=0,sim[ii,truth],np.nan)
 controls=[]
 for rot in range(8):
  shift=24*np.array([np.cos(rot*np.pi/4),np.sin(rot*np.pi/4)])
  pp,qq=p[-1]+shift,q[-1]+shift
  inside=np.logical_and.reduce([((h>=0)&(h<np.array([y['w'],y['h']]))).all(1)for h in (pp,qq)])
  cand=candidate(rms2(pp,qq,yn),sim)
  controls.append(pd.DataFrame(dict(animal=animal,terna=r['terna'],clave=k,giro=rot,dentro=inside,
                               aceptada=y['good'][cand['j']],**cand)))
 return pd.DataFrame(r),pd.concat(controls,ignore_index=True)
def run():
 total=[];null=[]
 for m,g,ids in groups('EOF'):
  x=[crop(i) for i in ids]
  for i in [0,1]:
   u,v=trio(x[i:i+3],m['animal'],i)
   total.append(u);null.append(v)
  print('Geometría',m['animal']+1,flush=True)
 private(pd.concat(total,ignore_index=True),'geometria')
 private(pd.concat(null,ignore_index=True),'desplazada')
if __name__=='__main__':run()
