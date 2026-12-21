"""Challenges to apparent profile continuity. External head-mounted camera motion ≠ tissue motion."""
from c74_vecino import *
from scipy import linalg
def pose(i):
 with h5py.File(path(i))as f:
  x=f['processing/behavior/PoseEstimation']
  labels=[k for k in x if 'scope'in k.lower()]
  def track(k):
   t=seconds(x[k]);q=x[k]['confidence'][:];p=x[k]['data'][:].astype(float)
   assert p.shape==(len(q),2) and len(t)==len(q)and np.min(np.diff(t))>0
   return t,q,p
  tr=[track(k)for k in labels];choice=int(np.argmax([np.nanmedian(z[1])for z in tr]))
  t,q,pos=tr[choice];assert t[0]<5 and t[-1]>575
  body=track('bodycenter');head=track('headcenter')
  tm=np.arange(5,575.0001,.25)
  def sample(a):
   t,q,p=a
   # Only use measurements with high tracking confidence within 100 ms.
   x=np.searchsorted(t,tm).clip(1,len(t)-1)
   j=x-(tm-t[x-1]<=t[x]-tm)
   ok=np.isfinite(p[j]).all(1)&(q[j]>=.8)&(abs(t[j]-tm)<=.1)
   return p[j],ok,np.nan_to_num(q[j])
  u,v,w=sample(tr[choice]),sample(body),sample(head)
  def motion(w):
   a,valid,prob=w
   ok=valid[1:]&valid[:-1]
   delta=np.where(ok[:,None],np.diff(a,axis=0),0)
   speed=np.linalg.norm(delta,axis=1)
   d=np.diff(delta,axis=0,prepend=delta[:1])
   ac=np.where(ok&np.r_[False,ok[:-1]],np.linalg.norm(d,axis=1),0)
   return speed,ok,np.column_stack([np.minimum(speed,75),np.log1p(speed),delta.clip(-75,75),np.log1p(ac),
          ok,prob[:-1],prob[1:]])
  m,z,h=[motion(f)for f in (u,v,w)]
  direction=w[0]-v[0];length=np.linalg.norm(direction,axis=1);ok=v[1]&w[1]&(length>.1)
  unit=np.where(ok[:,None],direction/np.where(ok,length,1)[:,None],0)
  feats=np.column_stack([m[2],z[2],h[2],unit[:-1],np.diff(unit,axis=0),ok[:-1],np.where(ok,length,0)[:-1]])
  assert np.isfinite(feats).all()
  return dict(feat=feats,valid=m[1],speed=m[0],label=labels[choice],confidence=np.nanmedian(q),head=h[1])
def pca(x,k=5):
 if x.shape[1]<k:return np.zeros((len(x),0))
 if len(x)>x.shape[1]:
  _,V=linalg.eigh(x.T@x,subset_by_index=[x.shape[1]-k,x.shape[1]-1])
  return x@V
 _,V=linalg.eigh(x@x.T,subset_by_index=[len(x)-k,len(x)-1])
 return V
def prepare(z,w,x,pose,scale,omit):
 def adjust(u):
  if scale=='C':return u.reshape(-1,4,u.shape[1]).mean(1)
  return np.diff(u,axis=0,prepend=u[:1])
 def proj(u,design):
  q,ok=normalized(project(u,design))
  return normalized(project(q,q[:,x['accepted']].mean(1,keepdims=True)))
 a=adjust(x['C'].astype(float));b=adjust(x['residual'].astype(float))
 aux=w['x']if scale=='C'else np.repeat(w['x'],4,axis=0)
 def bin0(y):
  if scale!='C':return y
  return y.reshape(570,4,-1).mean(1).reshape((570,)+y.shape[1:])
 good=bin0(pose['valid'])>.74
 speed=bin0(pose['speed'])
 h=bin0(pose['feat'])
 v=np.column_stack([h[np.clip(np.arange(len(h))+j,0,len(h)-1)]for j in (-1,0,1)])
 F=np.column_stack([aux,v]);S,ok=proj(a,aux);Y,okp=proj(a,F)
 S1,_=proj(b,aux)
 other=~x['accepted'];other[omit]=False
 rk=pca(S1[:,x['accepted']],5)
 rr=pca(S[:,other],5)
 Z,okz=normalized(project(Y,np.column_stack([rk,rr])))
 power=np.sqrt(np.mean(S[:,x['accepted']]**2,axis=1))
 arousal=np.linalg.norm(pca(S[:,x['accepted']],3),axis=1)
 cut=np.median(speed[good])if sum(good)>0 else np.nan
 valid=np.ones(len(Y),bool)
 filters=dict(principal=(S,valid),pose=(Y,valid),bajo=(Y,good&(speed<=cut)),alto=(Y,good&(speed>cut)),
      sin_extremos=(S,(power<np.quantile(power,.90))&(arousal<np.quantile(arousal,.90))),otras=(Z,valid))
 entry=dict(potencia=np.corrcoef(power[good],speed[good])[0,1]if good.sum()>10 and np.std(speed[good])>1.e-10 else np.nan,
      fiables=good.mean(),velocidad_media=np.mean(speed[good])if good.sum()else np.nan)
 return filters,entry
def cross(z,K,query,anchor,valid,offset=0):
 n=len(query)
 j=np.arange(max(0,-offset),min(n,n-offset))
 inside=valid[j]&valid[j+offset]
 j=j[inside]
 if len(j)<20:return None
 u,ok=normalized(query[j]);f,ok2=normalized(anchor[j+offset])
 d=cdist(z['xy'][K],z['xy'][K]);r=np.median(d[np.triu_indices(len(K),1)])
 return u.T@f[:,K],(cdist(z['xy'],z['xy'][K])>=r)&(z['over'][:,K]==0)&ok[:,None]&ok2[None,K]
def temporal(X,idx,alt,p,V,A,M,K,seed,B=39):
 # Compare the same exact cells after a per-trace circular shift within each 30 s segment.
 ids,rev=np.unique(np.r_[idx,alt],return_inverse=True)
 f=np.unique(np.r_[ids,K]);target=np.searchsorted(f,ids);base=np.searchsorted(f,K)
 q=4 if len(X)==2280 else 1;rng=np.random.default_rng(seed)
 T=30*q;n=len(X);c=X[:,f].reshape(19,T,-1)
 sources=np.arange(c.shape[2]);clock=np.arange(T)[None,:,None]
 n1=rev[:len(idx)];n2=rev[len(idx):]
 out=[]
 mask=A&M[idx]&M[alt]
 normal=X[:,ids].T@X[:,K]
 observed=corr(V,normal[n1],mask)-corr(V,normal[n2],mask)
 for trial in range(B+1):
  count=1 if trial==0 else len(f)
  lag=rng.integers(1,30,(19,1,count))*q
  u=c[np.arange(19)[:,None,None],(clock+lag)%T,sources[None,None,:]].reshape(n,len(f))
  y=u[:,target].T@u[:,base]
  z=corr(V,y[n1],mask)-corr(V,y[n2],mask)
  if trial==0:
   assert np.allclose(y,normal,atol=1.e-9)and np.allclose(z,observed,atol=1.e-9,equal_nan=True)
  else:out.append(mean0(z))
 return dict(ventaja=mean0(observed),barajada=mean0(np.array(out)),sd=np.std(out),repeticiones=B,delta=mean0(observed)-mean0(np.array(out)))
def run():
 v=private_read('enlace_geo');s=[];t=[];qc=[]
 for meta,g,ids in groups('EOF'):
  w=[behavior_grid(z,5,575)for z in g]
  all0=[readall(i)for i in ids]
  po=[pose(i)for i in ids]
  j=meta['animal'];usage='calibrar'if j in trainset()else'probar'
  session=v[v.animal==j]
  omit=[np.array([],int)]+[session[(session.terna==tp)&session.pasa].j.to_numpy()for tp in ['123','234']]+[np.array([],int)]
  for scale in ['C','rapida']:
   idx=[]
   for h,(z,b,x,k,l)in enumerate(zip(g,w,all0,po,omit)):
    f,u=prepare(z,b,x,k,scale,l);idx.append(f)
    qc.append(dict(animal=j,dia=h+1,escala=scale,confianza=k['confidence'],etiqueta=k['label'],cubierta=k['head'].mean(),**u))
   for step in (0,1):
    tp=str(123+111*step)
    a=session[(session.terna==tp)&session.con_eventos]
    c=a[a.conocida&(a.nmedio>0)]
    candidate=a[a.pasa&~a.conocida&(a.estado=='rechazada')]
    known=c[c.pasa&c.coincide]
    tr=pd.concat([candidate,known],ignore_index=True)
    mid=all0[step+1];nums=tr[['extremo0','j','extremo1']].to_numpy(dtype=int)
    K=c[['extremo0','medio','extremo1']].to_numpy(dtype=int)
    riv=closest(mid,nums[:,1],omit[step+1],g[step+1]['snr'])['rechazada']
    assert np.min(riv)>=0
    for mode in idx[0]:
     offsets=([0,1,-1,4,-4]if scale=='rapida'else[0,1,-1])if mode=='principal'else[0]
     for off in offsets:
      H=[]
      for h in range(3):
       z=all0[h+step];Y,ok=idx[h+step][mode]
       H.append(cross(z,K[:,h],Y,Y,ok,off))
      if any(o is None for o in H):continue
      (U,D0),(W,M),(V,D1)=H
      for kind in ('candidata','referencia'):
       sel=tr.conocida.to_numpy()==(kind=='referencia')
       if not sel.any():continue
       left,r,right=nums[sel].T;jj=riv[sel]
       val=(U[left]+V[right])*.5;msk=D0[left]&D1[right]
       label=dict(animal=j,uso=usage,terna=tp,escala=scale,modo=mode,retardo=off/(4 if scale=='rapida'else 1),clase=kind)
       mm,y=compare(mid,r,val,W,msk,M,jj)
       if mode=='principal'and off==0:
        q=temporal(idx[step+1][mode][0],r,jj,0,val,msk,M,K[:,1],748238+10*j+step,39 if kind=='candidata'else 9)
        assert np.isclose(q['ventaja'],mm['ventaja'],atol=1.e-9)
        t.append(dict(**label,**q))
       snr=g[step+1]['snr'][r];keep=np.isfinite(y+snr)
       if keep.sum()>3 and np.ptp(snr[keep])>0 and np.ptp(y[keep])>0:rho=stats.spearmanr(snr[keep],y[keep]).statistic
       else:rho=np.nan
       s.append(dict(**label,rho_snr=rho,**mm))
  print('Movimiento',j+1,flush=True)
 a,b,f=pd.DataFrame(s),pd.DataFrame(t),pd.DataFrame(qc)
 private(a,'eof_pose');private(b,'eof_tiempo');private(f,'eof_externa')
 aggregate(a,b,f)
def aggregate(a,b,f):
 rows=[]
 for t,tag,keys in [(a,'perfil',['ventaja','propia','rival','acierto','rho_snr']),(b,'tiempo',['ventaja','barajada','delta'])]:
  for label,h in t.groupby(['escala','modo','retardo','clase']):
   scale,mode,lag,cl=label
   for key in keys:
    z=h.groupby('animal')[key].mean()
    m=dict(prueba=tag,escala=scale,modo=mode,retardo=lag,clase=cl,medida=key,ternas=len(h))
    rows.append(dict(**m,**fit(z)))
 d=pd.DataFrame(rows);sub=d.clase.eq('candidata')&d.medida.isin(['ventaja','delta'])&((d.prueba=='perfil')|(d.medida=='delta'))
 d.loc[sub,'holm_sens']=holm(d.loc[sub,'p_signos'])
 out(d,'eof_movimiento')
 out(f.groupby(['escala','etiqueta'],as_index=False).agg(sesiones=('dia','size'),confianza_min=('confianza','min'),confianza_media=('confianza','mean'),
    valida=('fiables','mean'),valida_min=('fiables','min'),cabeza=('cubierta','mean'),potencia=('potencia','mean'),potencia_min=('potencia','min'),potencia_max=('potencia','max')),'eof_pose')
 print(d[sub][['escala','modo','retardo','medida','n_animales','media','li','ls','positivos','p_signos','holm_sens']].round(5).to_string(index=False),flush=True)
if __name__=='__main__':run()
