"""Regional negative controls for apparent coactivity stability. Supports independent recordings."""
from c74_perfil_eof import *
from c74_otras_matrices import spikes
from scipy.sparse import csr_matrix
def series(a,b,mode):
 if mode=='rapida':
  c=a['C'].astype(float);c=np.diff(c,axis=0,prepend=c[:1])
  w=np.repeat(b['x'],4,axis=0)
 elif mode=='aumento':
  x=a['C'].astype(float);c=np.maximum(np.diff(x,axis=0,prepend=x[:1]),0).reshape(len(x)//4,4,-1).sum(1)
  w=b['x']
 else:
  c=a['residual'if mode=='residual'else'C'].reshape(len(a['C'])//4,4,-1).mean(1,dtype=float)
  w=b['x']
 v,ok=normalized(project(c,w))
 mean=v[:,a['accepted']].mean(1,keepdims=True)
 u,ok=normalized(project(v,mean))
 if mode in('pc3','pc10'):
  from scipy import linalg
  k=int(mode[2:])
  z=u[:,a['accepted']]
  s,R=linalg.eigh(z@z.T,subset_by_index=[len(z)-k,len(z)-1])
  u,ok=normalized(project(u,R))
 return u,ok
def anchor_events(z,b,start,end):
 q=z['accepted'];n=len(q);tt=z['t'][z['frame']];keep=(tt>=start)&(tt<end);bin0=np.floor(tt[keep]-start).astype(int)
 y=np.bincount(bin0*n+z['com'][keep],minlength=n*(end-start)).reshape(end-start,n).astype(float)
 assert np.array_equal(y[:,q],spikes(z,start,end))
 # Keep accepted and rejected separate. For the reference mean use only the accepted columns.
 x=np.zeros_like(y);valid=np.zeros(n,bool)
 v,ok=normalized(project(y[:,q],b['x']));mu=v.mean(1,keepdims=True)
 u,ok=normalized(project(v,mu))
 x[:,q]=u;valid[q]=ok
 if (~q).any():
  v,ok=normalized(project(y[:,~q],b['x']))
  u,ok=normalized(project(v,mu))
  x[:,~q]=u;valid[~q]=ok
 return x,valid
def closest(x,vk,omit,snr):
 # Each alternative belongs to this same session. Never use a distant profile to choose it.
 n=len(vk);a=x['accepted'];raw=x['C'].astype(float)
 ids=np.arange(len(a));z=np.isin(ids,vk)
 d=cdist(x['xy'][vk],x['xy']);d[np.arange(n),vk]=np.inf
 other=~a&~np.isin(ids,omit)
 shape=x['stats'][:,0]
 amp=np.diff(np.quantile(raw,[.01,.99],axis=0),axis=0).ravel()
 aux=np.stack([np.log(shape)/.7,np.log(np.maximum(amp,1.e-6))/.7,np.log1p(np.nan_to_num(snr).clip(0,100))/.7],1)
 joint=np.hypot(d/40,cdist(aux[vk],aux))
 def choose(valid,cost):
  v=np.where(valid,cost,np.inf)
  j=np.argmin(v,axis=1)
  j[~np.isfinite(v[np.arange(n),j])]=-1
  return j
 return dict(rechazada=choose(other,d),aceptada=choose(a,d),parecida=choose(other&(d<40),joint),misma_clase=choose(z,d))
def anchor_pairs(s,anchor):
 k=anchor.T
 d=np.maximum.reduce([cdist(a['xy'][v],a['xy'][v])for a,v in zip(s,k,strict=True)])
 ok=np.logical_and.reduce([a['over'][v][:,v]==0 for a,v in zip(s,k,strict=True)])
 i,j=np.where(np.triu(ok&(d<=30),1))
 taken=np.zeros(len(d),bool);keep=[]
 for l in np.argsort(d[i,j],kind='stable'):
  a=i[l];b=j[l]
  if taken[a]or taken[b]:continue
  keep.append(l);taken[[a,b]]=True
 return i[keep],j[keep]
def profiles(x,U,K,targets,events=None):
 v,ok=U;f,elig=events if events is not None else U
 d=cdist(x['xy'][K],x['xy'][K])
 if len(K)<2:raise ValueError('anclas insuficientes')
 r=np.median(d[np.triu_indices(len(K),1)])
 t=np.unique(targets)
 z=v[:,t].T@f[:,K]
 m=(cdist(x['xy'][t],x['xy'][K])>=r)&(x['over'][t][:,K]==0)&ok[t,None]&elig[None,K]
 i=np.searchsorted(t,targets)
 return z[i],m[i]
def compare(x,idx,V,W,A,B,j,pair=None):
 # V = source, W = destination. Rows are candidates, followed by all alternative profiles in W, i.e. B indexed by actual component ID.
 valid=j>=0
 q=A&B[idx]&B[j]&valid[:,None]
 w=W[idx];u=W[j]
 if pair is not None:
  i,k=pair
  q=q[:,i]&q[:,k]
  V,w,u=(t[:,i]-t[:,k]for t in (V,w,u))
 v0=corr(V,w,q);v1=corr(V,u,q)
 ok=np.isfinite(v0+v1)
 y=np.where(ok,v0-v1,np.nan)
 d=np.linalg.norm(x['xy'][idx]-x['xy'][j],axis=1);o=x['over'][idx,j]
 res=dict(n=len(idx),rivales=sum(valid),util=sum(ok),anclas=q[ok].sum(),propia=mean0(v0[ok]),rival=mean0(v1[ok]),
     ventaja=mean0(y),acierto=mean0((np.sign(y)+1)*.5),distancia=mean0(d[ok]),solapa=mean0(o[ok]),
     comparten=sum(ok&(o>0)),inferior_20=sum(ok&(d<20)))
 return res,y
def summarize(a,name):
 r=[]
 for u in ['ambos','probar','calibrar']:
  sub=a if u=='ambos'else a[a.uso==u]
  for tp in ['ambas','123','234']:
   t=sub if tp=='ambas'else sub[sub.terna==tp]
   for (mode,rule,c,kind),q in t.groupby(['modo','regla','clase','vecina'],sort=False):
    for k in ['propia','rival','ventaja','acierto','distancia','solapa']:
     info=dict(uso=u,terna=tp,modo=mode,regla=rule,clase=c,vecina=kind,medida=k,n=q.n.sum(),util=q.util.sum(),
          sesiones=len(q),anclas=q.anclas.sum(),comparten=q.comparten.sum(),inferior_20=q.inferior_20.sum())
     h=q.groupby('animal')[k].mean()
     r.append(dict(**info,**fit(h,tp=='ambas'and k=='ventaja')))
 x=pd.DataFrame(r)
 main=x.query("uso=='ambos'and terna=='ambas'and regla=='principal'and clase=='candidata'and medida=='ventaja'")
 x.loc[main.index,'holm_sens']=holm(main.p_signos)
 out(x,name)
 k=x.query("uso=='ambos'and terna=='ambas'and regla=='principal'and medida=='ventaja'and (vecina=='rechazada'or modo=='C')")[['clase','vecina','modo','n','util','n_animales','media','li','ls','positivos','p_signos','holm_sens']]
 print(k.round(5).to_string(index=False),flush=True)
def eof():
 v=private_read('enlace_geo');s=[]
 for meta,g,ids in groups('EOF'):
  w=[behavior_grid(z,5,575)for z in g]
  all0=[readall(i)for i in ids]
  j=meta['animal'];usage='calibrar'if j in trainset()else'probar'
  events=[anchor_events(z,b,5,575)for z,b in zip(g,w)]
  save={}
  for mode in ['C','pc3','pc10','rapida','aumento','eventos','residual','gradiente']:
   if mode in ('eventos','gradiente'):U=first_U
   else:U=[series(x,y,mode) for x,y in zip(all0,w)]
   if mode=='C':first_U=U
   for step in (0,1):
    tp=str(123+111*step)
    t=v[(v.animal==j)&(v.terna==tp)]
    omit=t[t.pasa].j.to_numpy()
    a=t[t.con_eventos&t.conocida&(t.nmedio>0)]
    candidate=t[t.con_eventos&t.pasa&~t.conocida&(t.estado=='rechazada')]
    known=a[a.pasa&a.coincide]
    tr=pd.concat([candidate,known],ignore_index=True)
    mid=all0[step+1];nums=tr[['extremo0','j','extremo1']].to_numpy(dtype=int)
    K=a[['extremo0','medio','extremo1']].to_numpy(dtype=int)
    x=[];m=[]
    for h in range(3):
     target=nums[:,h]if h!=1 else np.arange(len(mid['tag']))
     y,b=profiles(all0[step+h],U[step+h],K[:,h],target,events[step+h]if mode=='eventos'else None)
     x.append(y);m.append(b)
    pair=anchor_pairs(all0[step:step+3],K)if mode=='gradiente'else None
    for r,p in [('principal',(3,.85,0)),('estricto',(2,.90,.10))]:
     for kind in ('candidata','referencia'):
      u=hit(tr,p)&(tr.conocida.to_numpy()==(kind=='referencia'))
      if not np.any(u):continue
      idx=nums[u,1];key=(step,r,kind)
      if key not in save:save[key]=closest(mid,idx,omit,g[step+1]['snr'])
      for tag,alt in save[key].items():
       z,y=compare(mid,idx,(x[0][u]+x[2][u])*.5,x[1],m[0][u]&m[2][u],m[1],alt,pair)
       s.append(dict(animal=j,uso=usage,terna=tp,modo=mode,regla=r,clase=kind,vecina=tag,**z))
  print('Vecinas',j+1,flush=True)
 a=pd.DataFrame(s);private(a,'cercanas_eof')
 summarize(a,'eof_vecinas')
if __name__=='__main__':eof()
