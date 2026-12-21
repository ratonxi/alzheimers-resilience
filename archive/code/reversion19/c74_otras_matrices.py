"""Independent-session recordings. Link only through the authors' accepted component IDs."""
from c74_pares import *
from c74_conducta import integrate,union
def windows(task):
 if task=='CPFE':return [(5,245),(5,295)]
 if task=='OF':return [(5,665)]
 return [(5,575)]
def behavior_grid(z,a,b,robust=True):
 task=str(z['kind']);T=b-a;t=z['bt'];xy=z['xy']
 assert t[0]<a<b<t[-1]and np.all(np.diff(t)>0)
 # Integrate precisely over the support of each video observation.
 mid=np.r_[t[0],(t[:-1]+t[1:])*.5,t[-1]]
 u=np.unique(np.r_[mid[(mid>a)&(mid<b)],np.arange(a,b+1.)])
 v=(u[:-1]+u[1:])*.5
 h=csr_matrix((np.diff(u),(np.floor(v-a).astype(int),np.searchsorted(mid,v)-1)),shape=(T,len(t)))
 assert np.allclose(h.sum(1),1)
 edges=np.arange(a,b+1.)
 freezing=integrate(union(z.get('freezing',[]),a,b),edges)
 objects=integrate(union(z.get('objects',[]),a,b),edges)
 clock=np.arange(T)//30
 time=np.eye(clock.max()+1)[clock]
 if task=='CPFE':
  point=xy/np.array([29.,24.])*2-1;speed=np.zeros(len(t))
  good=np.isfinite(point).all(1);r=np.zeros(len(t));outlier=np.zeros(len(t),bool)
 else:
  assert np.max(abs(t-z['st']))<1.e-6
  point=(xy-z['arena'].mean(1))/(np.diff(z['arena'],axis=1).ravel()/2)
  r=np.max(abs(point),1)if task=='EOF'else np.linalg.norm(point,axis=1)
  speed=z['speed']
  outlier=(speed<0)|(speed>100)
  good=np.isfinite(point).all(1)&np.isfinite(speed)
  if robust:
   good&=r<=1.10
   speed=speed.clip(0,100)
 bin0=np.floor((np.nan_to_num(point)+1)*3).astype(int).clip(0,5)
 j=np.where(good,bin0[:,0]*6+bin0[:,1],36)
 pos=h@np.eye(37)[j]
 w=np.maximum(1.-pos[:,36],1.e-10)
 speed1=(h@np.where(good,speed,0.))/w
 rad=(h@np.where(good,r,0.))/w
 assert np.isfinite(pos).all()and np.allclose(pos.sum(1),1.)
 if task=='CPFE':
  feat=np.column_stack([time,pos,freezing])
  state=(freezing>=.5).astype(int)
 else:
  state=np.digitize(speed1,[2,5])*2+(rad>=.8)
  feat=np.column_stack([time,pos,np.eye(6)[state],np.log1p(np.maximum(0,speed1)),np.sqrt(np.maximum(0,speed1)),rad,rad*rad])
  assert np.isfinite(feat).all()
 return dict(x=feat,time=time,pos=pos,state=state,freeze=freezing,object=objects,missing=pos[:,36].mean(),
             extreme=(h@outlier.astype(float)).mean(),exterior=(h@(r>1.10).astype(float)).mean(),
             mspeed=speed1.mean(),geometric=(pos[:,:36].sum(0)>=1.).sum())
def spikes(z,a,b,positive=False):
 assert z['t'][0]<=a<b<=z['t'][-1]
 tt=z['t'][z['frame']];sel=z['accepted']
 n=len(sel);keep=(tt>=a)&(tt<b)
 if positive:keep&=z['strength']>0
 k=np.floor(tt[keep]-a).astype(int)
 X=np.bincount(k*n+z['com'][keep],minlength=n*(b-a)).reshape((b-a,n))
 if not positive:assert np.array_equal(X.sum(0),counts(z,a,b))
 assert np.all(X[:,~z['has']]==0)
 return X[:,sel].astype(float)
def make(y,w,mode):
 if mode=='cruda':return y-y.mean(0)
 if mode=='local':return project(y,w['time'])
 q=project(y,w['x'])
 if mode=='conducta':return q
 assert mode=='completa'
 total=q.sum(1,keepdims=True)
 if np.linalg.norm(total)<1.e-9:return q
 return q-total@((total.T@q)/(total.T@total)[0,0])
def one(z,i,a,b,robust=True,opt=True):
 t=z['accepted'];ids=z['gid'][t];has=z['has'][t]
 assert np.all(ids>0)and len(ids)==len(np.unique(ids))
 y=spikes(z,a,b);w=behavior_grid(z,a,b,robust)
 pos=spikes(z,a,b,True)
 h=dict(gids=ids,has=has,counts=y,positive=pos,x=w)
 if opt:
  if str(z['kind'])=='OF':raise RuntimeError('Usar la máscara OF compartida')
  assert pairfile(i).exists(),(i,'falta extraer la máscara')
  h.update(opt=opt_read([z],i))
 return h
def sessions(task,variant=0,robust=True,opt=True):
 a,b=windows(task)[variant]
 for m,g,ids in groups(task):
  if not all(z['t'][-1]>=b for z in g):continue
  if task!='OF':
   assert all(np.array_equal(z['regmat'],g[0]['regmat'])for z in g)
   tables=[one(z,i,a,b,robust,opt)for z,i in zip(g,ids,strict=True)]
  else:
   mask=opt_read(g,ids[0])
   tables=[one(z,i,a,b,robust,False)for z,i in zip(g,ids,strict=True)]
   for t in tables:t.update(opt=mask)
  daylabels=[str(z['step']).removeprefix('S')for z in g]
  yield m,tables,daylabels
def indexed(t):
 keys=sorted(set.union(*(set(z['gids'])for z in t)))
 N=len(keys);r=np.full((N,len(t)),-1,dtype=int)
 for j,z in enumerate(t):r[np.searchsorted(keys,z['gids']),j]=np.arange(len(z['gids']))
 assert (r>=0).any(1).all()
 return r
def history(t,source='counts'):
 r=indexed(t);has=r>=0;sp=np.zeros_like(r)
 for j,z in enumerate(t):
  has[:,j]&=z['has'][r[:,j]]
  sp[has[:,j],j]=z[source][:,r[has[:,j],j]].sum(0).astype(int)
 assert np.all(sp[~has]==0)
 return r,has,sp
def recheck():
 info=[];windows0=[];traj=[]
 for task in ('EOF','MOF','CPFE','OF'):
  for m,t,days in sessions(task,opt=False):
   for j,(z,day)in enumerate(zip(t,days,strict=True)):
    w=z['x']
    info.append(dict(**m,dia=day,n=len(z['gids']),has=sum(z['has']),n_ec=sum(z['counts'].sum(0)>0),
       eventos=int(z['counts'].sum()),neg=int(z['counts'].sum()-z['positive'].sum()),
       falta=w['missing'],recorte=w['extreme'],fuera=w['exterior'],promedio_vel=w['mspeed'],cuadros1=w['geometric'],
       inmovil=w['freeze'].mean(),objetos=w['object'].mean()))
   for source in ['counts','positive']:
    r,has,sp=history(t,source)
    use=(r>=0).all(1)
    windows0.append(dict(**m,senal=source,union=len(r),comun=use.sum(),medida=has.all(1).sum(),activa=(sp>0).all(1).sum(),
          quince=(sp>=15).all(1).sum(),ancla=(r[:,0]>=0).sum(),dos=((r[:,0]>=0)&(r[:,-1]>=0)).sum(),
          alguna=(sp>0).any(1).sum()))
    if task not in ('OF','EOF'):continue
    for j in range(len(t)-2):
     v=r[:,j:j+3];u=has[:,j:j+3];p=sp[:,j:j+3]
     i,h,k=p.T;pos=(i>0)&(k>0);outside=pos&~u[:,1];silent=pos&u[:,1]&(h==0)
     both=pos&u[:,1]&(h>0);alive=u.all(1)
     assert np.array_equal(pos,silent|both|outside)and np.all(silent<=alive)
     traj.append(dict(**m,senal=source,trio=''.join(days[j:j+3]),registradas=(v>=0).all(1).sum(),con_columna=alive.sum(),
           n_inicial=(i>0).sum(),inicial_comun=sum((i>0)&alive),extremos=sum(pos),ausente=sum(outside),
           sin_id=sum(pos&(v[:,1]<0)),sin_columna=sum(pos&(v[:,1]>=0)&~u[:,1]),cero=sum(silent),cinco=sum(silent&(i>=5)&(k>=5)),
           diez=sum(silent&(i>=10)&(k>=10)),activas=sum(both),n_alta=sum((p>=15).all(1))))
  print(task,flush=True)
 a,b,c=map(pd.DataFrame,(info,windows0,traj))
 for v,k in [(a,'sesiones'),(b,'medibles'),(c,'tercias')]:private(v,k)
 for v,k,fields in [(b,'medibles',['tarea','senal']),(c,'tercias',['tarea','senal','trio'])]:
  h=v.drop(columns=['animal','grupo','cond','sex','edad','fecha']).groupby(fields,as_index=False).sum(numeric_only=True)
  out(h,k);print(h.to_string(index=False),flush=True)
 summary=[]
 for (name,day),v in a.groupby(['tarea','dia']):
  h=dict(tarea=name,dia=day,ratones=len(v))
  for col in ['n','has','n_ec','eventos','neg']:h[col]=v[col].sum()
  for col in ['falta','recorte','fuera','promedio_vel','cuadros1','inmovil','objetos']:
   h[col+'_media']=v[col].mean();h[col+'_min']=v[col].min();h[col+'_max']=v[col].max()
  summary.append(h)
 out(summary,'sesiones')
if __name__=='__main__':recheck()
