"""Blind channel and event selection for angular similarity in public bipolar recordings."""
from pal74_potencia import *
from pal74_duplicada import duplicate
from pal74_evaluar import choices,I,J,MATCH,holm,summary
import warnings
V0={'alta':('alta',(3,4)),'alta0':('alta0',(3,4)),'antes':('alta',(0,1)),
    'inicio':('alta',(2,)),'temprana':('alta',(3,)),'tardia':('alta',(4,)),'despues':('alta',(5,6))}
for k in ('mas_alta','theta','alfa','beta','baja','red'):V0[k]=(k,(3,4))
@lru_cache(maxsize=1)
def valid_rows():
 return pd.read_parquet(P/'validez.parquet')
@lru_cache(maxsize=1)
def people():
 return sorted(set(identifier(q)for q in files(K)))
@lru_cache(maxsize=200)
def sid0(i):
 m=filelist()[i]
 return ids().index(sid(m['events']))
def repeated(i):
 a,b=duplicate()[0];k=sid0(i)
 return 1 if k==a else 2 if k==b else 0
def groups0(flag='unica'):
 who=defaultdict(list)
 for i,w in valid_rows().iterrows():
  if not int(w['con_soporte']):continue
  if flag=='unica'and repeated(i)==2:continue
  if flag=='sin_dos'and repeated(i):continue
  if flag=='estricta'and (not int(w['estricta']) or repeated(i)==2):continue
  who[people().index(identifier(filelist()[i]['events']))].append(i)
 return dict(sorted(who.items()))
def usable(i):
 return bool(valid_rows().iloc[i]['con_soporte'])
@lru_cache(maxsize=180)
def electrode(i):
 u={v['name']:v for v in region(i)}
 pairs=[tuple(e['name'].split('-'))for e in ch(i)]
 assert len(pairs)==len(set(pairs))and all(len(t)==2 and all(v in u for v in t)for t in pairs)
 z=np.array([[u[v].get('ind.region','')for v in t]for t in pairs]);z0=np.array([[u[v].get('das.region','')for v in t]for t in pairs])
 g={'total':np.ones(len(z),bool)}
 for tag,lab in [('ITG','inferiortemporal'),('MTG','middletemporal'),('STG','superiortemporal'),('fusiforme','fusiform'),('entor','entorhinal')]:
  g[tag]=(z==lab).any(1);g[tag+'_dos']=(z==lab).all(1)
 g['temporal']=g['ITG']|g['MTG']|g['STG']
 g['hip']=np.isin(z0,['CA1','DG','CA3','subiculum','SUB']).any(1)
 g['sin_ITG']=~g['ITG']
 # deterministic maximal set of bipolar derivations with no shared contacts
 for k in ('total','ITG'):
  taken=set();mask=np.zeros(len(z),bool)
  for j,(a,b)in enumerate(pairs):
   if g[k][j]and a not in taken and b not in taken:
    taken.update([a,b]);mask[j]=True
  g[k+'_separados']=mask
 return pairs,z,g
def info(i):
 z,meta,t,hz=select(i)
 assert len(z)>=5 and int(valid_rows().iloc[i]['listas'])==len(z)
 assert all(r['person']==z[0]['person']for r in z)
 idx=np.stack([r['idx']for r in z]);dirs=np.stack([r['dirs']for r in z])
 assert np.array_equal(idx%2,np.broadcast_to(np.arange(6)%2,idx.shape))
 sess=sid0(i);who=people().index(z[0]['person'])
 rep=repeated(i)
 c=np.empty(idx.shape,bool);o=c.copy();first=c.copy();omit=c.copy();delay=np.empty(idx.shape)
 for l,r in enumerate(z):
  x=np.array(choices(r,'anotada'));y=np.array(choices(r,'primera'))
  true=np.array(r['targets'])
  c[l]=x==true;o[l]=x=='';first[l]=y==true;omit[l]=y==''
  for j in range(6):
   q=r['rec'][j]
   delay[l,j]=min((float(k['onset'])-r['b'][j]for k in q),default=np.inf)
   if not o[l,j]:assert any(clean(k['resp_word'])==x[j]for k in q)
 return dict(i=i,persona=who,sesion=sess,estado=rep,estricta=bool(meta['estricta']),idx=idx,dirs=dirs,c=c,o=o,
    primera=first,sin_palabra=omit,demora=delay,z=z,hz=hz)
def loaded(e):
 i=e['i'];q=opened(i)
 assert str(q['sha'])==json.loads(loc(i,'json').read_bytes())['sha_esperado']
 assert q['hz']==e['hz']
 assert np.array_equal(q['offset'],np.stack([a['offset']for a in e['z']]))
 assert np.all(q['band']==np.array(BAND)) and np.all(q['start']==np.array(WIN))
 assert q['validate'][0]==63
 assert np.array_equal(q['flags']==0,q['ok'])
 assert q['ok'].shape==(len(e['z'])*12,len(electrode(i)[0]),len(WIN))
 return q
def norm(y,mask):
 # shape L x phase x item x contact, independently on each phase of each session
 assert len(y.shape)==4 and y.shape[1:3]==(2,6)and mask.shape==y.shape
 m=mask&np.isfinite(y)
 ok=(m.mean((0,2))>=.90).all(0)
 keep=np.zeros_like(ok)
 out=np.full_like(y,np.nan,dtype=float)
 if not ok.any():return out,keep
 t=np.where(m[...,ok],y[...,ok],np.nan)
 med=np.nanmedian(t,axis=(0,2),keepdims=True)
 sd=1.4826*np.nanmedian(np.abs(t-med),axis=(0,2),keepdims=True)
 sd=np.where(sd>0,sd,np.nanstd(t,axis=(0,2),keepdims=True))
 t=np.minimum(med+6*sd,np.maximum(med-6*sd,t))
 t=t-np.nanmean(t,axis=(0,2),keepdims=True)
 std=np.nanstd(t,axis=(0,2),keepdims=True)
 good=(std[0,:,0,:]>1.e-10).all(0)
 keep[ok]=good
 out[...,keep]=t[...,good]/std[...,good]
 return out,keep
def center(t):
 # Leave entire list out. One observation per ordinal and stage in that list.
 n=np.sum(np.isfinite(t),axis=0,keepdims=True)-1
 v=t-(np.nansum(t,axis=0,keepdims=True)-t)/np.where(n>0,n,np.nan)
 v[n.repeat(len(t),axis=0)<2]=np.nan
 return v
def sample(q,tag):
 b,w=V0[tag];j=BAND.index(b)
 r=q['bands'][:,:,:,j];sel=r[:,:,list(w)]
 ok=(q['ok'][:,:,list(w)]&(sel>0)&np.isfinite(sel)).all(-1)
 y=sel.mean(-1,dtype=float)
 y=np.log(np.where(ok,y,1.)).reshape(-1,2,6,y.shape[1])
 return norm(y,ok.reshape(y.shape))
def readout(q,tag):
 t,m=sample(q,tag)
 return t,center(t),m
def sim(u,v,x,y,eligible,minimum=8):
 # Matched four-way support per query pair. u,v encode two different items, x,y ask about them.
 assert u.shape==v.shape==x.shape==y.shape
 n=int(eligible.sum())
 if n<minimum:
  res=np.full(u.shape[:-1],np.nan)
  return [res.copy()for _ in range(6)]
 uu,vv,xx,yy=[r[...,eligible]for r in (u,v,x,y)]
 common=np.isfinite(uu)&np.isfinite(vv)&np.isfinite(xx)&np.isfinite(yy)
 used=common.sum(-1)
 def unit(t):
  z=np.where(common,t,0.)
  norm=np.linalg.norm(z,axis=-1,keepdims=True)
  return z/np.where(norm>1.e-9,norm,np.nan)
 a,b,c,d=map(unit,(uu,vv,xx,yy))
 good=(used>=max(minimum,.8*n))
 def dot(a,b):return np.where(good,(a*b).sum(-1),np.nan)
 A=dot(a,c);B=dot(b,d);C0=dot(a,d);D0=dot(b,c)
 delta=.5*(A+B-C0-D0)
 assert np.nanmax(abs(delta),initial=0.)<=2.00001
 assert np.allclose(delta,.5*dot(a-b,c-d),equal_nan=True,atol=1.e-9)
 return delta,A,B,C0,D0,np.where(np.isfinite(delta),used,np.nan)
def signs(v,MC=199999):
 a=np.asarray(v,dtype=float);a=a[np.isfinite(a)]
 a=np.where(abs(a)<=1.e-11,0.,a);a=a[a!=0]
 n=len(a)
 if not n:return 1.
 limit=abs(np.sum(a))-1e-11
 if n<=26:
  def sums(t):
   y=np.zeros(1)
   for x in t:y=np.concatenate([y+x,y-x])
   return y
  x=sums(a[:n//2]);y=np.sort(sums(a[n//2:]))
  if limit<=0:return 1.
  k=np.searchsorted(y,-limit-x,side='right')+len(y)-np.searchsorted(y,limit-x,side='left')
  return k.sum()/float(len(y)*len(x))
 rng=np.random.default_rng(746837)
 k=0
 for h in range(0,MC,4096):
  vals=(rng.integers(0,2,(min(MC-h,4096),n),dtype=np.int8)*2-1)@a
  k+=int(np.sum(abs(vals)>=limit))
 return (1+k)/(1+MC)
def summary_t(v,testing=True):
 y=np.asarray(v,float);y=y[np.isfinite(y)]
 z=summary(y,0)
 if testing and len(y)>1:z.update(p_inversion=signs(y))
 return z
def local_df(t,k):
 p=P/(k+'.parquet');q=p.with_suffix('.nuevo.parquet');t.to_parquet(q,index=False);q.replace(p)
def here(k):return pd.read_parquet(P/(k+'.parquet'))
def verify():
 rng=np.random.default_rng(7392)
 for n in range(1,11):
  y=rng.integers(-10,11,n)
  brute=np.array([np.sum(y*t)for t in itertools.product([1,-1],repeat=n)])
  assert np.mean(abs(brute)>=abs(y.sum()))==signs(y)
 for shape in [(27,38,25),(15,40,9),(3,2,13)]:
  v=rng.normal(size=(*shape,4))
  e=rng.uniform(size=shape[-1])>.1
  v[rng.uniform(size=(*shape,4))<.035]=np.nan
  z=sim(*np.moveaxis(v,-1,0),e,4)[0]
  for i0 in range(shape[0]):
   for j0 in range(shape[1]):
    x=v[i0,j0]
    r=x[np.isfinite(x).all(-1)&e].T
    if r.shape[1]<max(4,.80*e.sum()):assert np.isnan(z[i0,j0]);continue
    q=r/np.linalg.norm(r,axis=1,keepdims=True)
    truth=(q[0]-q[1])@(q[2]-q[3])*.5
    assert np.isclose(truth,z[i0,j0])
 t=rng.normal(size=(8,2,6,40));mask=np.ones_like(t,bool);mask[:2,1,:,0]=False
 q,e=norm(t,mask);assert e.sum()==39 and not e[0]
 y=center(q)
 assert np.allclose(y[2,...,e].T.transpose(1,0,2),q[2][...,e]-np.mean(np.delete(q,2,axis=0)[...,e],0))
 print('Verificados cosenos, soporte pareado, centrado y signos.')
if __name__=='__main__':verify()
