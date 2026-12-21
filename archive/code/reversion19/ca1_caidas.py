from ca1_giro import *
from scipy.optimize import linear_sum_assignment
import time,os
def motivos(c,d,mid=1):
 a=c[..., (mid-1)%3,:];b=c[...,mid,:];f=c[...,(mid+1)%3,:]
 ra,rb,rf=a/d[...,(mid-1)%3,None],b/d[...,mid,None],f/d[...,(mid+1)%3,None]
 lost=(ra>0)&(rb<=.5*ra)
 up=(rf>0)&(rb<=.5*rf)
 gap=lost&up
 return {'cero':(b==0)&(a>0)&(f>0),'cero10':(b==0)&(a>=10)&(f>=10),'bajada':lost,
  'valle':gap,'valle10':gap&(a>=10)&(f>=10),'valle20':gap&(a>=20)&(f>=20),'valle_cerca':gap&(rf>=.8*ra)&(rf<=1.25*ra),
  'deficit':lost&(rf<=.5*ra),'vuelta':lost&(rf>=.8*ra),'pico':(rb>0)&(ra<=.5*rb)&(rf<=.5*rb),'estrecho':(np.min(c/d[...,None],axis=-2)>=.5*np.max(c/d[...,None],axis=-2))&(a>0)}
def bloques(ms,vs,nb=24,match=False):
 n=ms[0]['n'];a=[];vectors=[];norm=[]
 for m,v in zip(ms,vs):
  t=v['t']
  idx=np.floor(t/(t[-1]+.0001)*nb).astype(int).clip(0,nb-1)
  a.append(np.bincount(idx[m['fr']]*n+m['ne'],minlength=nb*n).reshape(nb,n))
  q=idx[m['ok']]
  z=(m['z'][m['ok']]*8+m['bins'][m['ok']]).astype(int)
  w=np.bincount(q*32+z,minlength=nb*32).reshape(nb,32)
  vectors.append(np.sqrt(w/np.maximum(w.sum(1,keepdims=True),1)))
  norm.append(np.bincount(q,minlength=nb)*m['duration']/len(q))
 if match:
  for i in [1,2]:
   _,ix=linear_sum_assignment(-vectors[0]@vectors[i].T)
   a[i]=a[i][ix];norm[i]=norm[i][ix]
 return np.stack(a,axis=1),np.stack(norm,axis=1)
def blocknull(ms,vs,rng,nrep=499,nb=24,match=False):
 blocks,norm=bloques(ms,vs,nb,match)
 ans=np.empty((nrep,3,ms[0]['n']),dtype=int)
 dur=np.empty((nrep,3))
 for start in range(0,nrep,33):
  j=min(nrep,start+33)
  order=rng.random((j-start,nb,3)).argsort(axis=2)
  ans[start:j]=blocks[np.arange(nb)[None,:,None],order].sum(1)
  dur[start:j]=norm[np.arange(nb)[None,:,None],order].sum(1)
 return ans,dur
def estratos(ms,rng,nrep=499,cond=True):
 # Cada neurona conserva todos sus eventos en cada estrato. Día y estrato conservan los totales observados.
 n=ms[0]['n']
 s=np.concatenate([(m['z'][m['fr']]*8+m['bins'][m['fr']]) for m in ms])
 if not cond:s*=0
 who=np.concatenate([m['ne'] for m in ms])
 when=np.repeat(np.arange(3),[len(m['ne']) for m in ms])
 assert len(who)==len(s)
 code=[];cells=[];start=[]
 for k in np.unique(s):
  z=s==k
  code.append(when[z]*n)
  cells.append(who[z])
  start.append(len(cells[-1]))
 seq=np.concatenate(cells)
 y=np.concatenate(code)
 bounds=np.r_[0,np.cumsum(start)]
 ans=np.empty((nrep,3,n),int)
 for j in range(nrep):
  for a,b in zip(bounds[:-1],bounds[1:]):rng.shuffle(seq[a:b])
  ans[j]=np.bincount(seq+y,minlength=3*n).reshape(3,n)
 return ans,np.array([m['duration'] for m in ms])
def compare(animal,vs,ms,nrep=499,seed=8534):
 counts=np.stack([coord(m)[1] for m in ms]);d=np.array([m['duration'] for m in ms])
 z=motivos(counts,d)
 rng=np.random.default_rng(seed)
 res=[];sims=[]
 for method in ['simple','grupo','b30','b30par','b120']:
  if method in ['simple','grupo']:
   a,b=estratos(ms,rng,nrep,method=='grupo')
   assert np.all(a.sum(2)==counts.sum(1)[None,:])
  else:a,b=blocknull(ms,vs,rng,nrep,6 if method=='b120' else 24,method=='b30par')
  assert np.all(a.sum(1)==counts.sum(0)[None,:])
  f=motivos(a,b)
  for key,sel in f.items():
   r=z[key].sum();s=sel.sum(1)
   row=dict(raton=animal,control=method,evento=key,real=r,espera=s.mean(),media_pct=100*s.mean()/sel.shape[1],real_pct=100*r/sel.shape[1],cel=sel.shape[1],n=nrep,
            li=np.quantile(s,.025),ls=np.quantile(s,.975),p_mas=(np.sum(s>=r)+1)/(nrep+1),p_menos=(np.sum(s<=r)+1)/(nrep+1))
   res.append(row)
   sims.append(s)
 return res,np.stack(sims)
def mapgap(vs,ms):
 C=[];X=[]
 for rep in [0,1,2]:
  # rep 0 sin separar selección y prueba, rep 1 / 2 alterna 30 s
  prev=ms
  test=ms
  if rep:
   train=[make(v,extra=v['t']//30%2==rep-1) if i!=1 else ms[i] for i,v in enumerate(vs)]
   test=[make(v,extra=v['t']//30%2!=rep-1) if i!=1 else ms[i] for i,v in enumerate(vs)]
   prev=train
  c=np.stack([coord(m)[1] for m in prev])
  d=np.array([m['duration'] for m in prev]);f=motivos(c,d)
  x=coord(test[0])[0];y=coord(test[2])[0]
  q=pieces(x,y)
  n0=np.stack([coord(m)[1] for m in test])/(np.array([m['duration'] for m in test])[:,None]/60)
  for k,g in list(f.items())+[('resto',~f['bajada']),('baja_pero_activa',f['bajada']&(c[1]>0)),('sin_grupo',c[1]>=0)]:
   h=g.sum();m=sim(x[g],y[g]) if h>=2 else np.nan
   row=dict(division=rep,evento=k,cel=h,fraccion=g.mean()*100,contribucion=q[g].sum()/len(g),propia=m,
      observado=q[g].mean() if h else np.nan,inicio=n0[0,g].mean() if h else np.nan,centro=n0[1,g].mean() if h else np.nan,final=n0[2,g].mean() if h else np.nan)
   X.append(row)
 return X
def main(nrep=999):
 d=tabla();start=time.time()
 sums=[];res=[];sel=[];gaps=[];weighted=[];observed=[]
 for ii,(animal,td) in enumerate(d.groupby('raton')):
  row=mkbase(td.iloc[0]);a=triplet(td)
  ms=[make(v) for v in a]
  c=np.stack([coord(m)[1] for m in ms])
  dur=np.array([m['duration'] for m in ms])
  blocks,_=bloques(ms,a,24,False)
  assert np.all(c==blocks.sum(0))
  sections=blocks.reshape(2,12,3,c.shape[1]).sum(1)
  for mid in (0,1,2):
   for name,h in motivos(c,dur,mid).items():
    starts=sections[:,(mid-1)%3,:][:,h]
    ends=sections[:,(mid+1)%3,:][:,h]
    y=dict(dia_valle=mid+1,evento=name,n=c.shape[1],cel=h.sum(),pct=100*h.mean(),cuatro_segmentos=int(((starts.min(0)>0)&(ends.min(0)>0)).sum()))
    sel.append(row|y)
  z,v=compare(animal,a,ms,nrep,533245+ii)
  res.extend(z);sums.append(v)
  observed.append(pd.DataFrame(z).real_pct.to_numpy())
  weighted.append(v*100/c.shape[1])
  gaps.extend(row|q for q in mapgap(a,ms))
  print(ii,round(time.time()-start,1),flush=True)
 total=pd.DataFrame(res);agg=[]
 for unit,sims,obs in [('celulas',np.sum(sums,axis=0),total.groupby(['control','evento'],sort=False).real.sum().values),
                      ('ratones',np.mean(weighted,axis=0),np.mean(observed,axis=0))]:
  for (j,p),s,r in zip(pd.DataFrame(z).iterrows(),sims,obs):
   t=total[(total.control==p.control)&(total.evento==p.evento)]
   e=prueba(t.real_pct-t.media_pct)
   q=dict(unidad=unit,control=p.control,evento=p.evento,real=r,espera=s.mean(),li=np.quantile(s,.025),ls=np.quantile(s,.975),
    p_mas=(np.sum(s>=r-1.e-10)+1)/(len(s)+1),p_menos=(np.sum(s<=r+1.e-10)+1)/(len(s)+1),p_media=e['p_media'],p_signo=e['p_signo'],pos=e['pos'])
   agg.append(q)
 out=pd.DataFrame(agg)
 save(out,'ca1_huecos');save(res,'ca1_huecos_raton');save(sel,'ca1_caidas');save(gaps,'ca1_caida_mapa')
 print(out.query("unidad=='celulas' and evento in ['cero','valle10','valle']").round(3).to_string(index=False),flush=True)
if __name__=='__main__':main()
