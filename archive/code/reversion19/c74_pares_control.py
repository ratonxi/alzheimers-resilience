"""Controls for within-animal edge similarity. Never use edges as independent subjects."""
from c74_pares import *
def split(features,rng):
 # Median partition into groups of 4 to 9, with near-tied dimensions chosen at random.
 def sort0(i):
  if len(i)<10:return [i]
  s=features[i].std(0)
  j=int(rng.choice(np.flatnonzero(s>=s.max()*.80)))
  ix=i[np.argsort(features[i,j],kind='stable')]
  n=len(i)//2
  return sort0(ix[:n])+sort0(ix[n:])
 return sort0(np.arange(len(features)))
def assignments(d,counts,rng,B):
 a=(d-d.mean(0))/np.maximum(d.std(0),.001)
 e=np.log1p(counts);e=(e-e.mean(0))/np.maximum(e.std(0),.001)
 n=len(counts)
 for key in ('libre','lugar','mixto'):
  for u in range(B):
   p=np.empty(n,dtype=int)
   if key=='libre':g=[np.arange(n)]
   else:g=split(a if key=='lugar'else np.column_stack([a,e]),rng)
   for i in g:
    z=rng.permutation(i);p[z]=np.roll(z,1)
   assert np.array_equal(np.sort(p),np.arange(n))and np.all(p!=np.arange(n))
   yield key,p
def normalize_scores(x):
 v=normed(x)
 if not np.allclose((v*v).sum(1),1):return np.full(3,np.nan)
 u=v[:2]@v[2]
 return np.array([u[0],u[1],u[1]-u[0]])
def addr(M,h):
 # Use the same transformations over the full unordered set for the observed and control data.
 u=adjust(M,h,'distancia')
 z=normalize_scores(u[:,h['sels']['lejanos']])
 return u,z
def storage(meta,answer,how,label,obs,values):
 z=np.stack(values)
 delta=z[:,:3]-z[:,3:6]
 for j,t in enumerate(('r13','r23','d2313')):
  v=z[:,3+j];b=z[:,j]
  assert np.isfinite(v+b).all()
  answer.append(dict(**meta,control=how,soporte=label,medida=t,repeticiones=len(b),original=obs[j],
      retenida=b.mean(),nulo=v.mean(),cambio=delta[:,j].mean(),p_ind_mas=(1+sum(delta[:,j]<=1.e-12))/(1+len(b)),
      sd_delta=delta[:,j].std(ddof=1),pares=z[:,6].mean(),pares_min=z[:,6].min()))
def permute(h,x,M,y,meta,seed,B):
 rng=np.random.default_rng(seed);a=h['ids']
 u,z=addr(M,h)
 i,j=h['x'],h['y'];far=h['sels']['lejanos']
 v=np.zeros((len(a),len(a)));v[i,j]=v[j,i]=u[2]
 b=np.zeros_like(v,dtype=bool);b[i,j]=b[j,i]=far
 X=x['coord'][a];Y=y[a]
 score=defaultdict(list);info=defaultdict(list)
 r=[];q=[]
 for name,p in assignments(X,Y,rng,B):
  pos=np.mean(np.linalg.norm(X-X[p],axis=1));freq=np.mean(abs(np.log1p(Y)-np.log1p(Y[p])))
  info[name].append((pos,freq))
  shuffled=v[p[i],p[j]]
  for label,valid in [('base',far),('ambos',far&b[p[i],p[j]])]:
   full=u[:,valid];actual=z if label=='base'else normalize_scores(full)
   comp=normalize_scores(np.vstack([full[:2],shuffled[valid]]))
   score[name,label].append(np.r_[actual,comp,sum(valid)])
 for (name,label),vals in score.items():storage(meta,r,'identidad_'+name,label,z,vals)
 for k,v in info.items():
  delta=np.mean(v,axis=0)
  q.append(dict(**meta,control=k,distancia=delta[0],log_cuenta=delta[1],n=len(a)))
 return r,q
def surrogates(q,rng,B):
 z=q[2];y,x=pooled(z,1);t,n=y.shape
 time=np.arange(t)[:,None];units=np.arange(n)[None,:]
 assert t==660
 v=z['speed'].reshape(t,4).mean(1);r=z['r'].reshape(t,4).mean(1)
 xy=z['xy'].reshape(t,4,2).mean(1)
 pos=np.floor((xy+1)*1.5).astype(int).clip(0,2);bin0=pos[:,0]*3+pos[:,1]
 state=bin0*6+np.digitize(v,[2,5])*2+(r>=.8)
 clock=np.arange(t)//110
 labels={'conducta':state,'conducta_tiempo':state+54*clock}
 bins={k:[a for a in (np.flatnonzero(w==i)for i in np.unique(w))if len(a)>1]for k,w in labels.items()}
 for how in ('bloques','conducta','conducta_tiempo'):
  for i in range(B):
   if how=='bloques':
    k=rng.integers(30,size=(22,n))
    idx=time//30*30+(time+k[time[:,0]//30])%30
   else:
    idx=np.broadcast_to(time,(t,n)).copy()
    for b in bins[how]:
     idx[b]=b[np.argsort(rng.random((len(b),n)),axis=0)]
   s=y[idx,units]
   if i==0:
    assert np.array_equal(np.sort(idx,axis=0),np.broadcast_to(time,(t,n)))
    assert np.array_equal(s.sum(0),y.sum(0))
    if how=='bloques':assert np.array_equal(y.reshape(22,-1,n).sum(1),s.reshape(22,-1,n).sum(1))
    else:assert np.all(labels[how][:,None]==labels[how][idx])
   yield how,s,np.sum(y*(time==idx))/y.sum()
def shuffle(h,M,q,meta,seed,B):
 rng=np.random.default_rng(seed)
 y,x=pooled(q[2],1)
 Q,s,v=linalg.svd(x,full_matrices=False,lapack_driver='gesvd')
 Q=Q[:,s>s[0]*1.e-9]
 def mat(y):
  w=y-Q@(Q.T@y)
  t=w.sum(axis=1,keepdims=True)
  c=w-t@((t.T@w)/max((t.T@t)[0,0],1.e-12))
  return matrix(c,None)
 np.testing.assert_allclose(mat(y),M[2],atol=1.e-8)
 u,z=addr(M,h)
 r=[];qc=[];data=defaultdict(list);pf=defaultdict(list)
 idx=h['ids'];i=h['x'];j=h['y'];far=h['sels']['lejanos']
 distances=distance_bins(h['dist'],min(20,max(2,len(h['dist'])//20)))
 for key,s,fraction in surrogates(q,rng,B):
  m=mat(s)[idx][:,idx];use=np.isfinite(m).sum(1)>1
  if use.all():
   v=remove_group(centered(m)[i,j],distances)
   x0=u[:,far];actual=z;prediction=normalize_scores(np.vstack([x0[:2],v[far]]))
   n=sum(far)
  else:
   good=far&use[i]&use[j];f=m[use][:,use]
   v=np.zeros_like(m);v[np.ix_(use,use)]=centered(f)
   mask=use[i]&use[j]
   partial=remove_group(v[i[mask],j[mask]],distances[mask])
   x0=u[:,good];actual=normalize_scores(x0);prediction=normalize_scores(np.vstack([x0[:2],partial[far[mask]]]))
   n=sum(good)
  data[key].append(np.r_[actual,prediction,n])
  pf[key].append((fraction,(~use).sum()))
 for name,d in data.items():storage(meta,r,'tiempo_'+name,'base',z,d)
 for name,c in pf.items():
  x=np.array(c);qc.append(dict(**meta,control=name,fraccion_fija=x[:,0].mean(),excluidas=x[:,1].mean(),max_excluidas=x[:,1].max()))
 return r,qc
def run(B=99):
 r=[];a=[];b=[];e=[]
 for meta,g,q,ix in trace_groups():
  y=number(g)[g[0]['accepted']];s=states(y);d=opt_read(g,ix[0])
  M=raw_matrices(q,1)['completa']
  active=(np.isfinite(M).sum(axis=2)>1).all(axis=0)
  h=measures(s['tres']&active,d,y)
  w,u=permute(h,d,M,y,meta,202612210+meta['animal'],B)
  r+=w;a+=u
  v,z=shuffle(h,M,q,meta,57193+meta['animal'],B)
  r+=v;b+=z
  e.append(dict(**meta,excluidas=sum(~active&s['tres']),n=s['tres'].sum()))
  print('Controles',meta['animal']+1,flush=True)
 x,y,t,i=map(pd.DataFrame,(r,a,b,e))
 for v,k in [(x,'pares_nulos'),(y,'permutacion_id'),(t,'permutacion_tiempo'),(i,'pares_validos')]:private(v,k)
 summary0(x,y,t,i)
def summary0(x,y,t,i):
 z=[]
 for (k,c,h),v in x.groupby(['control','soporte','medida']):
  assert np.max(abs(v.retenida-v.nulo-v.cambio))<1.e-10
  z.append(dict(control=k,soporte=c,medida=h,original=v.original.mean(),repeticiones_min=v.repeticiones.min(),
    retenida=v.retenida.mean(),nulo=v.nulo.mean(),cola_hasta05=sum(v.p_ind_mas<=.05),pares=v.pares.sum(),**fit(v.cambio)))
 z=pd.DataFrame(z);z['holm']=holm(z.p_signos);out(z,'pares_controles')
 print(z.query("medida=='r13'")[['control','soporte','original','retenida','nulo','media','li','ls','positivos','p_signos','holm']].round(6).to_string(index=False),flush=True)
 out(y.groupby('control')[['distancia','log_cuenta']].agg(['min','max','mean']).T.reset_index().rename(columns={'level_0':'variable','level_1':'resumen'}),'pares_distorsion')
 out(t.groupby('control')[['fraccion_fija','excluidas','max_excluidas']].agg(['min','max','mean']).T.reset_index().rename(columns={'level_0':'variable','level_1':'resumen'}),'pares_fijas')
 out([dict(ratones=len(i),n=i.n.sum(),excluidas=i.excluidas.sum(),afectados=sum(i.excluidas>0))],'pares_validos')
if __name__=='__main__':run()
