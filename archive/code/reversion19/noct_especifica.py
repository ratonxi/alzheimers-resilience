from noct_marco import *
from scipy import stats
def testset(k,y0=None,group=None,mod='base',common=None):
 d,z,info=data(k)
 if group=='alta':d=d[d.alta==1]
 if group=='baja':d=d[d.alta==0]
 a=info['opciones']['principal'][:]
 if group:a.remove('alta')
 y0=y0 or info['y']
 if mod=='dentro':a=['dx']+BASE_SY
 if mod=='conM':a+=[M,BG]
 v,Z,f=cleanfit(d,a,key=y0,lot=True)
 y=v[y0].to_numpy(float)
 sel=sorted(info['mt']) if common is None else list(common)
 x=z.loc[v.index,sel].to_numpy(float)
 assert np.isfinite(x).all()
 return v,y,x,Z,sel
def geom(y,x,Z):
 n=len(y);H=np.eye(n)-Z@np.linalg.pinv(Z)
 T=np.c_[Z,y-y.mean()];A=np.linalg.pinv(T);w=A[-1]
 assert np.linalg.matrix_rank(T)==T.shape[1]
 xx=H@x;rr=H@y;u=rr/np.linalg.norm(rr)
 b=w@x
 dd=xx-rr[:,None]*b
 H1=(A.T*T).sum(1)
 assert np.max(H1)<.995
 Hc=dd*(w/(1-H1))[:,None]
 return H,xx,u,Hc,b
def dist(v):
 t=v.T@v
 d=t.diagonal()[:,None]+t.diagonal()[None,:]-2*t
 return np.sqrt(np.maximum(0,d))
def results(y,x,Z,sym,k,target='cog',mode='base',group='todas',perms=0,units=None):
 n,m=x.shape
 H,Q,u,V,b=geom(y,x,Z)
 i,j=np.triu_indices(m,k=1)
 nu=sym.index(N);de=sym.index(M)
 assert nu!=de
 dis=dist(Q);sig=dist(V)
 s=u@Q
 r=np.divide(s[:,None]-s[None,:],dis,out=np.zeros((m,m)),where=dis>1.e-10)
 tt=np.divide(b[:,None]-b[None,:],sig,out=np.zeros((m,m)),where=sig>1.e-10)
 gl=n-Z.shape[1]-1
 # Ranges with the same denominator, or the same numerator.
 def ev(a,t,label):
  y0=a[nu,de]
  assert y0>0 or k not in ['banner','rosmap','P2'] or mode=='dentro'
  rr=abs(a[i,j]);zz=abs(y0)
  first=rr.argmax()
  t1=i[first];t2=j[first]
  if a[t1,t2]<0:t1,t2=t2,t1
  ras=dict(serie=k,objetivo=target,modo=mode,estrato=group,n=n,m=m,pares=len(i),valor=y0,metrica=label,puesto=int(1+np.sum(rr>zz+1.e-12)),
    ge=int((rr>=zz-1.e-12).sum()),punto=zz,puesto_N=int(1+(abs(a[:,de])>zz+1.e-12).sum()),puesto_M=int(1+(abs(a[nu,:])>zz+1.e-12).sum()),
    maximo=a[t1,t2],num_max=sym[t1],den_max=sym[t2],superan=100*(rr>=zz-1.e-12).mean())
  return ras
 rows=[ev(r,0,'r'),ev(tt,1,'t_HC3')]
 meta=rows[0]
 if perms>0:
  pm=maxima(H,Q,u,dis,nu,de,units,perms,abs(meta['valor']),seed=41279)
  meta.update(pm)
 other=run_matrix((x[:,nu]-x[:,de])[:,None],y,Z).iloc[0]
 assert np.isclose(r[nu,de],other.r)
 assert np.isclose(tt[nu,de],other.b/other.se)
 # Explicit one-by-one checks.
 val=np.random.default_rng(42).choice(len(i),40,replace=False)
 direct=run_matrix(x[:,i[val]]-x[:,j[val]],y,Z)
 assert np.allclose(direct.r,r[i[val],j[val]]) and np.allclose(direct.b/direct.se,tt[i[val],j[val]])
 also=[]
 for position,num,den in [('numerador',slice(None),de),('denominador',nu,slice(None))]:
  for w,g in enumerate(sym):
   if (position=='numerador' and w==de) or (position=='denominador' and w==nu):continue
   also.append(dict(serie=k,objetivo=target,modo=mode,estrato=group,posicion=position,gen=g,
       r=r[num,den][w],t=tt[num,den][w],media=x[:,w].mean(),sd=x[:,w].std(ddof=1),
       sd_res=np.linalg.norm(Q[:,w])/np.sqrt(n-1)))
 return rows,also,r,tt
def maxima(H,Q,u,L,nu,de,group,B,obs,seed):
 rng=np.random.default_rng(seed)
 units=list(group.values())
 assert np.array_equal(np.sort(np.concatenate(units)),np.arange(len(u)))
 ix,jx=np.triu_indices(L.shape[0],k=1)
 sc=L[ix,jx]
 assert sc.min()>1.e-8
 ref=1./sc
 counts=np.zeros(4,dtype=np.int64)
 maxes=[]
 for start in range(0,B,64):
  n=min(B-start,64)
  a=np.tile(u,(n,1))
  for block in units:a[:,block]=rng.permuted(a[:,block],axis=1)
  a=a@H;a/=np.linalg.norm(a,axis=1)[:,None]
  r=a@Q
  vals=[abs(r[:,nu]-r[:,de])/L[nu,de]]
  for g in [de,nu]:
   diff=abs(r-r[:,g,None])/np.where(L[g,:]>0,L[g,:],np.inf)
   vals.append(diff.max(1))
  R=np.zeros(n)
  for t in range(0,len(ix),6000):
   jump=slice(t,t+6000)
   s=np.abs(r[:,ix[jump]]-r[:,jx[jump]])*ref[None,jump]
   R=np.maximum(R,s.max(1))
  maxes.extend(R)
  vals.append(R)
  counts+=(np.stack(vals)>=obs-1.e-10).sum(1)
 assert len(maxes)==B
 return dict(B=B,p_actual=(counts[0]+1)/(B+1),p_max_n=(counts[1]+1)/(B+1),p_max_m=(counts[2]+1)/(B+1),
     p_max=(counts[3]+1)/(B+1),p95=np.quantile(maxes,.95),p50=np.quantile(maxes,.5))

def run():
 rows=[];also=[];matched=[]
 g=[('P2','cog',None,'base',9999),('P2','libre',None,'base',4999),('P2','cog',None,'dentro',4999)]
 for k in SETS[1:]:g.append((k,'libre',None,'base',4999 if k!='BA37-BA6' else 1999))
 for group in ['alta','baja']:
  for y in ['cog','libre']:g.append(('P2',y,group,'base',1999))
 for k,y0,group,mod,nb in g:
  v,y,x,Z,sym=testset(k,y0,group,mod)
  by=['lote','alta'] if k=='P2' else 'lote'
  if mod=='dentro':by=['lote','dx']
  rs,w,_,_=results(y,x,Z,sym,k,y0,mod,group or 'todas',nb,v.groupby(by).indices)
  a=pd.DataFrame(w)
  for pos,u in a.groupby('posicion'):
   ref=N if pos=='numerador' else M
   t=u[['media','sd','sd_res']]
   t=(t-t.mean())/t.std()
   dt=np.linalg.norm(t-t.loc[u.gen.eq(ref)].iloc[0],axis=1)
   z=u.assign(dist=dt).sort_values('dist')
   assert z.iloc[0].gen==ref
   for n in [25,100,250]:
    matched.append(dict(serie=k,objetivo=y0,modo=mod,estrato=group or 'todas',posicion=pos,alternativas=n,
     mejor_r=int((abs(z.r.iloc[1:n+1])>=abs(z.r.iloc[0])).sum()),mejor_t=int((abs(z.t.iloc[1:n+1])>=abs(z.t.iloc[0])).sum())))
  rows.extend(rs);also.extend(w)
  print(k,y0,group,mod,'pmax',rs[0]['p_max'],'r',rs[0]['valor'],'puesto',rs[0]['puesto'],rs[0]['pares'],flush=True)
 save(rows,'noct_max');save(also,'noct_comparables');save(matched,'noct_similares')
if __name__=='__main__':run()
