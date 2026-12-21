"""Condition on equal counts to train both maps and score on identical held-out events."""
from c74_giro import *
from scipy import stats
def sample(cnt,n,rng,B):
 assert (cnt.sum(1)>=n).all()
 m=np.zeros((B,)+cnt.shape,dtype=cnt.dtype)
 for j,(row,k)in enumerate(zip(cnt,n,strict=True)):
  if k==row.sum():m[:,j]=row
  else:m[:,j]=rng.multivariate_hypergeometric(row,k,size=B)
 assert np.all(m.sum(axis=2)==n)and np.min(m)>=0 and np.all(m<=cnt)
 return m
def replace(original,a):return ((original[0][0],a,*original[0][2:]),*original[1:])
def subscore(x,a,t,b,B,seed):
 rng=np.random.default_rng(seed)
 n=np.minimum(a[0][1].sum(1),b[0][1].sum(1))
 assert n.min()>0 and x.shape==(len(n),3)
 yy=[]
 for src in (a,b):
  m=sample(src[0][1],n,rng,B)
  y=np.stack([response(replace(src,o),t,turn=False)[0][0]for o in m])
  yy.append(y)
 return (*yy,n)
def rows(meta,tag,idx,w,outv):
 for j,k in enumerate(MET):
  x=np.array([v[j]for v in w])
  outv.append(dict(**meta,par=tag,metrica=k,n=len(idx),promedio=x.mean(),dispersión=x.std(),repeticiones=len(x)))
def run(B=99):
 r=[];n=[];f=[]
 for meta,g,ids in groups():
  q,y,st=trial_set(g);ix=np.flatnonzero(st['tres'])
  v=[aggregate(x,np.ones(len(x['t']),bool),ix,6)for x in q]
  a,b,t=v
  v0=[response(z,t,turn=False)[0][0]for z in [a,b]]
  u,w,counts0=subscore(y[ix],a,t,b,B,701247+meta['animal'])
  for tag,e in [('13',u),('23',w),('23-13',w-u),('23-13_completo',[v0[1]-v0[0]]),('23-13_efecto_recorte',w-u-v0[1]+v0[0])]:
   rows(meta,tag,ix,e,r)
  n.append(dict(**meta,n=len(ix),inicio=y[ix,0].sum(),medio=y[ix,1].sum(),final=y[ix,2].sum(),igualados=counts0.sum()))
  for j,x in enumerate(q,1):
   cut=np.floor((x['t']-5)/30).astype(int)%2
   p,h=[aggregate(x,cut==i,ix,6)for i in [0,1]]
   z,ok=response(p,h,turn=False,unit=True);t2,ok2=response(h,p,turn=False,unit=True)
   assert np.array_equal(ok,ok2)
   rows(meta,str(j)*2,ix[ok],[(z[0,ok]+t2[0,ok]).mean(0)/2.],r)
   f.append((ok,(z[0]+t2[0])/2.))
  sel=np.logical_and.reduce([k[0]for k in f])
  for j,(ok,m)in enumerate(f,1):
   rows(meta,str(j)*2+'_mismas',ix[sel],[m[sel].mean(0)],r)
  for tag,i,j in [('13_mismas',0,2),('23_mismas',1,2),('32_mismas',2,1),('31_mismas',2,0),('12_mismas',0,1),('21_mismas',1,0)]:
   e=response(v[i],v[j],turn=False,unit=True)[0][0]
   rows(meta,tag,ix[sel],[e[sel].mean(0)],r)
  f=[]
  print(meta['animal']+1,flush=True)
 a,t=pd.DataFrame(r),pd.DataFrame(n)
 private(a,'igualar');private(t,'igualar_n');summary2(a,t)
def correct(j,x,y):
 from scipy.special import stdtr
 # HC3 intercept at equal within-day reliability. Post hoc diagnostic only.
 one=np.ones(len(x));A=np.stack([one,x],axis=1)
 beta,_,rank,_=np.linalg.lstsq(A,y,rcond=None);assert rank==2
 P=np.linalg.pinv(A)
 e=y-A@beta;h=np.sum(A*P.T,axis=1)
 d=e/(1-h);H=P*d[None,:]
 se=np.linalg.norm(H,axis=1);w=stats.t.ppf(.975,len(x)-2)
 omit=np.stack([np.linalg.lstsq(A[one*k!=j],y[one*k!=j],rcond=None)[0]for k in j])[:,0]
 return dict(diferencia=np.mean(y),fiabilidad=np.mean(x),correlacion=np.corrcoef(x,y)[0,1],positivo=sum(y>0),ajuste=beta[0],
       ee=se[0],li=beta[0]-w*se[0],ls=beta[0]+w*se[0],p=2*stdtr(len(x)-2,-abs(beta[0]/se[0])),sin_uno_min=omit.min(),sin_uno_max=omit.max())
def summary2(a,t):
 out(present(t.assign(seleccion='tres'),['seleccion'],['n','igualados'],['n','inicio','medio','final','igualados']),'igualar_n')
 z=[];u=[];qc=[]
 for met,v in a.groupby('metrica'):
  w=v.pivot(index=['animal','grupo','cond'],columns='par',values='promedio').reset_index()
  g=w['animal'].to_numpy()
  d0=(w['22_mismas']-w['11_mismas']).to_numpy();d1=(w['23_mismas']-w['13_mismas']).to_numpy()
  for typ,dx in [('ambas_mitades',d1),('igualadas',w['23-13'].to_numpy()),('invertido',(w['32_mismas']-w['31_mismas']).to_numpy())]:
   qc.append(dict(metrica=met,conjunto=typ,**correct(g,d0,dx)))
  for name,k in v.groupby('par'):
   k=k.sort_values('animal')
   z.append(dict(metrica=met,par=name,n=k.n.sum(),media_sd=k.dispersión.mean(),**fit(k.promedio,name.startswith('23-13'))))
  for h in contrast(w,'23-13'):u.append(dict(metrica=met,**h))
 for tag,li,idp in [('igualar_medida',z,'p_signos'),('igualar_grupo',u,'p_intercambio'),('igualar_fiabilidad',qc,'p')]:
  c=pd.DataFrame(li);ix=c[idp].notna();c.loc[ix,'holm']=holm(c.loc[ix,idp]);out(c,tag)
 print(pd.DataFrame(z).query("par=='23-13'")[['metrica','media','li','ls','p_signos','positivos']].round(5).to_string(index=False),flush=True)
 print(pd.DataFrame(qc).query("metrica=='cond_otra'").round(5).to_string(index=False),flush=True)
if __name__=='__main__':run()
