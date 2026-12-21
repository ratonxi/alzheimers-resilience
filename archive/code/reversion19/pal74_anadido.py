"""Added value over positions and word length. No scores learned in a held-out session."""
from pal74_responder import *
from scipy.optimize import minimize
from scipy.special import expit
def logistic(X,y,C=1.):
 # Implements sum log(1+exp(-y score)) + ||beta||^2/(2C). Free intercept.
 assert set(y.tolist())=={0,1}
 n,m=X.shape
 T=np.column_stack([np.ones(n),X])
 def value(z):
  t=T@z
  penalty=z.copy()/C;penalty[0]=0
  return np.logaddexp(0.,(1.-2.*y)*t).sum()+.5*z@penalty,T.T@(expit(t)-y)+penalty
 ans=minimize(value,np.zeros(m+1),jac=True,method='L-BFGS-B',options={'gtol':1.e-9,'ftol':1.e-14,'maxiter':800})
 assert ans.success and abs(ans.jac).max()<2.e-4,(ans.message,np.max(abs(ans.jac)))
 return ans.x
def position(h):
 x=design(Test('x',option='solo_posiciones'),h)
 length=design(Test('x',option='solo_longitud'),h)
 time=np.repeat(np.arange(h['L'])/24,6)
 return np.column_stack([x,length,time])
def splitpairs(h,ok,y,op):
 # index before seeing any electrical response. Labels orient the pairs for evaluation only.
 if op=='interna':
  l=np.arange(h['L'])[:,None]*6
  aa=(l+A).ravel();bb=(l+B).ravel()
  use=ok[aa]&ok[bb]&(y[aa]!=y[bb])
  a,b=aa[use],bb[use]
  return np.where(y[a]>y[b],a,b),np.where(y[a]>y[b],b,a)
 idx=np.flatnonzero(ok&(y==2));jdx=np.flatnonzero(ok&(y==0))
 take=(h['idx'][idx,None]==h['idx'][jdx][None,:])&(h['di'][idx,None]==h['di'][jdx][None,:])&(idx[:,None]%6==jdx[None,:]%6)
 i,j=np.where(take)
 a,b=idx[i],jdx[j]
 assert np.all(a//6!=b//6)
 if op=='cercanas':
  k=abs(a//6-b//6)<=3;return a[k],b[k]
 if op=='longitud':
  k=(abs(h['mw'][a]-h['mw'][b]).max(1)<=1);return a[k],b[k]
 if op=='unicas':
  order=np.lexsort((a,b,abs(a//6-b//6)));selected=[];seen=set()
  for p in order:
   if a[p]in seen or b[p]in seen:continue
   selected.append(p);seen.update((a[p],b[p]))
  return a[selected],b[selected]
 return a,b
def diffvote(x):return .5+.5*np.sign(np.where(abs(x)<1.e-11,0.,x))
def data(h,other,op):
 t=Test('x',band=op if op in ('antes','theta')else'alta',option=op)
 if op=='pasadas':other=[r for r in other if r['n']<h['n']]
 if not other:return
 parts=input0([h]+other,0,t)
 if parts is None:return
 (X,use,y),tr=parts[0],parts[1:]
 M,mask,Y=[np.concatenate(z)for z in zip(*tr)]
 mask=mask&(Y!=1);use=use&(y!=1)
 extra=dict(sesion=h['s'],tipo=op)
 base=unit(M,mask,Y,(2,0))
 if base is None or not use.any():return
 output=[]
 for choice in ['igual','cercanas','longitud','unicas']:
  if op not in ('alta','antes')and choice!='igual':continue
  a,b=splitpairs(h,use,y,choice)
  if not len(a):continue
  W=np.broadcast_to(base,(len(a),len(base)))
  if op=='palabras':
   tw=np.concatenate([f['w']for f in other])
   W=np.full_like(W,np.nan)
   for j,(p,q)in enumerate(zip(a,b)):
    four=np.unique(h['w'][[p,q]])
    z=mask&~np.isin(tw,four).any(1)
    w=unit(M,z,Y,(2,0))
    if w is not None:W[j]=w
  common=np.isfinite(W)&np.isfinite(X[a])&np.isfinite(X[b])
  keep=common.sum(1)>=max(8,.8*X.shape[1])
  def us(x):
   s=np.where(common,x,0.);n=np.linalg.norm(s,axis=1)
   return s/np.where(n>1.e-10,n,1.)[:,None]
  d=((us(X[a])-us(X[b]))*us(W)).sum(1)
  output.append(pd.DataFrame(dict(**extra,control=choice,a=a,b=b,puntos=diffvote(d),margen=d)).loc[keep])
 if op=='palabras':return output
 # No imputation. Compare both models using exactly the same observations.
 tr=mask&np.isfinite(M).all(1);ev=use&np.isfinite(X).all(1)
 a,b=splitpairs(h,ev,y,'interna')
 if not len(a)or min(np.sum(Y[tr]==k)for k in (0,2))<10:return output
 assert (y[a]==2).all()and(y[b]==0).all()
 P=np.concatenate([position(r)for r in other]);Q=position(h);m=np.sqrt(X.shape[1])
 assert P.shape[0]==len(M)
 def predict(A,B,c):
  r=logistic(A[tr],(Y[tr]==2).astype(float),c)
  return (B[a]-B[b])@r[1:]
 for c in ([1.,.1,10.] if op=='alta'else[1.]):
  first=predict(P,Q,c);second=predict(np.column_stack([P,M/m]),np.column_stack([Q,X/m]),c)
  both=[]
  for key,fn in [('puntos',diffvote),('logp',lambda x:-np.logaddexp(0.,-x))]:
   s=fn(second);t=fn(first)
   both.append(pd.DataFrame(dict(**extra,control='logit'+str(c)+'_'+key,a=a,b=b,puntos=s-t,margen=second-first,solo=t,con=s,
    entrenamiento=tr.sum(),canales=M.shape[1],completos=ev.sum(),posibles=use.sum())))
  output.extend(both)
 return output
def run():
 blocks=[]
 for who,indices in groups0().items():
  if len(indices)<2:continue
  ss=[rows0(i)for i in indices];linkage(ss)
  for s in ss:
   rest=[f for f in ss if f['s']!=s['s']]
   for op in ('alta','antes','theta','pasadas','primera','palabras'):
    group=data(s,rest,op)
    if group:blocks.extend(x.assign(persona=who)for x in group if len(x))
 z=pd.concat(blocks,ignore_index=True)
 assert not z.duplicated(['persona','sesion','control','tipo','a','b']).any()
 local_df(z,'anadido')
 return z
def res(z):
 rows=[]
 def add(x,control,tag,primary=False):
  g=x.groupby('persona').agg(puntos=('puntos','mean'),solo=('solo','mean'),con=('con','mean'),n=('a','size'),
    sesiones=('sesion','nunique'),margen=('margen','mean'))
  v=g[g.n>=10]
  ref=.5 if not control.startswith('logit')and tag!='alta_antes'else 0.
  rows.append(dict(control=control,tipo=tag,inicial=len(x),pares=v.n.sum(),sesiones=v.sesiones.sum(),
      sin=v.solo.mean(),con=v.con.mean(),margen=v.margen.mean(),principal=primary,**agg(v.puntos,ref,primary)))
 for (k,v),x in z.groupby(['control','tipo']):add(x,k,v,v=='alta'and k in ('igual','logit1.0_logp','logit1.0_puntos'))
 for k,q in z.groupby('control'):
  if 'antes'not in set(q.tipo):continue
  t=q.loc[q.tipo=='alta'].merge(q[q.tipo=='antes'],on=['persona','sesion','a','b'],validate='one_to_one')
  t['puntos']=t.puntos_x-t.puntos_y;t['solo']=t.puntos_y;t['con']=t.puntos_x;t['margen']=t.margen_x-t.margen_y
  add(t,k,'alta_antes',k=='igual')
 r=pd.DataFrame(rows);t=r[r.principal].copy()
 assert len(t)==4 and t.p_inversion.notna().all()
 t['holm4']=holm(t.p_inversion.to_numpy())
 write(t,'anadido_cuatro');write(r,'anadido_todo')
 print(t[['control','tipo','personas','pares','sin','con','media','li','ls','p_inversion','holm4']].round(5).to_string(index=False))
if __name__=='__main__':res(here('anadido')if '--resumir'in sys.argv else run())
