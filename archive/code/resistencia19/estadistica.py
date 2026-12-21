from comun import *
BASE=['edad','mujer','braak','cerad']
AGE=['edad','mujer']
Q=['rin','ph','pmi']
CO=['late','lewy','microinfartos']
def bh(p):
 p=np.array(p,float);ok=np.isfinite(p);a=p.copy()
 if ok.any():a[ok]=stats.false_discovery_control(p[ok],method='bh')
 return a
def design(c):
 x=np.asarray(c,dtype=float);return np.c_[np.ones(len(x)),x]
def proj(c):
 c=design(c)
 return np.eye(len(c))-c@np.linalg.pinv(c),len(c)-np.linalg.matrix_rank(c)
def unorm(z,ax=0):
 return z/np.maximum(np.linalg.norm(z,axis=ax,keepdims=True),1e-14)
def pr(a,b,c,full=False):
 a,b,c=np.array(a,float),np.array(b,float),np.array(c,float)
 v=np.isfinite(np.c_[a,b,c]).all(axis=1)
 if v.sum()<=c.shape[1]+3:return np.repeat(np.nan,6) if full else np.nan
 h,df=proj(c[v]);xx=h@a[v];yy=h@b[v]
 if np.std(xx)<1e-9 or np.std(yy)<1e-9:return np.repeat(np.nan,6) if full else np.nan
 r=np.clip(unorm(xx)@unorm(yy),-.99999999,.99999999)
 if not full:return r
 p=stats.t.sf(abs(r)*np.sqrt((df-1)/(1-r*r)),df-1)*2
 lo,hi=np.tanh(np.arctanh(r)+np.array([-1,1])*1.96/np.sqrt(df-2))
 return int(v.sum()),r,p,lo,hi,xx@yy/(xx@xx)
def family(x,y,c,perm=19999,seed=2167):
 # Matriz y con una columna por desenlace. Permutación común de residuos de x bajo el modelo reducido.
 ix=np.isfinite(np.column_stack([x,y,c])).all(axis=1)
 a=np.array(x,float)[ix];b=np.array(y,float)[ix];z=np.array(c,float)[ix]
 h,df=proj(z)
 assert df>3,df
 u=h@a;v=h@b
 r=np.clip(unorm(u)@unorm(v),-.999999999,.999999999)
 p=stats.t.sf(abs(r)*np.sqrt((df-1)/(1-r*r)),df-1)*2
 lo,hi=np.tanh(np.arctanh(r)[None,:]+np.array([[-1],[1]])*1.96/np.sqrt(df-2))
 beta=(u@v)/(u@u)
 rng=np.random.default_rng(seed)
 def sample():
  for j in range(0,perm,1500):
   xp=rng.permuted(np.broadcast_to(u,(min(perm-j,1500),len(a))),axis=1)
   yield np.abs(unorm(xp@h,1)@unorm(v))
 rr=np.concatenate(list(sample()))
 pp=(1+(rr>=abs(r)-1.e-10).sum(0))/(1+perm)
 ma=(1+(rr.max(1)[:,None]>=abs(r)-1.e-10).sum(0))/(1+perm)
 loo=[]
 for i in range(len(a)):
  j=np.arange(len(a))!=i
  h1,_=proj(z[j]);loo.append(unorm(h1@a[j])@unorm(h1@b[j]))
 loo=np.array(loo)
 out=pd.DataFrame({'tipo':y.columns,'n':len(a),'r':r,'inf':lo,'sup':hi,'b':beta,'p':p,'p_perm':pp,'q':bh(pp),'p_max':ma,'min_sin':loo.min(0),'max_sin':loo.max(0)})
 return out
def boots(a,b,c,n=3999,seed=373):
 a=np.array(a,float);b=np.array(b,float);c=design(c);gen=np.random.default_rng(seed)
 ix=gen.integers(len(a),size=(n,len(a)))
 mat=c[ix];y=np.stack([a[ix],b[ix]],axis=-1)
 res=y-mat@(np.linalg.pinv(mat)@y)
 r=(unorm(res[:,:,0],1)*unorm(res[:,:,1],1)).sum(1)
 return np.quantile(r,[.025,.975])
def odds2(t,cols,N):
 return np.log((t[cols]+.5).div(t[cols].rsub(t[N],axis=0)+.5))
def info(tb,x='tau_MTG',cov=AGE):
 return family(P.loc[tb.index,x].rank(pct=True),tb,P.loc[tb.index,cov])
