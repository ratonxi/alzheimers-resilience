from membrana_cultivos import *
LN2=np.log(2)
def expected(t,A,deriv=False):
 # Utilizar log-cocientes elimina las diferencias constantes de eficiencia por proteína.
 k=A.shape[1];p=softmax(t[:k]);q=softmax(t[k:2*k])
 x=A@p;y=A@q
 z=np.log2(x/y)
 if deriv:
  J=(A/x[:,None]-1)*p[None,:]
  W=(A/y[:,None]-1)*q[None,:]
  return z,np.c_[J,-W]/LN2
 return z
def fit(y,A,tm,robusto=False,sep=True):
 k=A.shape[1]
 B=np.column_stack([np.ones(len(A)),tm]) if sep else np.ones((len(A),1))
 v=np.zeros(2*k+B.shape[1])
 v[2*k:]=np.linalg.lstsq(B,y,rcond=None)[0]
 # La penalización solo impide divergencia de los logits en una cara del simplex.
 def obj(t):
  p=softmax(t[:k]);q=softmax(t[k:2*k])
  x=A@p;z=A@q
  u=np.log2(x/z)+B@t[2*k:]-y
  penal=.00005*t[:2*k]@t[:2*k]
  if robusto:
   s=np.sqrt(1+(u/.25)**2)
   val=.25**2*(s-1).sum();e=u/s
  else:val=.5*(u@u);e=u
  g1=(A.T@(e/x)-e.sum())*p/LN2
  g2=-(A.T@(e/z)-e.sum())*q/LN2
  return val+penal,np.r_[np.r_[g1,g2]+.0001*t[:2*k],B.T@e]
 opt=minimize(obj,v,jac=True,method='L-BFGS-B',options=dict(maxiter=210,ftol=1.e-10,gtol=1e-6,maxcor=14))
 if not opt.success or np.linalg.norm(opt.jac)>.002:
  fix=minimize(obj,opt.x,jac=True,method='BFGS',options=dict(maxiter=420,gtol=5.e-6))
  if fix.fun<=opt.fun+1.e-10:opt=fix
 return opt.x,dict(conv=bool(opt.success or np.linalg.norm(opt.jac)<1.e-5),iteraciones=opt.nit,grad=np.linalg.norm(opt.jac),loss=opt.fun)
def predict(t,A,tm):
 v=expected(t,A)
 k=A.shape[1]
 return v+t[2*k]+(t[2*k+1]*tm if len(t)==2*k+2 else 0)
def wrappers(y,C,tm,I,g,robust,sep=True):
 z=[];ops=[]
 for d in y:
  t,info=fit(d[I],C[I],tm[I],robust,sep)
  q=predict(t,C,tm)
  z.append(q);ops.append(info|dict(fondo=t[-1] if sep else 0))
 return np.array(z),pd.DataFrame(ops)
def verify():
 rng=np.random.default_rng(43354)
 out=[]
 for k in range(50):
  A=np.exp(rng.normal(size=(240,5)))
  tm=rng.random(240)>.8
  p=rng.normal(size=12);p[-2:]*=.2
  u=predict(p,A,tm)
  v,x=expected(p,A,True)
  z=rng.normal(size=10)
  assert np.max(abs(x@z-(expected(p[:10]+z*1.e-5,A)-expected(p[:10]-z*1.e-5,A))*5.e4))<1e-7
  fit0,info=fit(u,A,tm,bool(k%2))
  err=np.linalg.norm(predict(fit0,A,tm)-u)/np.sqrt(len(A))
  out.append(err)
 print('Simulación 50 ajustes, mediana y máximo de RMSE',np.median(out),max(out),flush=True)
 assert max(out)<.0015
def arrcor(x,y):
 zx=x-x.mean(axis=1,keepdims=True);zy=y-y.mean(axis=1,keepdims=True)
 return (zx*zy).sum(axis=1)/np.sqrt((zx*zx).sum(axis=1)*(zy*zy).sum(axis=1))
def metrics(y,yhat,mask,tm):
 r=y[:,mask];t=yhat[:,mask]
 a=tm[mask];e=r-r.mean(axis=1,keepdims=True)
 c=np.zeros_like(r)
 for v in [0,1]:c[:,a==v]=r[:,a==v].mean(axis=1,keepdims=True)
 ref=(r-c);chk=np.sum((t-r)**2,axis=1)
 return pd.DataFrame(dict(corr=arrcor(r,t),mejora1=100*(1-np.sqrt(chk/(e**2).sum(axis=1))),mejora2=100*(1-np.sqrt(chk/(ref**2).sum(axis=1))),error=np.sqrt(chk/len(a))))
def estimate():
 cu=cultures()
 p=annot()
 meta=[];out=[];sens=[]
 for src,mx in sources().items():
  z=mx.columns.intersection(cu['todos'].columns).intersection(p.index)
  y=mx[z].values;tm=p.loc[z,'tm'].astype(float).values
  no=(~p.loc[z,'mc']&~p.loc[z,'mit']).values
  h=np.array([hashlib.sha256(g.encode()).digest()[0]%2 for g in z])
  A=cu['todos'][z].values.T
  weights={}
  for k in ['uniprot','mc']:
   w,cv=caps('simple',None,cu['todos'][z],'todos',k)
   if w is None:continue
   assert not w[no].any()
   weights[k]=w
  if not weights:continue
  for modo in ['OLS','robusto','global','c_sina','mitadA','mitadB']:
   a=A
   if modo.startswith('mitad'):a=cu['entrena'+modo[-1]][z].values.T
   ix=no.copy()
   if modo=='c_sina':ix&=~(p.loc[z,'syn_plus']|p.loc[z,'4glia']|p.loc[z,'neuronal']).values
   if min(ix.sum(),tm[ix].sum())<7:continue
   yhat,stats=wrappers(y,a,tm,ix,z,modo=='robusto',modo!='global')
   q0=metrics(y,yhat,ix,tm)
   if modo in ['OLS','robusto','global','c_sina']:
    gt=np.zeros_like(y)
    for j in [0,1]:
     train=ix&(h==j)
     w,details=wrappers(y,a,tm,train,z,modo=='robusto',modo!='global')
     gt[:,ix&~train]=w[:,ix&~train]
    val=metrics(y,gt,ix,tm)
   else:val=None
   x0={k+'_m':v.median() for k,v in q0.items()}
   if val is not None:
    for s,t in val.items():x0['val_'+s]=t.median()
    x0['val_mejor']=(val.mejora2>0).sum()
   meta.append(dict(fuente=src,modelo=modo,n=len(mx),referencias=ix.sum(),trans=tm[ix].sum(),conv=stats.conv.sum(),max_grad=stats.grad.max(),fondo=stats.fondo.mean(),**x0))
   for nm,w in weights.items():
    real=y@w;pred=yhat@w;res=real-pred
    for part,event in [('medido',real),('predicho',pred),('residuo',res)]:
     for rec in summaries(src,event):
      out.append(dict(fuente=src,modelo=modo,ref=nm,parte=part,**rec))
    if len(real)>5:
     cr=np.corrcoef(real,pred)[0,1]
     sens.append(dict(fuente=src,modelo=modo,ref=nm,n=len(real),r=cr,sd_esperada=np.std(pred,ddof=1),sd_observada=np.std(real,ddof=1)))
  print(src,len(z),flush=True)
 a=pd.DataFrame(meta);b=pd.DataFrame(out);c=pd.DataFrame(sens)
 save(a,'mem_prediccion');save(b,'mem_residuo');save(c,'mem_pred_eval')
 print(report(a[a.modelo.eq('OLS')],'fuente n conv max_grad val_corr val_mejora1 val_mejora2 val_mejor fondo',4))
 print(b.query('modelo=="OLS" and ref=="uniprot"').pivot(index=['fuente','contraste'],columns='parte',values='porc').round(3).to_string())
 return a,b,c
if __name__=='__main__':verify();estimate()
