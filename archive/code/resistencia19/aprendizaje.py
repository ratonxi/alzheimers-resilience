from estadistica import *
from programas import *
from scipy.special import softmax,logsumexp
from scipy.optimize import minimize
NC=len(CLASSES)
def encode(series):return pd.Categorical(series,categories=CLASSES).codes.astype(np.int32)
def nmat(y,p,n=NC):
 good=(y>=0)&(p>=0);return np.bincount(y[good]*n+p[good],minlength=n*n).reshape(n,n)
def sample(y,ii,gen,cap=6000):
 r=[]
 for j in range(NC):
  i=ii[y[ii]==j]
  if len(i):r.append(gen.choice(i,min(cap,len(i)),replace=False))
 s=np.concatenate(r);gen.shuffle(s)
 return s
class NN:
 def __init__(self,n_in,seed,h=96):
  self.rng=np.random.default_rng(seed)
  def weight(i,j):return self.rng.normal(0,np.sqrt(2/i),(i,j)).astype(np.float32)
  self.theta=[weight(n_in,h),np.zeros(h,np.float32),weight(h,NC),np.zeros(NC,np.float32)]
 def logits(self,x):
  W,b,U,d=self.theta
  return np.maximum(x@W+b,0)@U+d
 def train(self,x,y,epochs=11,bs=768,learning=.002):
  W,b,U,d=self.theta
  mt=[np.zeros_like(t) for t in self.theta];vt=[t.copy() for t in mt]
  step=0
  for ep in range(epochs):
   rate=learning*(1 if ep<.72*epochs else .35)
   order=self.rng.permutation(len(y))
   for j in range(0,len(order),bs):
    step+=1;idx=order[j:j+bs];q=x[idx];a=np.maximum(q@W+b,0)
    mask=(self.rng.random(a.shape,dtype=np.float32)>.12)/np.float32(.88);a*=mask
    deriv=softmax(a@U+d,axis=1).astype(np.float32)
    deriv[np.arange(len(idx)),y[idx]]-=1;deriv/=len(idx)
    hh=(deriv@U.T)*mask*(a>0)
    grads=[q.T@hh,hh.sum(axis=0),a.T@deriv,deriv.sum(axis=0)]
    cor=rate*np.sqrt(1-.999**step)/(1-.9**step)
    for k,g in enumerate(grads):
     mt[k]*=.9;mt[k]+=.1*g
     vt[k]*=.999;vt[k]+=.001*g*g
     self.theta[k]-=cor*mt[k]/(np.sqrt(vt[k])+1.e-7)
  return self
def calibrate(z,y):
 z=z.astype(np.float64);labels=np.bincount(y,minlength=NC)
 def loss(theta):
  v=theta[0]*z+theta[1:]
  p=softmax(v,axis=1)
  error=-np.log(p[np.arange(len(y)),y]+1e-100).sum()+2*(theta[1:]**2).sum()
  grad1=(p*z).sum()-z[np.arange(len(y)),y].sum()
  grad2=p.sum(axis=0)-labels+4*theta[1:]
  return error,np.r_[grad1,grad2]
 fit=minimize(loss,np.r_[1.,np.zeros(NC)],method='L-BFGS-B',bounds=[(.05,5.)]+[(-12.,12.)]*NC,jac=True,options={'maxiter':125,'ftol':1.e-8})
 return fit.x.astype(np.float32)
def apply(z,cal):return softmax(z*cal[0]+cal[1:],axis=1)
def selective(p,y,goal=.90):
 pred=np.argmax(p,axis=1);score=p.max(axis=1)
 threshold=np.full(NC,1.1);support=np.zeros(NC,int);ppv=np.full(NC,np.nan)
 for k in range(NC):
  idx=pred==k
  # exijo al menos 50 llamadas y un mínimo de 0,60. Con pocos casos se abstiene.
  for cut in [.6,.65,.7,.75,.8,.85,.9,.925,.95,.975,.99,.995,.999]:
   sel=idx&(score>=cut)
   if sel.sum()<50:break
   now=np.mean(y[sel]==k)
   if now>=goal:threshold[k]=cut;support[k]=sel.sum();ppv[k]=now;break
 return threshold,support,ppv
def metrics(y,p,keep=None):
 pred=p.argmax(1);score=p.max(1);ok=y>=0
 y,pred,score=y[ok],pred[ok],score[ok]
 if keep is None:keep=np.ones(len(y),bool)
 else:keep=keep[ok]
 cm=nmat(y[keep],pred[keep]);tp=cm.diagonal()
 truth=np.bincount(y,minlength=NC);call=cm.sum(axis=0)
 def ratio(a,b):return np.divide(a,b,out=np.full(NC,np.nan),where=b>0)
 res=pd.DataFrame({'tipo':CLASSES,'ref':truth,'asignados':call,'aciertos':tp,'sens':ratio(tp,truth),'vpp':ratio(tp,call),'fpr':ratio(call-tp,len(y)-truth),'f1':ratio(2*tp,truth+call),'cobertura':ratio(cm.sum(axis=1),truth)})
 ece=0
 for cut in np.arange(10)/10:
  mask=(score>=cut)&(score<cut+.1 if cut<.9 else score<=1.00001)
  if mask.any():ece+=mask.mean()*abs(np.mean(pred[mask]==y[mask])-score[mask].mean())
 a=p[ok][np.arange(len(y)),y]
 stats0=(len(y),keep.mean(),np.mean(y[keep]==pred[keep]) if keep.any() else np.nan,np.nanmean(res.f1),-np.mean(np.log(np.maximum(a,1.e-12))),ece)
 return res,stats0,cm
def evaluate(name,y,probs,splits,accepted):
 r=[];s=[];c=[]
 for method,idx in splits.items():
  for subset in ['todos','selectivo']:
   v,z,cm=metrics(y[idx],probs[idx],None if subset=='todos' else accepted[idx])
   v['metodo']=method;v['uso']=subset;r.append(v)
   s.append((method,subset,*z))
   f=pd.DataFrame(cm,index=CLASSES,columns=CLASSES)
   f.index.name='real';f=f.reset_index();f.insert(0,'metodo',method);f.insert(0,'uso',subset);c.append(f)
 save(pd.concat(r),name+'_clases')
 save(pd.DataFrame(s,columns=['metodo','uso','n','cobertura','exactitud','macro_f1','logloss_todos','ece_todos']),name+'_rendimiento')
 save(pd.concat(c),name+'_confusion')
 print(name,[(a,b,k,round(v,3),round(u,3),round(g,3)) for a,b,k,v,u,g,*_ in s][:5],flush=True)
