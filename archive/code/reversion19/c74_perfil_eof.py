"""Cross-day coactivity at candidate positions. All label controls share exactly the same anchors."""
from c74_residual import *
from c74_evaluar import hit,fit,trainset
from c74_pruebas import holm
from c74_otras_matrices import behavior_grid,project,normalization
def normalized(u):
 a,ok=normalization(u-u.mean(0))
 return a,ok
def signals(x,w,mode):
 if mode=='suma':a=x['C'].astype(float)+x['residual']
 elif mode=='residual':a=x['residual'].astype(float)
 else:a=x['C'].astype(float)
 a=a.reshape(570,4,-1).mean(1)
 b,_=normalized(project(a,w['x']))
 mean=b[:,x['accepted']].mean(1,keepdims=True)
 u,ok=normalized(project(b,mean))
 if mode!='vecinas':return u,ok
 # Per-target regression against close accepted signals, without using the target itself.
 f=u.copy()
 ids=np.flatnonzero(x['accepted'])
 d=cdist(x['xy'],x['xy'][ids])
 d[ids,np.arange(len(ids))]=np.inf
 for j,row in enumerate(d):
  choice=np.argsort(row)[:5]
  ix=ids[choice[row[choice]<=20]]
  if len(ix):f[:,j]=project(u[:,j],u[:,ix])
 return normalized(f)
def matrix(U,x,anchor,targets,subtract):
 v,ok=U
 t=np.unique(targets)
 mat=v[:,t].T@v[:,anchor]
 ag=cdist(x['xy'][anchor],x['xy'][anchor])
 radius=np.median(ag[np.triu_indices(len(anchor),1)])
 near=cdist(x['xy'][t],x['xy'][anchor])<radius
 mask=~near&(x['over'][t][:,anchor]==0)&ok[t,None]&ok[None,anchor]
 if subtract:
  ids=np.flatnonzero(x['accepted']&ok)
  h=v[:,ids].sum(1)@v[:,anchor]
  mat-=(h-ok[anchor])/np.maximum(1,len(ids)-ok[anchor].astype(int))
 row=np.searchsorted(t,targets)
 return mat[row],mask[row]
def corr(a,b,mask):
 n=mask.sum(-1)
 avg=lambda u:(u*mask).sum(-1)/np.maximum(1,n)
 x=avg(a);y=avg(b)
 va=avg(a*a)-x*x;vb=avg(b*b)-y*y
 possible=(n>=8)&(va>1.e-14)&(vb>1.e-14)
 v=(avg(a*b)-x*y)/np.sqrt(np.maximum(va*vb,1.e-28))
 assert np.all(abs(v[possible])<1.00001)
 return np.where(possible,v,np.nan)
def mean0(v,axis=None):
 count=np.isfinite(v).sum(axis=axis)
 m=np.nansum(v,axis=axis)/np.maximum(count,1)
 return np.where(count>0,m,np.nan)if axis is not None else (m if count else np.nan)
def metrics(x,m,kind,seed):
 a,b,c=x;p,q,r=m
 near=(p&q&r);u=(a+c)*.5
 n=len(a)
 v=corr(u,b,near);v1=corr(a,c,near);v2=corr(a,b,near);v3=corr(b,c,near)
 same=np.full(n,np.nan);other=same.copy();num=np.zeros(n);pairs=np.zeros(n)
 rng=np.random.default_rng(seed)
 if n>=2:
  if kind=='referencia'and n>25:
   z=np.arange(n);j=np.stack([rng.choice(np.delete(z,i),24,replace=False)for i in z])
  else:j=np.nonzero(~np.eye(n,dtype=bool))[1].reshape(n,n-1)
  for start in range(0,n,32):
   i=slice(start,start+32)
   h=near[i,None,:]&q[j[i]]
   d0=corr(u[i,None,:],b[i,None,:],h)
   d1=corr(u[i,None,:],b[j[i]],h)
   ok=np.isfinite(d0+d1)
   same[i]=mean0(np.where(ok,d0,np.nan),axis=1)
   other[i]=mean0(np.where(ok,d1,np.nan),axis=1)
   num[i]=ok.sum(1)
   pairs[i]=mean0(np.where(ok,h.sum(2),np.nan),axis=1)
 return dict(n=n,util=sum(np.isfinite(v)),contra=sum(np.isfinite(same)),anclas=a.shape[1],comunes=near.sum(),
       estimaciones=num.sum(),pares_medios=mean0(pairs),propia=mean0(v),comparable=mean0(same),alterna=mean0(other),ventaja=mean0(same-other),
       extremos=mean0(v1),primera=mean0(v2),segunda=mean0(v3))
def run():
 v=private_read('enlace_geo')
 s=[]
 for meta,g,ids in groups('EOF'):
  w=[behavior_grid(z,5,575)for z in g]
  all0=[readall(i)for i in ids]
  j=meta['animal'];usage='calibrar'if j in trainset()else'probar'
  for mode in ['C','suma','residual','vecinas','por_ancla']:
   U=[signals(x,y,mode)for x,y in zip(all0,w,strict=True)]
   for step in (0,1):
    tp=str(123+111*step)
    t=v[(v.animal==j)&(v.terna==tp)&v.con_eventos].copy()
    anchor=t[t.conocida&(t.nmedio>0)]
    candidate=t[t.pasa&~t.conocida&(t.estado=='rechazada')]
    known=t[t.pasa&t.conocida&t.coincide&(t.nmedio>0)]
    tr=pd.concat([candidate,known],ignore_index=True)
    assert not tr.j.duplicated().any()
    keys=['extremo0','j','extremo1']
    nums=tr[keys].to_numpy(dtype=int)
    K=anchor[['extremo0','medio','extremo1']].to_numpy(dtype=int)
    x=[];m=[]
    for h in range(3):
     a,b=matrix(U[step+h],all0[step+h],K[:,h],nums[:,h],mode=='por_ancla')
     x.append(a);m.append(b)
    for r,p in [('principal',(3,.85,0)),('estricto',(2,.90,.10))]:
     for kind in ('candidata','referencia'):
      u=hit(tr,p)&(tr.conocida.to_numpy()==(kind=='referencia'))
      if not np.any(u):continue
      z=metrics([a[u]for a in x],[b[u]for b in m],kind,743858+j*10+step)
      s.append(dict(animal=j,uso=usage,terna=tp,modo=mode,regla=r,clase=kind,**z))
  print('Perfiles',j+1,flush=True)
 a=pd.DataFrame(s);private(a,'perfiles_eof')
 aggregate(a)

def aggregate(a):
 r=[]
 for u in ['ambos','probar','calibrar']:
  sub=a if u=='ambos'else a[a.uso==u]
  for tp in ['ambas','123','234']:
   t=sub if tp=='ambas'else sub[sub.terna==tp]
   for (mode,rule,c),q in t.groupby(['modo','regla','clase'],sort=False):
    for k in ['propia','comparable','alterna','ventaja','extremos','primera','segunda']:
     info=dict(uso=u,terna=tp,modo=mode,regla=rule,clase=c,medida=k,n=q.n.sum(),util=q.util.sum(),contra=q.contra.sum(),
          sesiones=len(q),comparaciones=q.estimaciones.sum(),anclas_min=q.anclas.min(),pares_medios=q.pares_medios.mean())
     h=q.groupby('animal')[k].mean()
     r.append(dict(**info,**fit(h,tp=='ambas')))
 x=pd.DataFrame(r)
 main=x.query("uso=='probar'and terna=='ambas'and modo=='C'and regla=='principal'and clase=='candidata'and medida in ('propia','ventaja')")
 assert len(main)==2
 x.loc[main.index,'holm2']=holm(main.p_signos)
 out(x,'eof_perfiles')
 k=x.query("uso in ('probar','ambos')and terna=='ambas'and regla=='principal'and modo=='C'and medida in ('propia','alterna','ventaja','extremos')")[['uso','clase','medida','n','util','contra','n_animales','media','li','ls','positivos','p_signos','holm2']]
 print(k.round(5).to_string(index=False),flush=True)
if __name__=='__main__':run()
