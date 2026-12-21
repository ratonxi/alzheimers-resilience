"""Comparación aplazada. Las particiones se fijaron antes del análisis de disparos. Contraste bilateral por persona."""
from d73_verificar_otra import core,key,meta
from d73_base import *
def split_balanced(strata,reps,seed):
 rng=np.random.default_rng(seed)
 a=np.zeros((reps,len(strata)),np.uint8)
 for k in np.unique(strata):
  use=np.flatnonzero(strata==k)
  r=rng.random((reps,len(use))).argsort(axis=1)
  a[:,use]=(r+rng.integers(0,2,(reps,1)))%2
 return a
def dat(n,i,h,q):
 assert n=='000004'
 l,r,use,match,truth,items,cat=core(q)
 t=q['stim_on_time'];v0=trains(q);v=[np.sort(s)for s in v0]
 # old targets allocated to the same fold as their study image. No old images without a match.
 used=np.isin(items[l],items[use]);testpic=items[use]
 local=pd.Index(items[l]).get_indexer(testpic)
 trcard=cat[l];testcat=cat[use];known=local>=0
 assert np.array_equal(known,truth[use])
 response=q['response_value'][use]
 return dict(datos=n,ses=i,per=h,traincat=trcard,testcat=testcat,onset=t[l],prueba=t[use],old=known,ans=response>=34,
   keep=np.array([not quality(w)['depurar']for w in v0]),lat=q['response_time'][use]-t[use],loc=local,covered=used,
   tr=rate(v,t[l],.2,.8),ref=rate(v,t[l],.2,.6),sp=v,area=areas(q),keys=[key(w)for w in v0],sn=np.ones(len(used),int))
def folds(a,reps=50):
 # Keep shuffled partitions stable within the session in every region and every check.
 c=a['traincat'];z=a['testcat']
 x=a['loc'];known=x>=0
 seed=731187+1000*int(a['ses'])
 p=split_balanced(c*10+a['covered'].astype(int),reps,seed)
 q=np.zeros((reps,len(z)),dtype=np.uint8)
 q[:,known]=p[:,x[known]]
 if (~known).any():q[:,~known]=split_balanced(z[~known],reps,seed+100)
 assert np.array_equal(q[:,known],p[:,x[known]])
 return p,q
def features(a,ind,fold):
 p,q=fold;tr=a['tr'][:,ind]
 c=a['traincat'];z=a['testcat']
 means=[];intcounts=[];sizes=[]
 for category in range(1,6):
  s=p[:,c==category].astype(float)
  # when test is fold 0, training is fold 1
  t=tr[c==category]
  masks=np.stack([s,1.-s],axis=1);w=masks.sum(2,keepdims=True)
  if (w<1).any():return None
  means.append((masks@t)/w)
  xc=np.rint(t*.6).astype('int64')
  assert (np.abs(t*.6-xc)<1.e-7).all()
  intcounts.append(masks.astype('int64')@xc);sizes.append(w.astype('int64'))
 m=np.stack(means,axis=2)
 loc=np.stack(sizes,axis=2);ep=np.stack(intcounts,axis=2)
 multiple=np.lcm.reduce(loc,axis=2,keepdims=True)
 assert loc.min()>0 and int(multiple.max())*int(ep.max())<2**60
 exact=ep*(multiple//loc)
 top=exact==exact.max(axis=2,keepdims=True);sel=top.sum(2,keepdims=True)==1
 pref=(top&sel).astype(float);non=(~top&sel).astype(float)
 rows=np.arange(len(p))[:,None];ch=z[None,:]-1
 q1=pref[rows,q,ch];q2=non[rows,q,ch]
 w=q1.sum(2);u=q2.sum(2)
 support=(w>0)&(u>0)
 # weights indexed by split, trial and unit
 a1=q1/np.maximum(w,1.)[:,:,None];a2=q2/np.maximum(u,1.)[:,:,None]
 x=m-m.mean(2,keepdims=True)
 # L2 norm normalisation inside split, stimulus and test region.
 diff=x[rows,q,ch];diff=diff-diff.mean(2,keepdims=True)
 scale=np.sqrt((diff**2).sum(2,keepdims=True));a3=diff/np.maximum(1.e-10,scale)
 return q,support,a1,a2,a3
def residual(u,v,k,ok):
 # center vectors in partitions, keeping classes with both target types
 nr,nt=k.shape
 def sums(x):
  j=k+np.arange(nr)[:,None]*20
  return np.bincount(j.ravel(),weights=(x*ok).ravel(),minlength=20*nr).reshape(nr,20)
 count=sums(np.ones_like(k));mean=sums(u)/np.maximum(count,1)
 pul=sums(u);selected=(pul>0)&(pul<count)
 supported=np.take_along_axis(selected,k,axis=1)&ok
 xc=(u-np.take_along_axis(mean,k,axis=1))*supported
 den=(xc**2).sum(1)
 num=(xc*v).sum(1)
 value=num/np.maximum(den,1.e-12)
 good=den>1.e-10
 wt=count*selected
 return good,value,den,num,supported,wt,xc
def leverage(f,sv,a,mode,raw=True):
 q,ok,pa,pb,pc=f
 k=a['testcat'][None,:]*2+q
 target=a['old'].astype(float)[None,:]
 if mode=='todas':ok=np.ones_like(ok)
 if mode=='continua':ok=(np.abs(pc).sum(2)>1.e-8)
 if mode=='correcta':ok=ok&(a['old']==a['ans'])[None,:]
 if mode=='con_tiempo':ok=ok&(a['lat']>=.6)[None,:]
 if mode=='eleccion':target=a['ans'].astype(float)[None,:]
 if mode in ['todas','media_preferentes','media_resto','continua']:
  if mode=='todas':y=np.broadcast_to(sv.mean(1)[None,:],k.shape)
  else:y=np.einsum('rji,ji->rj',dict(media_preferentes=pa,media_resto=pb,continua=pc)[mode],sv)
 else:y=np.einsum('rji,ji->rj',pa-pb,sv)
 good,val,den,num,live,cnt,x=residual(target,y,k,ok)
 if mode in ['verdad_ajustada','eleccion_ajustada']:
  ok2,z,d2,n2,_,_,w=residual(a['ans'].astype(float)[None,:],y,k,ok)
  dx=(w*x).sum(1)
  det=den*d2-dx**2
  good=good&ok2&(det>1.e-8)
  val=(d2*num-dx*n2 if mode=='verdad_ajustada'else den*n2-dx*num)/np.maximum(det,1.e-8)
 if not good.any():return
 # equal weight to all valid splits, not to all trials from this person
 v=val[good]
 return dict(b=v.mean(),mediana_particion=np.median(v),particiones=len(v),sd_particion=v.std(),den=den[good].mean(),
   n=live[good].sum(1).mean(),antiguas=(live[good]*a['old']).sum(1).mean(),celdas=(cnt[good]>0).sum(1).mean(),total=len(a['old']))
def calc(a,meta0,keep=None,reps=50):
 fold=folds(a,reps)
 p=a['prueba'];s=a['sp']
 pre=rate(s,p,-.4,0);base=rate(s,p,.2,.6)
 rates=dict(sonda=base,antes=pre,resta=base-pre,corta=rate(s,p,.2,.45),tardia=rate(s,p,.6,1.))
 out=[]
 for region in REG:
  ids0=a['area']==region
  # comparison in each region separately; all trials, not only correct ones
  if not ids0.any():continue
  for group,ind in [('incluidas',ids0),('limpias',ids0&a['keep'])]:
   if not ind.any():continue
   f=features(a,ind,fold)
   if f is None:continue
   for win,x in rates.items():
    if group=='limpias'and win!='sonda':continue
    for mode in ['base']+(['todas','media_preferentes','media_resto','continua','verdad_ajustada','eleccion_ajustada','correcta','eleccion','con_tiempo']if group=='incluidas'and win in ['sonda','antes','resta']else []):
     v=leverage(f,x[:,ind],a,mode)
     if v is None:continue
     out.append(dict(datos=a['datos'],ses=a['ses'],per=a['per'],tiempo=win,modo=mode,grupo=group,region=region,
      unidades=int(ind.sum()),**meta0,**v))
 return out
def table(d):
 rows=[]
 for labels,t in d.groupby(['datos','region','tiempo','modo','grupo']):
  n,r,win,mode,g=labels
  typ={'todos':np.ones(len(t),bool)}
  if g=='incluidas' and mode=='base'and win in ['sonda','antes','resta']:
   typ.update(completa=t.completa.to_numpy(),sin_repetidas=~t.mismo_tren.to_numpy(),estricta=(t.completa&~t.mismo_tren).to_numpy())
  for kind,idx in typ.items():
   q=t[idx]
   if len(q)<2:continue
   assert not q.duplicated(['per','ses']).any()
   a=q.groupby('per').b.mean()
   if len(a)<2:continue
   rows.append(dict(datos=n,region=r,tiempo=win,modo=mode,grupo=g,muestra=kind,**est(a.to_numpy()),sesiones=len(q),unidades=q.unidades.sum(),
    observaciones=q.n.sum(),antiguas=q.antiguas.sum(),celdas=q.celdas.sum(),mediana_particiones=q.particiones.median(),minimo_particiones=q.particiones.min(),promedio_sesiones=q.b.mean()))
 x=pd.DataFrame(rows)
 x['holm']=x.groupby('datos').p.transform(adjust)
 return x
def main():
 j='000004'
 old=meta().set_index('ses')
 out=[]
 for i,h,q in ids(j):
  a=dat(j,i,h,q)
  m=dict(completa=bool(old.loc[i,'aprende']==100),mismo_tren=bool(old.loc[i,'duplicada']))
  out.extend(calc(a,m))
 d=pd.DataFrame(out)
 d.to_parquet(C/'demora04.parquet',index=False)
 x=table(d)
 save(x,'demora04')
 print(x.query('tiempo=="sonda" and (modo=="base" or region=="hippocampus")')[['region','modo','grupo','muestra','personas','sesiones','media','li','ls','mediana','positivas','p','holm','sin_una_min','sin_una_max']].round(5).to_string(index=False))
if __name__=='__main__':main()
