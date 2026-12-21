from r6_pan import *
from itertools import combinations
from math import comb,factorial
from time import time
import json
PERM=99999
PFX=OUT/'permutaciones';PFX.mkdir(exist_ok=True)
def exhaustive(x):
 n=len(x);lev,counts=np.unique(x,return_counts=True)
 j=np.argsort(counts)
 vals=lev[j];nums=counts[j];size=factorial(n)
 for c in nums:size//=factorial(c)
 if size>200000:return None
 B=np.full((size,n),vals[-1],float)
 if len(lev)==2:
  j=np.asarray(list(combinations(range(n),nums[0])),int)
  B[np.arange(size)[:,None],j]=vals[0]
 else:
  assert len(lev)==3
  ind=0
  for s in combinations(range(n),nums[0]):
   choose=np.asarray(list(combinations(sorted(set(range(n))-set(s)),nums[1])),int)
   B[ind:ind+len(choose),s]=vals[0]
   B[np.arange(ind,ind+len(choose))[:,None],choose]=vals[1]
   ind+=len(choose)
  assert ind==size
 assert (np.max(abs(B-x),axis=1)<1.e-9).sum()==1
 return B
def proj(x,H):
 y=x@H.T;z=np.linalg.norm(y,axis=1)
 assert z.min()>1e-10
 return y/z[:,None]
def draws(q,h,kind,rng):
 x,H,df,u,v=q
 z=exhaustive(x) if h!=A46 and kind=='etiqueta' else None
 if z is not None:
  f=proj(z,H)
  return f[rng.integers(len(f),size=PERM)],f
 a=x if kind=='etiqueta' else u
 arr=rng.permuted(np.broadcast_to(a,(PERM,len(x))),axis=1)
 return proj(arr,H),None
def exact_p(D,M,r):
 k=np.zeros(len(r),int);neg=k.copy();pos=k.copy()
 for j in range(0,len(D),256):
  b=D[j:j+256]@M
  k+=(np.abs(b)>=abs(r)-1.e-10).sum(0)
  neg+=(b<=r+1.e-10).sum(0);pos+=(b>=r-1.e-10).sum(0)
 assert min(k)>=1
 return k/len(D),neg/len(D),pos/len(D)
def one(cls,kind):
 tic=time();key=cls+'_'+kind
 if (PFX/(key+'_lista.parquet')).exists():return
 rng=np.random.default_rng(20261220+list(LEX).index(cls)*917+(0 if kind=='etiqueta' else 11))
 ns=['cuatro','cinco'];hs=SERIES[1:]+[A46]
 full=wide(hs,cls);z=meta(full,hs[:-1])
 valid=z.index[z.varia&z.mediana.ge(3)&z.frac.ge(.6)]
 x=meta(full,hs)
 assert set(x.index[x.varia&x.mediana.ge(3)&x.frac.ge(.6)])<=set(valid)
 sel=x.reindex(valid);extra=sel.varia.eq(True)&sel.mediana.ge(3)&sel.frac.ge(.6)
 keep=extra.to_numpy()
 n=np.array([full[h][0].n.iloc[0]for h in hs]);df=np.array([full[h][1][2]for h in hs])
 w=np.sqrt(n*(df+1))
 u=[];v=[];counts=[];outs=[];corr=[];ps=[];neg=[];pos=[]
 for i,h in enumerate(hs):
  t,q=full[h]
  g=valid if h!=A46 else valid[keep]
  j=t.index.get_indexer(g);assert j.min()>=0 and t.varia.iloc[j].all()
  mat=q[4][:,j].copy(order='C')
  rr=t.r.to_numpy()[j]
  a,e=draws(q,h,kind,rng)
  assert np.allclose(q[3]@mat,rr)
  u.append(a);v.append(mat)
  vec=np.zeros(len(valid));vec[keep if h==A46 else np.arange(len(valid))]=rr
  corr.append(vec)
  if e is not None:
   p,pneg,ppos=exact_p(e,mat,rr);m=len(e)
  else:p=pneg=ppos=None;m=PERM
  counts.append(np.zeros((3,len(g)),int) if e is None else None)
  ps.append((p,pneg,ppos,m))
  print(key,h,len(g),m,round(time()-tic,1),flush=True)
 a=np.array(corr)
 sc=np.stack([w[:-1]@a[:-1],w@a])
 nrm=np.sqrt([n[:-1].sum(),n.sum()])
 rel=[np.ones(len(valid),bool),keep]
 exceed=np.zeros_like(sc,dtype=np.int64)
 maxT=np.empty((2,PERM))
 for start in range(0,PERM,192):
  end=min(PERM,start+192)
  z=np.zeros((end-start,len(valid)))
  for j,h in enumerate(hs):
   b=u[j][start:end]@v[j]
   last=j==4
   if counts[j] is not None:
    r=a[j,keep] if last else a[j]
    counts[j][0]+=(np.abs(b)>=abs(r)-1e-10).sum(0)
    counts[j][1]+=(b<=r+1e-10).sum(0)
    counts[j][2]+=(b>=r-1e-10).sum(0)
   if last:z[:,keep]+=b*w[j]
   else:z+=b*w[j]
   if j>=3:
    o=j-3
    c=np.abs(z[:,keep] if last else z)
    exceed[o,rel[o]]+=(c>=abs(sc[o,rel[o]])-1e-9).sum(0)
    maxT[o,start:end]=c.max(1)
 for j,h in enumerate(hs):
  m=ps[j][-1];ex=counts[j] is None
  p,le,gt=ps[j][:3] if ex else (counts[j]+1)/(m+1)
  g=valid if j<4 else valid[keep];r=a[j] if j<4 else a[j,keep]
  assert np.all(p>0)&np.all(le>0)&np.all(gt>0)
  outs.append(pd.DataFrame(dict(clase=cls,metodo=kind,serie=h,gen=g,n=n[j],gl=df[j],r=r,p=p,p_izq=le,p_der=gt,exacta=ex,B=m)))
  for q,k in [(ps,p),(neg,le),(pos,gt)]:
   y=np.ones(len(valid));y[rel[int(j==4)]]=k
   if q is ps:q[j]=y
   else:q.append(y)
 f=pd.concat(outs,ignore_index=True);out=[]
 for j,l in enumerate(ns):
  val=rel[j];ns0=n[:4+j]
  r=a[:4+j,val];p=np.stack(ps)[:4+j,val]
  z=-np.sign(r)*ndtri(np.minimum(.5,p/2))
  c=combine(z,r,ns0)
  c['score']=sc[j,val]/nrm[j]
  c['p_perm']=(exceed[j,val]+1)/(PERM+1)
  c['p_max']=(1+PERM-np.searchsorted(np.sort(maxT[j]),abs(sc[j,val])-1e-9))/(PERM+1)
  c['p_familias']=np.minimum(1.,5.*c.p_max)
  c['gen']=valid[val];c['metodo']=kind;c['grupo']=l;c['clase']=cls;c['m']=val.sum()
  for k in [2,3,4,5]:
   if k>len(ns0):continue
   b=[np.sort(np.stack(f)[:4+j,val],axis=0)[k-1] for f in [neg,pos]]
   c['conj'+str(k)]=np.minimum(1.,2.*(len(ns0)+1-k)*np.minimum(b[0],b[1]))
  print(key,l,len(c),'min_adj',c.p_familias.min(),'top',c.nsmallest(5,'p_max').gen.to_list(),round(time()-tic,1),flush=True)
  out.append(c)
 f.to_parquet(PFX/(key+'_series.parquet'),index=False)
 pd.concat(out,ignore_index=True).to_parquet(PFX/(key+'_lista.parquet'),index=False)
def collect():
 t=pd.concat([pd.read_parquet(p)for p in sorted(PFX.glob('*_lista.parquet'))],ignore_index=True)
 u=pd.concat([pd.read_parquet(p)for p in sorted(PFX.glob('*_series.parquet'))],ignore_index=True)
 assert not u.duplicated(['clase','gen','metodo','serie']).any()
 assert len(t.groupby(['clase','grupo','metodo']))==20
 for p,name in [('p_perm','q_perm'),('p','q_stouffer'),('conj2','q_conj2'),('conj3','q_conj3')]:
  t[name]=t.groupby(['clase','grupo','metodo'])[p].transform(bh)
  t[name+'_global']=t.groupby(['grupo','metodo'])[p].transform(bh)
 save(t,'r6_pan_perm');save(u,'r6_pan_perm_series')
 print(t.groupby(['grupo','metodo'])[['q_perm_global','p_familias','q_stouffer_global','q_conj2_global']].agg(lambda v:int((v<=.05).sum())))
if __name__=='__main__':
 for m in ['etiqueta','residuos']:
  for cl in LEX:one(cl,m)
 collect()
