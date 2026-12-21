from mpc_genoma import genome0
from sea_extreg import *
def orthog(t,cc,X):
 u=t[cc].to_numpy(dtype=float)
 A=np.c_[np.ones(len(t)),(u-u.mean(0))/u.std(0)]
 Q=np.linalg.qr(A)[0]
 M=np.eye(len(t))-Q@Q.T
 Z=M@X
 norm=np.linalg.norm(Z,axis=0)
 return M,Z/norm
def maxT(d,X,cc,index,seed=7234989,B=49999):
 H,Z=orthog(d,cc,X)
 a=d.AT8.to_numpy();r0=a@Z/np.linalg.norm(H@a)
 y=H@a;target=abs(r0[index])
 assert np.isfinite(Z).all() and np.max(np.abs(y@Z/np.linalg.norm(y)-r0))<1.e-10
 out=[]
 for method in ['permuta','signo']:
  rng=np.random.default_rng(seed)
  parts=[];marks=[]
  for start in range(0,B,256):
   n=min(B-start,256)
   s=np.broadcast_to(y,(n,len(y)))
   w=rng.permuted(s,axis=1) if method=='permuta' else s*rng.choice([-1.,1.],size=s.shape)
   norms=np.linalg.norm(w@H,axis=1)
   scores=(w/norms[:,None])@Z
   if start==0:
    ref=H@w[0];ref/=np.linalg.norm(ref)
    assert np.max(abs(ref@Z-scores[0]))<1e-10
   marks.append(np.abs(scores[:,index]))
   np.abs(scores,out=scores)
   parts.append(scores.max(1))
  v=np.concatenate(parts);mm=np.concatenate(marks)
  num=int((v>=target-1.e-10).sum());n1=int((mm>=target-1.e-10).sum())
  ci=stats.binomtest(num,B).proportion_ci()
  out.append(dict(n=len(a),m=X.shape[1],metodo=method,semilla=seed,B=B,r=r0[index],orden=1+(np.abs(r0)>target+1.e-12).sum(),max_abs=np.max(np.abs(r0)),superan=n1,p=(1+n1)/(1+B),mayores=num,p_max=(1+num)/(1+B),mc_li=ci.low,mc_ls=ci.high,q25=np.quantile(v,.25),q50=np.median(v),q95=np.quantile(v,.95),q99=np.quantile(v,.99)))
 return out
def main():
 d,m,meta=genome0()
 vals=[]
 for key,y,c in [('all',d,[]),('NeuN',d[d.NeuN.notna()],['NeuN'])]:
  g=m.loc[y.index];g=g.loc[:,g.median(axis=0)>=5]
  q=np.log2(g.div(y.suma_X,axis=0)*1.e6+.5)
  a=maxT(y,q.to_numpy(),['edad','mujer','placas','prof']+c,q.columns.get_loc('MPC2'))
  for r in a:
   assert r['orden']==1 and r['m']=={'all':15718,'NeuN':16419}[key]
   vals.append(dict(panel=key,**r))
  print(report(pd.DataFrame(a),'n m metodo r orden superan p p_max mc_li mc_ls q95',6),flush=True)
 save(vals,'mpc_maxt')
if __name__=='__main__':main()
