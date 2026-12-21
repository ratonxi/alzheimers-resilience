from vgf_pesos import *
import heapq
def actual(a,b,W):
 # Shape of a = patients x sites x references, W=vertices x references.
 ua=(np.exp2(-a)@W.T).min(axis=1)
 vb=(np.exp2(-b)@W.T).max(axis=1)
 gm=np.log2(vb).mean(axis=0)-np.log2(ua).mean(axis=0)
 ar=np.log2((1./ua).mean(axis=0)/(1./vb).mean(axis=0))
 return gm,ar
def jens(a,b,ar=False):
 X=np.exp2(a.max(1));Y=np.exp2(-b.min(1))
 return (np.log2(X.mean(0)) if ar else np.log2(X).mean(0))+np.log2(Y.mean(0))
def j_ci(a,b,ar=None,boots=None):
 # All quantities in log2 before converting to percent differences.
 X=np.exp2(a.max(1));Y=np.exp2(-b.min(1))
 U=(X/X.mean(0)-1)/np.log(2) if ar else np.log2(X)
 V=(Y/Y.mean(0)-1)/np.log(2)
 sz=len(a);tz=len(b)
 sa=U.var(axis=0,ddof=1)/sz;sb=V.var(axis=0,ddof=1)/tz
 df=(sa+sb)**2/(sa**2/(sz-1)+sb**2/(tz-1))
 se=np.sqrt(sa+sb)
 c=jens(a,b,ar)
 x=c/se
 crit=stats.t.ppf(.975,df)
 p2=2*stats.t.sf(np.abs(x),df)
 pneg=stats.t.cdf(x,df)
 top=c+crit*se
 bo,bc=boots
 b_est=(np.log2(bo@X) if ar else bo@np.log2(X))+np.log2(bc@Y)
 r=np.quantile(b_est.max(1),[.025,.975])
 details=[dict(b=c[k],cambio=p100(c[k]),se=se[k],df=df[k],li=p100(c[k]-crit[k]*se[k]),ls=p100(top[k]),
    p=p2[k],p_menos=pneg[k]) for k in range(len(c))]
 general=dict(cota=p100(c.max()),extremo=c.argmax(),cota_alta=p100(top.max()),p_dos=min(1.,2*pneg.max()),p_una=pneg.max(),
  boot_inf=p100(r[0]),boot_sup=p100(r[1]))
 return general,details
def tight(a,b,eps_pct=.08,limit=25000):
 # Upper bound in log2 via convexity of max affine and concavity of log(min affine).
 # log2 E exp2 Z - E Z <= ln(2) range(Z)^2/8, vertex interpolation weights.
 aa=np.exp2(-a)
 bb=np.exp2(-b)
 k=aa.shape[2]
 def cost(w):
  u=(aa@w).min(1)
  y=np.log2((bb@w).max(1))
  assert np.min(u)>0 and np.isfinite(y).all()
  return y.mean()-np.log2(u).mean(),y
 def up(F,Y):
  return F.max()+np.log(2)/8*np.mean(np.ptp(Y,axis=0)**2)
 W=np.eye(k)
 t=[cost(w) for w in W]
 F=np.array([i[0] for i in t]);Y=np.stack([i[1] for i in t])
 per=np.argmax(F)
 seen=0;best=F[per];where=W[per].copy()
 stat=[(-up(F,Y),seen,W,F,Y)]
 while stat and seen<limit:
  top=-stat[0][0]
  if p100(top)-p100(best)<=eps_pct:break
  _,_,w,f,y=heapq.heappop(stat)
  c=0.5
  mat=(np.square(w[:,None,:]-w[None,:,:])).sum(2)
  i,j=np.unravel_index(mat.argmax(),mat.shape)
  assert i!=j
  mid=c*w[i]+(1-c)*w[j]
  m,yy=cost(mid)
  if m>best:best=m;where=mid.copy()
  for ind in [i,j]:
   ww=w.copy();ff=f.copy();rr=y.copy()
   ww[ind]=mid;ff[ind]=m;rr[ind]=yy
   upper=up(ff,rr)
   seen+=1
   if upper>best:heapq.heappush(stat,(-upper,seen,ww,ff,rr))
 bmax=max(best,-stat[0][0]) if stat else best
 jbound=jens(a,b).max()
 assert jbound+1e-8>=best
 bmax=min(bmax,jbound)
 return dict(puntos=seen//2+k,estimado=p100(best),superior=p100(bmax),error=p100(bmax)-p100(best),
    pesos=','.join(f'{v:.5g}' for v in where))
def challenge():
 g=np.random.default_rng(2026122013)
 for k in [2,3,5]:
  for test in range(10):
   a=g.normal(size=(12,2,k));b=g.normal(size=(13,2,k))
   rand=g.dirichlet(np.full(k,.6),size=2000)
   t=tight(a,b,eps_pct=.2,limit=1750)
   gm,ar=actual(a,b,rand)
   assert p100(gm.max())<=t['superior']+1e-8
   assert gm.max()<=jens(a,b).max()+1e-8 and ar.max()<=jens(a,b,True).max()+1e-8
   # Directly mix numerator and denominator using random signals, spatial scale and location amounts.
   for ii in range(15):
    w=rand[ii]
    def real(v):
     s=np.exp(g.normal(size=(len(v),2)))
     return s.sum(1)/(s*(np.exp2(-v)@w)).sum(1)
    z,r=real(a),real(b)
    assert np.log2(z).mean()-np.log2(r).mean()<=gm[ii]+1e-9 and np.log2(z.mean()/r.mean())<=ar[ii]+1e-9
def main():
 challenge()
 result=[];single=[];sharp=[];idx={}
 rng=np.random.default_rng(200012)
 for src,d,u,v,h in sources_npt():
  if src=='2022':continue
  for name,g,p,w,med in indep_samples(src,d,u,v):
   for target in ['VGF','NPTXR','TOLLIP']:
    for panel,r in PANELS.items():
     if not set(r)<=set(p.columns) or med[r].isna().any():continue
     a,b=prep(g,p,w,med,target,r)
     if min(len(a),len(b))<9:continue
     tag=dict(fuente=src,contraste=name,senal=target,panel=panel,n_1=len(a),n_0=len(b))
     key=len(a),len(b)
     if key not in idx:idx[key]=boot2(*key,19999,2026122002)
     mesh=rng.dirichlet(np.repeat(.48,len(r)),size=2500)
     mesh=np.vstack([mesh,np.eye(len(r))])
     if panel=='graninas':
      mesh=np.vstack([mesh,np.array([(i,j,100-i-j) for i in range(101) for j in range(101-i)])/100])
     gm,ar=actual(a,b,mesh)
     assert np.max(gm)<=np.max(jens(a,b))+1e-10 and np.max(ar)<=np.max(jens(a,b,True))+1e-10
     if target in ['VGF','NPTXR'] and panel in ['graninas','amplio','PRE','liberacion']:
      t=tight(a,b)
      assert t['superior']>=p100(gm.max())-1e-8
      sharp.append(dict(**tag,malla=p100(gm.max()),**t))
     for arith in [False,True]:
      s,rr=j_ci(a,b,arith,idx[key])
      test='lineal' if arith else 'log'
      result.append(dict(**tag,modo=test,ref_limite=r[s.pop('extremo')],**s))
      single.extend(dict(**tag,modo=test,ref=ref,**rec) for ref,rec in zip(r,rr))
 z=pd.DataFrame(result);q=pd.DataFrame(sharp)
 z['holm']=holm(z.p_dos)
 z['holm_escala']=z.groupby('modo').p_dos.transform(lambda x:holm(x.to_numpy()))
 save(z,'vgf_jensen');save(single,'vgf_jensen_piezas');save(q,'vgf_cierre')
 print(report(z[z.senal.eq('VGF')&z.contraste.isin(['AD_MCI','AD_Control','Total_Control'])],'contraste panel modo ref_limite cota cota_alta boot_sup p_dos holm',6))
 print(report(q[q.senal.eq('VGF')&q.panel.isin(['graninas','amplio'])],'contraste panel puntos malla estimado superior error pesos',4))
if __name__=='__main__':main()
