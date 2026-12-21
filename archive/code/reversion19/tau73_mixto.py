"""Balanced design cross-check of Harris et al. Table S1. Per-animal curves compared with random intercept ML."""
from tau73_curvas import *
from scipy.optimize import minimize_scalar
def feature(t,l):
 return np.column_stack([np.ones(len(t)),l,t,l*t])
def lme(y,a,W):
 # y = X B W' + u 1' + E. Balanced full grid in every animal. ML, intercept-only compound symmetry.
 n,m=y.shape
 X=np.column_stack([np.ones(n),a])
 P=np.linalg.inv(X.T@X)
 Q=np.linalg.inv(W.T@W)
 beta=y@W@Q
 B=P@X.T@beta
 e=y-X@B@W.T
 u=e.mean(1)
 irreducible=np.square(e-u[:,None]).sum()
 meanpart=m*(u@u)
 h=meanpart/n
 v0=irreducible/(n*(m-1))
 v=v0 if h>=v0 else (meanpart+irreducible)/(n*m)
 r=max(0.,(h-v0)/m)
 # Check profile likelihood directly rather than rely only on algebra.
 def prof(k):
  q=np.exp(k)
  return n*m*np.log((irreducible+meanpart/q)/(n*m))+n*np.log(q)
 p=minimize_scalar(prof,bounds=(0,30),method='bounded',options={'xatol':1.e-10})
 assert np.isclose(p.fun,prof(np.log(1+m*r/v)),atol=1.e-8)
 # Independent stacked GLS check by whitening each block.
 whitening=(np.eye(m)-np.ones((m,m))/m)/np.sqrt(v)+np.ones((m,m))/m/np.sqrt(v+m*r)
 a1=np.kron(X,whitening@W)
 b1=(y@whitening.T).ravel()
 alt=np.linalg.lstsq(a1,b1,rcond=None)[0].reshape(B.shape)
 assert np.allclose(B,alt,rtol=1.e-7,atol=1.e-10)
 base=np.zeros((4,4));base[0,0]=1.
 G=v*Q+r*base
 rev1=np.diag(np.linalg.inv(a1.T@a1)).reshape(3,4)
 assert np.allclose(rev1,np.outer(np.diag(P),np.diag(G)),rtol=1.e-7,atol=1.e-18)
 U=beta-X@B
 S=U.T@U/(n-X.shape[1])
 return dict(P=P,G=G,S=S,B=B,beta=beta,X=X,sigma2=v,ranef2=r,dis=float(abs(alt-B).max()),e=e)
def comparisons(a,y,t,l):
 records=[];grid=[];summary=[]
 n,m=y.shape
 perm=np.array(list(itertools.permutations(range(n))))
 for centered in [False,True]:
  l0=3.5 if centered else 0.
  t0=.008 if centered else 0.
  w=feature(t-t0,l-l0)
  r=lme(y,a,w);p=r['P'];B=r['B'];X=r['X'];f=r['beta'];s=a.std(axis=0,ddof=1)
  summary.append(dict(centrado=centered,intercepto_var=r['ranef2'],error_var=r['sigma2'],gl_modelo=y.size-B.size,gl_curvas=n-3,error_gls=r['dis'],pares_animales=len(perm)))
  # Same animal-level permutation for the entire curve, under the global null of exchangeability.
  permuted=p@X.T@f[perm]
  leave=[]
  for j in range(len(X)):
   idx=np.arange(len(X))!=j
   leave.append(np.linalg.lstsq(X[idx],f[idx],rcond=None)[0])
  for lbl,c in [('HMW',[0,1,0]),('LMW',[0,0,1]),('HMW-LMW_sd',[0,s[0],-s[1]])]:
   a0=np.array(c)
   tau=a0@p@a0
   obs=a0@B
   rr=a0@np.stack(leave)
   ref=a0@permuted
   assert np.allclose(obs,ref[0],rtol=1.e-8,atol=1.e-12)
   for k,name in enumerate(['nivel','longitud','umbral','interaccion']):
    se1=(tau*r['G'][k,k])**.5
    se2=(tau*r['S'][k,k])**.5
    records.append(dict(origen='centro'if centered else'cero',variable=lbl,termino=name,b=obs[k],
       se_mixto=se1,t_mixto=obs[k]/se1,p_mixto=2*stats.t.sf(abs(obs[k]/se1),y.size-B.size),
       se_animal=se2,t_animal=obs[k]/se2,p_animal=2*stats.t.sf(abs(obs[k]/se2),n-3),
       li_animal=obs[k]-stats.t.ppf(.975,n-3)*se2,ls_animal=obs[k]+stats.t.ppf(.975,n-3)*se2,
       p_nula_conjunta=exact(ref)[k],min_b5=rr[:,k].min(),max_b5=rr[:,k].max()))
   if not centered:continue
   for u,h in zip(t,l,strict=True):
    e=feature(np.array([u-t0]),np.array([h-l0]))[0]
    val=float(obs@e)
    se1=float(np.sqrt(tau*e@r['G']@e))
    se2=float(np.sqrt(tau*e@r['S']@e))
    grid.append(dict(variable=lbl,ms=round(u*1.e3),disparos=h,b=val,se_mixto=se1,se_animal=se2,p_animal=2*stats.t.sf(abs(val/se2),n-3),min_b5=(rr@e).min(),max_b5=(rr@e).max()))
 return pd.DataFrame(records),pd.DataFrame(grid),pd.DataFrame(summary)
def run():
 x,y,z,t,l=extract()
 a=x[['HMW','LMW']].to_numpy()
 b,v,s=comparisons(a,z,t/1000.,l)
 d2,v2,s2=comparisons(a,y,t/1000.,l)
 assert np.max(abs(b.b-d2.b))<1.e-10
 same=b.query("termino=='interaccion'and variable=='HMW'")
 assert np.ptp(same.b)<1.e-10 and np.ptp(same.se_mixto)<1.e-10
 assert np.ptp(s.error_var)<1.e-15
 # Same effect at mean of both axes as the within-animal average, verify from the raw table.
 G=np.linalg.lstsq(np.c_[np.ones(6),a],y.mean(1),rcond=None)[0]
 assert np.allclose(G[1:],b.query("origen=='centro'and termino=='nivel'").b.to_numpy()[:2])
 b['p_holm_animales']=b.groupby('origen').p_animal.transform(holm)
 out(b,'mixto');out(v,'mixto_malla');out(s,'mixto_diseno')
 print(s.to_string(index=False))
 print(b.query('termino in ["nivel","interaccion"] and (origen=="centro" or variable!="HMW-LMW_sd")')[['origen','variable','termino','b','t_mixto','p_mixto','t_animal','p_animal','p_nula_conjunta','min_b5','max_b5']].round(8).to_string(index=False))
 print(v.groupby('variable').agg(mayor=('b','max'),menor=('b','min'),p_min=('p_animal','min')))
if __name__=='__main__':run()
