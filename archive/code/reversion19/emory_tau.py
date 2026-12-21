"""Partial identification of diagnosis coefficients including correlations
observed in a joint subset with missing values. Aggregate Gram matrices only.
"""
from emory_rango import *
from scipy.optimize import minimize_scalar
NN=['FrontalNP','FrontalDP','FrontalNFT']
def normalized(X):
 x=X-X.mean(axis=0)
 return x/np.linalg.norm(x,axis=0)
def pieces(y,t):
 v=extras(y)
 d=embook(3).replace('',np.nan).set_index('Case Number').reindex(v.index)
 for a in NN:v[a]=pd.to_numeric(d[a.replace('Frontal','Frontal ')])
 z=v[NN].notna().all(axis=1)
 assert z.sum()==38 and v.loc[~z,NN].isna().all().all()
 ll=y.dropna(axis=1).columns.drop('AD').tolist()
 cor=corrfiles();assert cor[cor.par.isin(t.index)&cor.rasgo.isin(NN)].n.eq(z.sum()).all()
 return v,z,ll
def gram(v,z,ll,nn=NN):
 X=normalized(v[ll].to_numpy(dtype=float))
 Q=np.zeros((len(v),len(nn)));Q[z]=normalized(v.loc[z,nn].to_numpy(dtype=float))
 U=np.eye(len(v))[:,~z]
 U=np.linalg.qr(U-U.mean(axis=0))[0]
 assert np.linalg.norm(U.T@Q)<1.e-8
 M=np.column_stack([X,Q,U])
 G=M.T@M
 assert np.linalg.cond(G)<1.e7
 return M,np.linalg.inv(G)
def algebra(M,H,r,s):
 n=M.shape[0];k=len(r);l=len(s);m=M.shape[1]-k-l
 J=np.zeros((M.shape[1],2+m))
 J[:k,0]=r;J[k:k+l,1]=s;J[k+l:,2:]=np.eye(m)
 D=J.T@H@J
 return J,D
def envelope(D,q,remain):
 # Bound q[0] + q[1:]'h + error, ||h||=1, with error^2 <= remain*(1-[1,h]'D[1,h]).
 # Each chosen multiplier furnishes a valid conservative bound by completing the square.
 e,P=np.linalg.eigh(D[1:,1:])
 shift=P.T@D[1:,0];g=P.T@q[1:]
 def interval(lmb):
  inv=1./(e+lmb)
  sq=1+lmb-D[0,0]+(shift*shift)@inv
  if sq< -1.e-7:raise ValueError('incompatible en la esfera')
  cen=q[0]-(shift*g)@inv
  rad=np.sqrt(max(0.,sq)*max(0.,remain+(g*g)@inv))
  return cen-rad,cen+rad
 def f(sign):
  fun=lambda z: sign*interval(np.exp(z)-e[0])[int(sign>0)]
  m=minimize_scalar(fun,method='bounded',bounds=(-16,15),options={'xatol':1.e-9})
  assert m.success
  lm=np.exp(m.x)-e[0]
  assert lm > -e[0]
  return sign*m.fun,lm
 a,l=f(-1);b,u=f(1)
 assert a<=b+1.e-6
 return a,b,l,u
def range_for(w,M,H,J,D):
 h=w*np.sqrt(len(w)-1)
 t=h@M
 q=t@H@J
 sp=h@h-t@H@t
 assert sp >-1.e-8
 return envelope(D,q,max(0.,sp))
def configs_tau(v,z):
 for title,k,common in [('todos',z,['Control']),('casos',z&v.Control.eq(0),[])]:
  for tag,adj in [('sin',[]),('dens',[DEN]),('NFT',['FrontalNFT']),('dens_NFT',[DEN,'FrontalNFT']),
                  ('dens_NFT_Braak',[DEN,'FrontalNFT','BRAAK']),('dens_lesiones',[DEN]+NN),
                  ('dens_lesiones_Braak',[DEN]+NN+['BRAAK']),('dens_lesiones_Braak_edad_sexo',[DEN]+NN+['BRAAK','Age','female'])]:
   yield title+'_'+tag,k,common+adj
 k=z&v.Control.eq(0)&v.FrontalNFT.le(1)
 yield 'NFT_bajo',k,[]
 yield 'NFT_bajo_dens',k,[DEN]
 yield 'NFT_bajo_dens_NFT',k,[DEN,'FrontalNFT']
 yield 'NFT_bajo_dens_NFT_Braak',k,[DEN,'FrontalNFT','BRAAK']
def compatibility(M,H,r,s):
 # Feasibility at some t in [0,1] and tensor of omitted projections.
 # Convex sphere relaxation attains its minimum by the trust-region secular equation.
 from scipy.optimize import brentq
 J,D=algebra(M,H,r,s)
 e,P=np.linalg.eigh(D[1:,1:]);a=P.T@D[1:,0]
 ee=e-e.min()
 def sec(k):return np.sum((a/(ee+k))**2)-1.
 if sec(1.e-12)<0.:return np.nan,np.nan
 alpha=brentq(sec,1.e-12,1+np.linalg.norm(a),xtol=1.e-13)
 w=-(a/(ee+alpha))
 v=D[0,0]+2*a@w+(w*w)@e
 return 1-v,P[0]@w
def synth():
 rng=np.random.default_rng(451802)
 for i in range(90):
  n=41;u=pd.DataFrame(rng.normal(size=(n,23)))
  x=normalized(rng.normal(size=n))
  z=np.arange(n)<38
  ll=list(range(19));nn=list(range(19,22))
  r=normalized(u[ll].values).T@x
  s=normalized(u.loc[z,nn].values).T@normalized(x[z])
  M,H=gram(u,z,ll,nn)
  J,D=algebra(M,H,r,s)
  w=rng.normal(size=n);w-=w.mean()
  for f in [w,w*z-np.sum(w*z)/n]:
   a,b,_,_=range_for(f,M,H,J,D);truth=f@x*np.sqrt(n-1)
   assert a<=truth+1.e-7 and b>=truth-1.e-7
  a,b,_,_=envelope(D,np.eye(len(D))[1],0.)
  assert a-1.e-7<=np.linalg.norm(x[z]-x[z].mean())<=b+1.e-7
  a,b,_,_=range_for(M[:,0]/np.sqrt(n-1),M,H,J,D)
  assert max(abs(a-r[0]),abs(b-r[0]))<1.e-6
  assert compatibility(M,H,r,s)[0]>-1.e-9
def main():
 synth()
 y,t,_=collect()
 v,z,ll=pieces(y,t)
 M,H=gram(v,z,ll)
 check=np.array([compatibility(M,H,r,s) for r,s in zip(t[ll].values,t[NN].values)])
 print(check.min(0),check.max(0),np.sum(check<0.,axis=0))
 assert min(check[:,0])>=-1.e-6 and np.isfinite(check).all()
 u=t[t.index.str.startswith('NRN1|')]
 J,D=algebra(M,H,u[ll].values[0],u[NN].values[0])
 tl,tu,*_=envelope(D,np.eye(len(D))[1],0.)
 save(pd.DataFrame([dict(m=len(t),min_margen=check[:,0].min(),margen_negativo=(check[:,0]<0).sum(),t_min=tl,t_max=tu,condicion=np.linalg.cond(H))]),'emory_tau_validacion')
 print(tl,tu)
 out=[]
 for label,k,c in (list(configs(v))+list(configs_tau(v,z))):
  w=weight(v,k,c)
  a,b,l,u0=range_for(w,M,H,J,D)
  c0,c1=(r.item() for r in interval(y,u,ll,w))
  assert a>=c0-1e-5 and b<=c1+1e-5
  out.append(dict(par=u.index[0],modelo=label,base='lesiones' if len(out)>=len(list(configs(v))) else 'general',n=k.sum(),
    n_AsymAD=int(v.loc[k,'AsymAD'].sum()),n_AD=int(v.loc[k,'AD'].sum()),min_pre=c0,max_pre=c1,minimo=a,maximo=b,l_min=l,l_max=u0))
 a=pd.DataFrame(out);save(a,'emory_tau')
 print(report(a[a.base.eq('lesiones')|a.modelo.isin(['casos_dens_Braak','casos_dens','casos_dens_Braak_edad_sexo','soporte_densidad','Braak_3_4_dens'])],
  'modelo n n_AsymAD n_AD min_pre max_pre minimo maximo',4))
if __name__=='__main__':main()
