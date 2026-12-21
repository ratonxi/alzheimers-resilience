from mpc_local import *
from scipy.special import stdtr
def independent(x,y,z):
 W=np.c_[z,x]
 n,p=W.shape
 Q,R=np.linalg.qr(W)
 assert not np.any(abs(np.diag(R))<1.e-10)
 B=np.linalg.solve(R,Q.T)
 coef=B@y
 u=y-W@coef
 v=u/(1.-(Q*Q).sum(axis=1))
 s=np.sqrt(np.diag((B*v[None,:])@(B*v[None,:]).T))
 return coef[-1],s[-1],2*stdtr(n-p,-abs(coef[-1]/s[-1]))
def distribution(d,cc,B,rng,how):
 z=matrix(d,cc)
 P=z@np.linalg.pinv(z);H=np.eye(len(d))-P
 x=d.AT8.to_numpy();y=d.MPC2.to_numpy()
 a=H@x;e=H@y;ss=a@a
 w=a/ss;h=1-P.diagonal()-a*w
 assert min(h)>.0001
 def vals(rr):
  # input contains permuted null residuals as rows.
  b=rr@w
  u=rr@H-b[:,None]*a
  se=np.linalg.norm(u*(w/h),axis=1)
  t=b/se
  r=b*np.sqrt(ss)/np.linalg.norm(rr@H,axis=1)
  return t,r
 t0,r0=vals(e[None,:]);t0=t0.item();r0=r0.item()
 beta,se,p=independent(x,y,z)
 ref=regress(d,'AT8','MPC2',cc)
 assert np.allclose([t0,r0,p,se],[ref['b']/ref['se'],ref['r'],ref['p'],ref['se']],rtol=1.e-9,atol=1.e-11)
 hits=np.zeros(2,dtype=int);signs=np.zeros(2,dtype=int)
 blocks=d.groupby('lot').indices
 for start in range(0,B,2500):
  n=min(2500,B-start)
  if how=='donante':
   rv=rng.permuted(np.broadcast_to(e,(n,len(e))),axis=1)
  elif how.startswith('signo'):
   ee=e/np.sqrt(1-P.diagonal()) if how=='signo_HC2' else e
   rv=rng.choice([-1.,1.],size=(n,len(e)))*ee
  else:
   rv=np.tile(e[None,:],(n,1))
   for j in blocks.values():
    if len(j)>1:rv[:,j]=rng.permuted(rv[:,j],axis=1)
  t,r=vals(rv)
  hits+=np.sum(abs(np.c_[t,r])>=np.abs([t0,r0])-1.e-10,axis=0)
  signs+=np.sum(np.c_[t,r]<=np.asarray([t0,r0])+1.e-10,axis=0)
 out=[]
 for j,key in enumerate(['HC3','correlacion']):
  res=stats.binomtest(hits[j],B).proportion_ci(confidence_level=.95,method='exact')
  out.append(dict(metodo=how,criterio=key,n=len(d),b=beta,t=t0,r=r0,permutaciones=B,superan=hits[j],negativos=signs[j],p=(hits[j]+1)/(B+1),mc_li=res.low,mc_ls=res.high))
 return out
def block_effect(d,cc,weights):
 z=matrix(d,cc);df=len(d)
 x=d.AT8.to_numpy();y=d.MPC2.to_numpy()
 X=np.column_stack([z,weights])
 u,s,_=np.linalg.svd(X,full_matrices=False)
 Z=u[:,s>1.e-8];z0=np.linalg.qr(z)[0]
 H=np.eye(len(d))-Z@Z.T;h0=np.eye(len(d))-z0@z0.T
 a=H@x;b=H@y
 use=np.diag(H)>1.e-8
 if a@a<1.e-12 or b@b<1.e-12:return dict(n=df,nutil=use.sum(),gl=df-Z.shape[1]-1)
 k=(a@b)/(a@a);r=(a@b)/(np.linalg.norm(a)*np.linalg.norm(b))
 gl=df-Z.shape[1]-1
 den=np.diag(H)-a*a/(a@a)
 ok=den[use].min()>1.e-7
 ratio=np.sum((H@x)**2)/np.sum((h0@x)**2)
 se=np.linalg.norm(((b-k*a)*a)[use]/(den[use]*(a@a))) if ok else np.nan
 p=2*stdtr(gl,-abs(r)*np.sqrt(gl/(1-r*r))) if gl>0 else np.nan
 return dict(n=df,nutil=use.sum(),gl=gl,fraccion_AT8=ratio,r=r,b=k,se=se,p_ols=p,p=2*stdtr(gl,-abs(k)/se) if se else np.nan)
def main():
 d=region()
 rng=np.random.default_rng(128998724)
 rows=[];effects=[];omit=[];shared=[]
 for a in HTREG+['MTG','DFC']:
  h=region('Lamp5',a)
  pair=d[['lot']].join(h[['lot']].add_suffix('2'),how='inner')
  shared.append(dict(region=a,n=len(pair),nigual=pair.lot.eq(pair.lot2).sum(),lotes=d.lot.nunique(),otros=h.lot.nunique()))
 h=blockid('Lamp5','ITG')
 for name,v,cc in [('todas',d,C0),('con',d[d.neun_ok.eq(1)],C1),('con_base',d[d.neun_ok.eq(1)],C0),('sin',d[d.neun_ok.eq(0)],C0),('calidad',d,C0+['balance','gex_cel','ln'])]:
  print(name,len(v),flush=True)
  for method in ['donante','signo','signo_HC2','lote']:
   for row in distribution(v,cc,99999,rng,method):rows.append(dict(muestra=name,**row))
  for how in ['principal','fracciones','unicos']:
   u=v[~v.multiple] if how=='unicos' else v
   W=pd.get_dummies(u.lot,dtype=float).to_numpy() if how!='fracciones' else h.loc[u.index].to_numpy()
   effects.append(dict(muestra=name,definicion=how,lotes=u.lot.nunique(),varios=u.multiple.sum(),**block_effect(u,cc,W)))
  if name!='sin':
   point=[]
   for j in v.lot.unique():
    q=v[v.lot!=j];fit=estimates(q,'AT8','MPC2',cc)
    if fit:point.append([fit[k] for k in ('r','b','p')])
   z=np.array(point);n=len(z)
   ct=regress(v,'AT8','MPC2',cc)
   se=z[:,1].std(ddof=0)*np.sqrt(n-1)
   omit.append(dict(muestra=name,lotes=n,r_min=z[:,0].min(),r_max=z[:,0].max(),b_min=z[:,1].min(),b_max=z[:,1].max(),p_max=z[:,2].max(),p05=(z[:,2]<.05).sum(),se_jack=se,p_jack=2*stdtr(n-1,-abs(ct['b'])/se)))
 t=pd.DataFrame(rows);e=pd.DataFrame(effects)
 save(t,'mpc_permutacion');save(e,'mpc_lotes');save(omit,'mpc_omite_lotes');save(shared,'mpc_lotes_comunes')
 print(report(t[t.muestra.isin(['todas','con'])],'muestra metodo criterio p superan',7))
 print(report(e.query("definicion=='principal'"),'muestra n nutil gl fraccion_AT8 r b p p_ols',5))
 print(shared)
if __name__=='__main__':main()
