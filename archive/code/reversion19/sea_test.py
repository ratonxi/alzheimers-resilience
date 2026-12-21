from sea_datos import *
def prueba(d,keys,y,adj,N=0,seed=71192026):
 keys=[keys] if isinstance(keys,str) else list(keys)
 cols=keys+[y]+list(adj)
 assert len(set(cols))==len(cols)
 f=d[cols].dropna()
 n=len(f);m=len(keys)
 U=f[keys].to_numpy(float)
 W=matrix(f,list(adj));Z=np.c_[W,U-U.mean(0)];Y=f[y].to_numpy(float)
 inv=np.linalg.pinv(Z);b=inv@Y
 k=len(Z.T)
 assert np.linalg.matrix_rank(Z)==k and n>k+2,(n,k,keys,y,adj)
 h=(inv.T*Z).sum(axis=1)
 assert h.max()<1-1.e-7,(n,k,keys,y,adj)
 e=Y-Z@b;delerr=e/(1-h)
 H=np.eye(n)-W@np.linalg.pinv(W)
 r0=H@Y;r1=H@U;R=r1@np.linalg.pinv(r1)
 cov=(inv[-m:]*delerr)@(inv[-m:]*delerr).T
 F=b[-m:]@np.linalg.solve(cov,b[-m:])/m
 Fp=stats.f.sf(F,m,n-k)
 r2=1.-e@e/(r0@r0)
 lo=r0/H.diagonal()
 base=dict(n=n,k=k,m=m,F=F,p=Fp,r2_parcial=r2,palanca=h.max(),estado='ok',
   mejora=100*(1.-np.linalg.norm(delerr)/np.linalg.norm(lo)),
   mejora_mae=100*(1.-np.abs(delerr).sum()/np.abs(lo).sum()),favor=int((abs(delerr)<abs(lo)).sum()),
   rmse0=np.sqrt(np.mean(lo**2)),rmse=np.sqrt(np.mean(delerr**2)))
 if m==1:
  u=regress(f,keys[0],y,adj)
  for t in ['rmse','p','palanca','mejora']:assert np.isclose(base[t],u[t],atol=1.e-7)
  base.update(u)
  base['b_tip']=u['b']*U[:,0].std(ddof=1)/Y.std(ddof=1)
 if N:
  rng=np.random.default_rng(seed)
  ge=0
  for i in range(0,N,2048):
   ix=rng.random((min(N-i,2048),n)).argsort(axis=1)
   t=r0[ix]@H
   ge+=((t*(t@R)).sum(axis=1)>=r2*(t*t).sum(axis=1)-1.e-9).sum()
  base['p_perm']=(ge+1)/(N+1);base['permutaciones']=N
 return base
LSET={'pr':(['pr'],['tr','pg']),'pg':(['pg'],['tg','pr']),'ambas':(['pr','pg'],['tr','tg'])}
def model(d,x,y='memoria',adj=ANAT,N=0,setting='principal',meta=None):
 k,a=LSET.get(x,([x],[]))
 r=prueba(d,k,y,adj+a,N)
 return dict(senal=x,resultado=y,ajuste=setting,**(meta or {}),**r)
def main():
 d=data();m=clin();rows=[]
 for x in MAIN+list(LSET):
  u=(d if x in MAIN else m)
  u=u.loc[u.con_mri]
  row=model(u,x,N=49999)
  rows.append(row)
 f=pd.DataFrame(rows)
 f['holm']=holm(f.p);f['holm_perm']=holm(f.p_perm)
 save(f,'sea_principal')
 print(report(f,'senal n m b r r2_parcial p p_perm holm_perm mejora mejora_mae'))
 cov=[]
 for x in LUM:
  for y in LUM+['AT8_MTG','placas_MTG','NeuN_MTG','pmi','ph','rin']:
   for tag,dd in [('todos',m),('lesiones',m[m.estudio])]:
    cov.append(dict(x=x,y=y,muestra=tag,n=len(dd[[x,y]].dropna()),r=dd[x].corr(dd[y]),rho=dd[x].corr(dd[y],method='spearman')))
 save(cov,'sea_extracciones')
if __name__=='__main__':main()
