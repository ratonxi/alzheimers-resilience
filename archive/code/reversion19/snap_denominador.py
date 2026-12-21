from snap_clinica import *
def vector(X,y,W):
 M=np.eye(len(W))-W@np.linalg.pinv(W)
 r=M@y;R=M@X
 norm2=(R*R).sum(0)
 b=R.T@r/norm2
 errors=r[:,None]-R*b
 denom=M.diagonal()[:,None]-R**2/norm2
 delta=errors/denom
 bse=np.sqrt(np.sum((delta*R/norm2)**2,axis=0))
 base=r/M.diagonal();norm=np.linalg.norm(base)
 rho=b*np.sqrt(norm2)/np.linalg.norm(r)
 return pd.DataFrame(dict(b=b,se=bse,t=b/bse,r=rho,ventaja=100*(1.-np.linalg.norm(delta,axis=0)/norm),mae=100*(1.-abs(delta).sum(0)/abs(base).sum())))
def go():
 a=[];b=[];controls=[]
 for num in (3,5):
  d,bb,meta,raw=panel(num)
  good=meta.GeneName.str.fullmatch('[A-Za-z0-9._-]+',na=False)
  names=meta.loc[good,'GeneName']
  V=pd.DataFrame(raw[:,good],columns=names).T.groupby(level=0).mean().T.drop(columns='SNAP25')
  for tag,mask in [('alta',d.alta),('baja',~d.alta)]:
   t=d[mask].copy()
   adj=adjust(t,bb);W=matrix(t,adj)
   R=np.eye(len(t))-W@np.linalg.pinv(W)
   v=V.loc[t.index].to_numpy()
   x=t.SNAP25.to_numpy()
   y=t.cog.to_numpy()
   comp=x[:,None]-v
   table=vector(comp,y,W)
   table['gen']=V.columns
   z=vector(v,y,np.c_[W,x])
   table['r_den']=z.r;table['mejora_den']=z.ventaja
   table['std']=np.std(R@v,axis=0)/np.std(R@x)
   table['rho']=(R@x)@(R@v)/(np.linalg.norm(R@v,axis=0)*np.linalg.norm(R@x))
   target=table.loc[table.gen=='CD47'].iloc[0]
   ix=(table.gen=='CD47')
   assert ix.sum()==1
   test=regress(t,PAIR,'cog',adj)
   assert abs(test['r']-target.r)<1.e-8 and abs(test['mejora']-target.ventaja)<1.e-6
   table['dist']=np.hypot((np.log(table['std'])-np.log(target['std']))/np.log(1.2),(table.rho-target.rho)/.1)
   for ref,u in [('todas',table),('500',table.nsmallest(501,'dist')),('100',table.nsmallest(101,'dist')),('sinapticas',table[table.gen.isin(GENES)])]:
    for k in ['ventaja','mae','r','t','mejora_den']:
     v0=u[k]
     a.append(dict(panel=num,muestra=tag,pool=ref,medida=k,n=len(u),estrictamente_mejor=(v0>target[k]+1.e-10).sum(),
          rango=1+(v0>target[k]+1.e-10).sum(),valor=target[k],mediana=v0.median(),p05=v0.quantile(.05),p95=v0.quantile(.95),p99=v0.quantile(.99)))
   # Magnitudes for specified comparison proteins. Avoid selecting by extreme correlations.
   table['panel']=num;table['muestra']=tag
   b.append(table[table.gen.isin(GENES)].copy())
   if num==3:
    for sig in ['ventaja','mae','r','t']:
     hist,edges=np.histogram(table[sig],bins=64)
     controls.extend([dict(muestra=tag,medida=sig,lo=edges[i],hi=edges[i+1],cuenta=n,CD47=target[sig]) for i,n in enumerate(hist)])
 t=pd.DataFrame(a)
 save(t,'snap_rango');save(pd.concat(b),'snap_referentes');save(controls,'snap_controles')
 print(report(t.query("muestra=='alta' and medida in ['ventaja','r','mejora_den'] and panel==3"),'medida pool n rango valor mediana p95 p99'))
if __name__=='__main__':go()
