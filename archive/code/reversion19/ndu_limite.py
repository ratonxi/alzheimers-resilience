from ndu_recortes import *
def log_bounds(q,u,g):
 # q, u are log2 protein levels. After normalizing each specimen against NDUFS8,
 # varying the mixture fraction is equivalent to varying the fraction of total NDUFS8
 # contributed by plaque over the same interval [0,1].
 y=np.exp2(q[g].sub(q.NDUFS8,axis=0).values)
 x=np.exp2(u[g].sub(u.NDUFS8,axis=0).values)
 delta=y-x
 def der(t):return np.sum(delta/(x+t[:,None]*delta),axis=1)
 def f(t):return -np.log2(x+t[:,None]*delta).mean(axis=1)
 left=np.zeros(len(q));right=np.ones(len(q))
 ends=np.stack([f(left),f(right)],axis=1)
 interior=(der(left)>0)&(der(right)<0)
 for _ in range(56):
  m0=.5*(left+right);high=der(m0)<0
  left=np.where(high,left,m0);right=np.where(high,m0,right)
 mn=np.minimum(ends.min(axis=1),f(left))
 mx=ends.max(axis=1)
 for fraction in np.linspace(0,1,55):
  z=f(np.full(len(q),fraction))
  assert ((z>=mn-1.e-10)&(z<=mx+1.e-10)).all()
 return mn,mx,interior,ends.min(axis=1)-mn
def run():
 rows=[]
 for yr in [2026,2025]:
  d,x,y=map_n(yr)
  a=x.reindex(y.index).copy()
  a.loc[~d.alta]=y.loc[~d.alta]
  for name,gg in [('S8_CI',[g for g in nduids() if g!='NDUFS8']),('S8_CI23',[g for g in shortids() if g!='NDUFS8']),('S8_QA',['NDUFS2','NDUFS3','NDUFS7']),('S8_HR',['HNRNPR']),('S8_GR',['GRHPR']),('S8_S4',['NDUFS4'])]:
   keep=[name]+gg+['NDUFS8'];valid=a[keep].notna().all(axis=1)&y[keep].notna().all(axis=1)
   q=a.loc[valid];u=y.loc[valid]
   mn,mx,inter,gap=log_bounds(q,u,gg)
   assert np.allclose(mx,np.maximum(q[name],u[name])) and np.allclose(mn+gap,np.minimum(q[name],u[name]))
   for label,mask,target in groups0(yr,d):
    k=mask.loc[valid].values;tr=d.loc[valid,target].values==1
    bad=k&tr;good=k&~tr
    low=mn[bad].mean()-mx[good].mean()
    high=mx[bad].mean()-mn[good].mean()
    hi0=mx[bad].mean()-(mn+gap)[good].mean()
    M=stats.ttest_ind(mx[bad],mn[good],equal_var=False,alternative='less')
    rows.append(dict(serie=yr,grupo=label,senal=name,n1=bad.sum(),n0=good.sum(),internos=inter[k].sum(),
      ganancia=high-hi0,max_dif=gap[k].max(),minimo=100*np.expm1(low*np.log(2)),maximo=100*np.expm1(high*np.log(2)),
      p=M.pvalue,orden=(mx[bad][:,None]<mn[good]).sum()/(bad.sum()*good.sum())))
 g=pd.DataFrame(rows)
 save(g,'ndu_mezcla')
 print(report(g.query("grupo in ['AD_MCI','LOAD_control']"),'grupo senal n1 n0 internos ganancia minimo maximo p orden',5))
if __name__=='__main__':run()
