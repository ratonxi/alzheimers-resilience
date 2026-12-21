"""What can be bounded without a longitudinal untreated disease arm?"""
from auditar_calcio import *
def sd_welch(vals):
 v=np.array([x.var(ddof=1)/len(x) for x in vals])
 df=v.sum()**2/((v**2)/np.array([len(x)-1 for x in vals])).sum()
 return np.sqrt(v.sum()),df
def lower(y):
 vectors=[v[:,1] for v in y]
 c=np.array([1,-1,-1])
 parts=np.array([v.mean() for v in vectors])
 lb=c@parts
 se,df=sd_welch(vectors)
 crit=stats.t.ppf(.975,df)
 om=np.r_[tuple(lb+s*(v.mean()-v)/(len(v)-1) for v,s in zip(vectors,c))]
 all3=np.array([i-j-k for i,j,k in product(*[(sum(v)-v)/(len(v)-1) for v in vectors])])
 permuted=[np.array([u.mean() for u in vals]) for vals in list(product(*[[v,v[::-1]] for v in vectors]))]
 assert np.allclose(permuted,np.broadcast_to(parts,(len(permuted),3)))
 return dict(doble=parts[0],tau=parts[1],amiloide=parts[2],min_interaccion=lb,gl=df,se=se,li_cota=lb-se*crit,ls_cota=lb+se*crit,li_unilateral=lb-se*stats.t.ppf(.95,df),
  p_unilateral=stats.t.sf(lb/se,df),p_bilateral=2*stats.t.sf(abs(lb/se),df),
  om_min=om.min(),om_max=om.max(),tres_min=all3.min(),tres_max=all3.max())
def adjusted(y):
 starts=np.array([v[:,0] for v in y]);end=np.array([v[:,1] for v in y])
 m=starts.mean()
 cat=np.repeat(np.eye(3),4,axis=0)
 X=np.c_[cat,(starts-m).ravel()]
 z=end.ravel();b=np.linalg.lstsq(X,z,rcond=None)[0]
 B=np.linalg.pinv(X);err=z-X@b;h=(X*B.T).sum(1)
 cov=(B*(err/(1-h))**2)@B.T
 c=np.r_[1.,-1.,-1.,0.]
 se=(c@cov@c)**.5
 return dict(pendiente=b[-1],basal=m,obs_menor=min(starts.max(1)),obs_mayor=max(starts.min(1)),solapa=max(starts.min(1))<=min(starts.max(1)),adj=b@c,se_adj=se,
  li_adj=b@c-stats.t.ppf(.975,8)*se,ls_adj=b@c+stats.t.ppf(.975,8)*se,max_h=h.max(),p_adj=2*stats.t.sf(abs(b@c/se),8))
def extra(q):
 z=[q[g] for g in TARGET[:3]]
 rows=[]
 for colname in ['f','a']:
  data=[axes(f,a)[colname] for f,a in z]
  h=lower(data);adj=adjusted(data)
  s0=np.array([w[:,0].mean() for w in data])
  h['control_cambio']=s0@np.r_[1.,-1.,-1.]-h['min_interaccion']
  h['control_inicial_prom']=s0.mean()
  h['si_paralelo']=h['control_inicial_prom']+h['control_cambio']
  # A separate, scale-dependent null. The absent arm required for a multiplicative null.
  avg=[v[:,1].mean() for v in data]
  h['control_multiplicativo']=avg[1]*avg[2]/avg[0]
  macro=np.array([np.log(w[:,1]).mean() for w in data])
  h['control_geo']=np.exp(macro@np.r_[-1.,1.,1.])
  rows.append(dict(metrica=colname,**h,**adj))
 r=pd.DataFrame(rows)
 for c in ['p_unilateral','p_bilateral','p_adj']:r['holm_'+c]=holm(r[c])
 return r
def precision(q):
 # Exercise: enumerate possible unreported common cell counts for rates vs fractions.
 totals={'T':(693,815),'A':(1119,1048),'A_T':(903,756),'WT_AT':(1289,None)}
 results=[]
 for k in TARGET:
  f,a=q[k]
  for j,m in enumerate(totals[k]):
   if m is None:continue
   n=np.arange(1,m+1,dtype=float)
   for tol in (5.00001e-9,5.00001e-7,5.00001e-5,5.00001e-4):
    rate=abs(3*f[:,j,None]-np.round(3*f[:,j,None]*n)/n)<=3*tol
    act=abs(a[:,j,None]-np.round(a[:,j,None]*n)/n)<=.000500000001
    def compatible(t):
     # Counts are capped only in how many solutions are returned, not for support.
     w=np.zeros(m+1,dtype=np.int64);w[0]=1
     for u in t:
      if not np.any(u):return 0
      w=np.convolve(w,np.r_[0,u.astype(np.int64)])[:m+1]
     return w[m]
    solutions=[compatible(rate&act[list(p)]) for p in permutations(range(4))]
    results.append(dict(grupo=k,visita=j,n=m,tol_tasa=tol,tol_frac=.0005,con_tasa=int(rate.any(1).sum()),solo_tasa=compatible(rate),solo_frac=compatible(act),
     conjunto=solutions[0],enlaces=sum(v>0 for v in solutions),soluciones=sum(solutions)))
 return pd.DataFrame(results)
def analyze0(folder,out):
 q=panels(folder)
 a=emit(out,'ca_interaccion',extra(q))
 print(a.T.to_string())
 d=emit(out,'ca_denominadores',precision(q))
 print(d[d.tol_tasa<1e-8].to_string(index=False))
if __name__=='__main__':analyze0(*prep([1,5,'S6'],__doc__))
