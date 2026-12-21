from npx_limites import *
from scipy.optimize import brentq
PANELS={'graninas':['CHGB','SCG2','SCG5'],'amplio':['CHGB','SCG2','SCG5','CHGA','SCG3'],'PRE':['SYN1','SYN2','STXBP1','SYT1'],
 'liberacion':['RPH3A','SEPT5','STX1A'],'vesicula':['VAMP2','SYP','SV2A','SV2B','SYNGR1','SYNGR3']}
def indep_samples(src,d,u,v):
 for g1,g0 in dg_contrasts(src)+([('Total','Control')] if src=='2025' else []):
  case=d.alta if g1=='Total' else d.dx.eq(g1)
  ij=(case|d.dx.eq(g0))
  med=v.loc[~d.alta].median()
  ref=v.loc[ij].copy()
  p=u.reindex(ref.index).copy()
  if g0=='Control':p.loc[~case[ij]]=ref.loc[~case[ij]]
  yield g1+'_'+g0,case[ij].to_numpy(),p,ref,med
def p100(a):return 100*np.expm1(np.log(2)*np.asarray(a))
def boot2(a,b,n,seed):
 g=np.random.default_rng(seed)
 return (g.multinomial(a,np.ones(a)/a,size=n)/a,g.multinomial(b,np.ones(b)/b,size=n)/b)
def numeric_max(A,B):
 # Row i belongs to AD. Column j to MCI. Each donor has two positions per reference.
 return (A.max(1)[:,None,:]-B.min(1)[None,:,:]).max(2)
def from_bounds(A,B,boots):
 # A,B = log2 target / ref, participants x positions x refs. 
 a=A.max(1);b=B.min(1)
 n,m=len(A),len(B)
 u=numeric_max(A,B)
 c=u.mean()
 wins=(u<0)
 ja,jb=boots
 def uncertainty(q):
  bw=((ja@q)*jb).sum(1)
  return [np.quantile(bw,f) for f in [.025,.975]] 
 sa=u.mean(1).var(ddof=1)/n;sb=u.mean(0).var(ddof=1)/m
 se=np.sqrt(sa+sb)
 df=(sa+sb)**2/(sa**2/(n-1)+sb**2/(m-1))
 z=np.array([c,c-se*stats.t.ppf(.975,df),c+se*stats.t.ppf(.975,df)])
 ci=uncertainty(u)
 aw,cw=uncertainty(wins.astype(float))
 def boot_range(q):return [float(t) for t in p100(q)]
 # Choosing independent references and sites uses the control-median-normalized scale.
 free=a.max(1).mean()-b.min(1).mean()
 vertex=(a.mean(axis=0)-b.mean(axis=0)).max()
 assert vertex<=c+1e-10 and c<=free+1e-10
 # Tighter deterministic upper bound in this sample from Jensen across the MCI samples and its per-fold denominator.
 # Pairwise bound reported without optimizing the coupling.
 return dict(n1=n,n0=m,cota_log=c,se=se,df=df,p=2*stats.t.sf(abs(c/se),df),
    cota=p100(c),li=p100(z[1]),ls=p100(z[2]),boot_li=p100(ci[0]),boot_ls=p100(ci[1]),pares=n*m,conformes=wins.sum(),
    prob=wins.mean(),prob_li=aw,prob_ls=cw,libre=p100(free),vertice=p100(vertex))
def sum_bound(a,b):
 # Given a=log2(T/G_k), a harmonic mean is the ratio against the arithmetic mean of G.
 x=-np.log2(np.exp2(-a).mean(2))
 y=-np.log2(np.exp2(-b).mean(2))
 return x,y
def exact_ratio(y,g):
 return -np.log2(np.mean(np.exp2(-y),axis=2))
def fixed(a,b,diag1,diag0):
 x,y=sum_bound(a,b)
 p=x.max(1);q=y.min(1)
 y0=p[:,None]-q
 mean=p.mean()-q.mean()
 ar=p100(np.log2(np.exp2(p).mean()/np.exp2(q).mean()))
 r=stats.ttest_ind(p,q,equal_var=False)
 per=dict(fija=p100(mean),fija_lineal=ar,p_fija=r.pvalue,fija_li=p100(r.confidence_interval().low),fija_ls=p100(r.confidence_interval().high),frac_orden=(y0<0).mean())
 for key,m in [(diag1,x),(diag0,y)]:
  if (m[:,0]==m[:,1]).all():continue
  t=center(pd.Series(m[:,0]-m[:,1]))
  per['local_'+key]=p100(t['b']);per['p_local_'+key]=t['p'];per['mas_'+key]=t['mas']
 for j,k in enumerate(['placa','vecina']):
  z=stats.ttest_ind(x[:,j],y[:,j],equal_var=False);per[k]=p100(x[:,j].mean()-y[:,j].mean());per['p_'+k]=z.pvalue
 return per
def prep(g,p,v,med,target,refs):
 good=p[[target]+refs].notna().all(axis=1)&v[[target]+refs].notna().all(axis=1)
 mu=med[refs].to_numpy()
 d=np.stack([(a.loc[good,target].to_numpy()[:,None]-a.loc[good,refs].to_numpy()+mu) for a in [p,v]],axis=1)
 gg=g[good]
 assert np.isfinite(d).all()
 return d[gg],d[~gg]
def testing():
 q=[];refs=[];idx={}
 for src,d,u,v,h in sources_npt():
  if src=='2022':continue
  for name,g,p,w,med in indep_samples(src,d,u,v):
   for target in ['VGF','NPTXR','TOLLIP']:
    for panel,r in PANELS.items():
     if not set(r)<=set(p.columns) or med[r].isna().any():continue
     a,b=prep(g,p,w,med,target,r)
     if min(len(a),len(b))<9:continue
     key=len(a),len(b)
     if key not in idx:idx[key]=boot2(*key,19999,2026122002)
     u0=from_bounds(a,b,idx[key])
     z=fixed(a,b,*name.split('_'))
     assert z['fija']<=u0['cota']+1e-7
     q.append(dict(fuente=src,contraste=name,senal=target,panel=panel,**u0,**z))
     for i,rr in enumerate(r):
      f=fixed(a[:,:,[i]],b[:,:,[i]],*name.split('_'))
      refs.append(dict(fuente=src,contraste=name,senal=target,panel=panel,ref=rr,n1=len(a),n0=len(b),**f))
 x=pd.DataFrame(q)
 x['holm_global']=holm(x.p)
 x['holm_fija']=holm(x.p_fija)
 mask=x.contraste.eq('AD_MCI')&x.senal.eq('VGF')
 x.loc[mask,'holm_interna']=holm(x.loc[mask,'p'])
 save(x,'vgf_pesos');save(refs,'vgf_quitar')
 print(report(x[x.senal.isin(['VGF','NPTXR'])&x.contraste.eq('AD_MCI')],'senal panel cota li ls boot_li boot_ls p holm_global libre vertice prob fija fija_lineal p_fija local_AD local_MCI',5))
 print(report(x[x.senal.eq('VGF')&x.panel.eq('graninas')],'fuente contraste n1 n0 cota boot_li boot_ls p holm_interna holm_global prob prob_li prob_ls fija p_fija vecina placa',6))
def validation():
 g=np.random.default_rng(43392)
 for k in [1,3,7]:
  a=g.normal(size=(31,2,k));b=g.normal(size=(25,2,k))
  u=numeric_max(a,b)
  def mix(t):
   d=g.uniform(size=(len(t),1))
   return -np.log2((d*(2.**-t[:,0,:])+(1-d)*2.**-t[:,1,:])@w)
  for j in range(500):
   w=g.dirichlet(np.full(k,.5))
   delta=mix(a)[:,None]-mix(b)[None,:]
   assert (delta<=u+1e-10).all()
  assert np.max(abs(u-numeric_max(a+10,b+10)))<1e-12
if __name__=='__main__':
 validation();testing()
