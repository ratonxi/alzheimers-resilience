from par_placas import *
import scipy.special as sf
from functools import lru_cache
@lru_cache(None)
def map_data():
 d,a,b,c,_=inputs()
 m,x,y,r,_=eo25()
 m=pd.Series(m)
 h=d.alta
 j=m.eq('LOAD')
 xx=c.uniprot[a.loc[h].notna().all()&b.loc[h].notna().all()]
 yy=r.uniprot[x.loc[j].notna().all()&y.loc[m.isin(['Control','LOAD'])].notna().all()]
 access=sorted(set(xx)&set(yy))
 assert len(access)==1407
 ii=c.reset_index().set_index('uniprot').loc[access,'index'].to_numpy()
 jj=r.reset_index().set_index('uniprot').loc[access,'index'].to_numpy()
 symbols=c.loc[ii,'gen'].to_numpy()
 ann=pd.DataFrame({'ac':access,'gen':symbols,'celula':c.loc[ii,'celula'].to_numpy(),'gen_ext':r.loc[jj,'gen'].to_numpy()})
 t=[]
 for year,z,q,v,ok,bad in [(2026,a,b,ii,h,d.dem==1),(2025,x,y,jj,m.isin(['LOAD','Control']),j)]:
  labels=bad[ok].to_numpy()
  p=z.loc[ok,v].to_numpy(dtype=float,copy=True)
  n=q.loc[ok,v].to_numpy(dtype=float)
  if year==2025:
   assert np.isnan(p[~labels]).all()
   p[~labels]=n[~labels]
  assert np.isfinite(p).all() and np.isfinite(n).all()
  t.append((year,labels,np.ascontiguousarray((p+n).T*.5),np.ascontiguousarray((p-n).T*.5)))
 return ann,t
def scalar(c0,a0,ok):
 # c0 = midpoint, a0 = signed half-width. Worst extremes of the differences are Euclidean projections in log2 space.
 left=c0[ok]+abs(a0[ok])
 right=c0[~ok]-abs(a0[~ok])
 return right.mean()-left.mean(),-stats.ttest_ind(left,right,equal_var=False).statistic,stats.ttest_ind(left,right,equal_var=False,alternative='less').pvalue
def calc(m,s,w):
 dt=m[w]+s[w]
 return dt.mean(0),dt.var(0,ddof=1)/len(dt)
def scan(step=18):
 ann,frames0=map_data()
 p=len(ann);all0=[]
 for st0 in range(0,p,step):
  i,j=np.nonzero(np.arange(st0,min(p,st0+step))[:,None]!=np.arange(p)[None,:]);i+=st0
  z={'a':i.astype(np.int16),'b':j.astype(np.int16)}
  for year,ok,mid,sp in frames0:
   a=mid[i]-mid[j];w=np.abs(sp[i]-sp[j])
   b1=a[:,ok]+w[:,ok];b0=a[:,~ok]-w[:,~ok]
   v1=b1.var(1,ddof=1)/ok.sum();v0=b0.var(1,ddof=1)/(~ok).sum()
   v=v1+v0
   df=v*v/(v1*v1/(ok.sum()-1)+v0*v0/((~ok).sum()-1))
   key=str(year)[-2:]
   z['d'+key]=delta=b0.mean(1)-b1.mean(1)
   z['t'+key]=delta/np.sqrt(v)
   z['p'+key]=sf.stdtr(df,-z['t'+key])
  all0.append(pd.DataFrame(z))
 q=pd.concat(all0,ignore_index=True)
 assert not q.isna().any().any()
 q['efecto']=np.minimum(q.d26,q.d25)
 q['t']=np.minimum(q.t26,q.t25)
 q['p']=np.maximum(q.p26,q.p25)
 q['bonf']=np.minimum(1.,q.p*len(q))
 q['fdr']=bh(q.p)
 q['orden_d']=stats.rankdata(-q.efecto,method='min').astype(np.int32)
 q['orden_t']=stats.rankdata(-q.t,method='min').astype(np.int32)
 q['orden_p']=stats.rankdata(q.p,method='min').astype(np.int32)
 assert len(q)==p*(p-1)
 q.to_parquet(C/'mapas_dos.parquet',index=False)
 save(ann,'mapas_proteinas')
 rng=np.random.default_rng(88253)
 picks=rng.choice(len(q),30,replace=False)
 for k in list(picks)+[int(q.p.idxmin()),int(q.efecto.idxmax())]:
  val=q.iloc[k];i=int(val.a);j=int(val.b)
  for year,ok,m,w in frames0:
   key=str(year)[-2:]
   a,b,c=scalar(m[i]-m[j],w[i]-w[j],ok)
   assert np.allclose([a,b,c],[val['d'+key],val['t'+key],val['p'+key]],atol=1.e-12,rtol=1.e-10)
 return ann,q
SUITE=[(VG,FA),(VG,SC),('P11182',FA),(TR,FA),(VG,FA2),('P11182',FA2),(VG,TR),(VG,LIS)]
def attach(ann,q):
 t=q.copy()
 for c in ['a','b']:
  for k in ['ac','gen','celula']:t[k+'_'+c]=ann.loc[t[c],k].values
 for k in ['26','25']:t['caida'+k]=-100*np.expm1(-t['d'+k]*np.log(2))
 t['caida']=-100*np.expm1(-t.efecto*np.log(2))
 return t
def inspect(ann,q):
 loc=pd.Series(ann.index,index=ann.ac)
 i=sorted(q.index[(q.orden_d<=120)|(q.orden_p<=120)|(q.orden_t<=120)])
 for a,b in SUITE:
  if a in loc and b in loc:i.extend(q.index[(q.a==loc[a])&(q.b==loc[b])])
 z=attach(ann,q.loc[sorted(set(i))])
 save(z,'mapas_lista')
 nm=dict(n=len(ann),pares=len(q)//2,orientaciones=len(q),ambos=(q.efecto>0).sum(),p05=(q.p<.05).sum(),d10=(q.efecto>-np.log2(.9)).sum(),
   d20=(q.efecto>-np.log2(.8)).sum(),d30=(q.efecto>-np.log2(.7)).sum(),d40=(q.efecto>-np.log2(.6)).sum(),bonf=(q.bonf<.05).sum(),fdr=(q.fdr<.05).sum(),p_min=q.p.min(),bonf_min=q.bonf.min())
 save([nm],'mapas_total');print(nm)
 ext=z[z.apply(lambda r:(r.ac_a,r.ac_b) in SUITE,axis=1)]
 for u in [z.nsmallest(6,'orden_d'),z.nsmallest(6,'orden_p'),ext]:print(report(u,'gen_a gen_b caida26 caida25 orden_d orden_t orden_p bonf fdr',4))
if __name__=='__main__':inspect(*scan())
