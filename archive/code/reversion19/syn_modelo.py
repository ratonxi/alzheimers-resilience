from syn_datos import *
import itertools
from functools import lru_cache
CTRL='Tau SNAP25 CD56 VGLUT GAD65 GFAP EAAT1'.split()
TARGETS=['VAMP2','CASP3']
CAN=['CD47','PARK7','CK']
CK=['GATM','GAMT','SLC6A8']
AUX=[q for q in NAMES if q not in set(TARGETS+CTRL+CAN+CK+['pTau'])]
def metadata():
 t=meta_syn()
 assert t.presente.all()
 return t.sort_values(['grupo','region','size'],ascending=[False,False,True])
def standard(x,tipo='rango'):
 if tipo=='rango':w=stats.rankdata(x)
 elif tipo=='asinh':w=np.arcsinh(np.maximum(x.astype(float),0.)/5)
 elif tipo=='winsor':
  a,b=np.quantile(x,[.005,.995])
  w=np.clip(x.astype(float),a,b)
 else:raise ValueError(tipo)
 if np.std(w)<1.e-10:return np.zeros_like(w,dtype=float)
 return st(w)
def controls(raw,tipo='rango',include=None):
 D={name:standard(x,tipo) for name,x in zip(NAMES,raw.T) if include is None or name in include}
 if all(k in D for k in CK):D['CK']=st(sum(D[k] for k in CK))
 if all(k in D for k in AUX):D['global']=st(sum(D[k] for k in AUX))
 return D
def assay(D,c,adj=CTRL+['global'],x='pTau',ys=TARGETS,full=True):
 a=D[x];b=D[c]
 f=np.column_stack([D[k] for k in adj])
 p=np.c_[a,b,f]
 if full:p=np.c_[p,p*p,a[:,None]*f,b[:,None]*f]
 h=a*b
 mat=np.column_stack([np.ones(len(a)),p,h]+[D[y] for y in ys])
 r=mat.T@mat
 k=r.shape[0]-len(ys);xx=r[:k,:k]
 inv=np.linalg.pinv(xx,rcond=1e-10,hermitian=True)
 B=inv@r[:k,k:]
 v=(1./inv[-1,-1])/(xx[-1,-1]-xx[0,-1]**2/len(a))
 col=1-v;rank=np.linalg.matrix_rank(xx,tol=1.e-10*np.linalg.norm(xx,2))
 defect=np.max(abs((inv@xx)[-1]-np.eye(k)[-1]))
 if defect>1.e-4:raise ValueError('Producto no identificable')
 err=np.diag(r[k:,k:]-r[k:,:k]@B)
 return [dict(y=name,candidato=c,tau=x,eventos=len(a),coef=B[-1,j],b_tau=B[1,j],b_cand=B[2,j],fraccion=v,
    r2=1-err[j]/r[k+j,k+j],falta_rango=k-rank,cruda_ab=xx[1,2]/(len(a)-1),
    cruda_ax=r[1,k+j]/(len(a)-1),cruda_bx=r[2,k+j]/(len(a)-1)) for j,name in enumerate(ys)]
@lru_cache(maxsize=24)
def flips(n):return np.array(list(itertools.product([-1,1],repeat=n)))
def fit_sum(rows,col='coef'):
 u=rows[col].to_numpy(float)
 n=len(u)
 delta=u.mean()
 se=u.std(ddof=1)/np.sqrt(n);d=stats.t.ppf(.975,n-1)*se
 p=(np.abs(flips(n)@u)>=abs(u.sum())-1.e-11).mean() if n<=16 else np.nan
 om=(u.sum()-u)/(n-1)
 return dict(n=n,media=delta,mediana=np.median(u),se=se,li=delta-d,ls=delta+d,
   p=p,p_t=stats.ttest_1samp(u,0.).pvalue,positivos=int((u>0).sum()),omitir_min=om.min(),omitir_max=om.max(),
   minimo=u.min(),maximo=u.max(),fijo=np.sum(om*delta>0))
def group(s,cols,fn=fit_sum,m=3):
 return pd.DataFrame([{**dict(zip(cols,t if isinstance(t,tuple) else [t])),**fn(q)} for t,q in s.groupby(cols) if len(q)>=m])
def qcs(v,d):
 for i,k in enumerate(NAMES):
  a=v[:,i]
  p=np.quantile(a,[.5,.9,.95,.99,.999])
  yield dict(l=d.l,canal=k,neg=(a<0).mean(),cero=(a==0).mean(),uno=(a>=1.).mean(),dos=(a>=2.).mean(),cinco=(a>=5.).mean(),
   med=p[0],p90=p[1],p95=p[2],p99=p[3],p999=p[4],maximo=a.max(),sd=a.std())
def apply_one(d):
 v=syn(d)
 stats0=list(qcs(v,d))
 rows=[]
 for mode in ['rango','asinh']:
  D=controls(v,mode)
  variants=[('completo',CTRL+['global'],True)]
  if mode=='rango':variants+=[('reducido',CTRL+['global'],False),('sin_global',CTRL,True)]
  for label,z,full in variants:
   for c in CAN:
    for s in assay(D,c,z,full=full):
     rows.append(dict(l=d.l,transforma=mode,ajuste=label,**s))
  del D
 return rows,stats0
def resumen(s,q):
 by=['grupo','region','lado','transforma','ajuste','candidato','y']
 def detail(r):
  return {**fit_sum(r),'n_eventos':r.eventos.sum(),'min_frac':r.fraccion.min(),'min_rango':r.falta_rango.max(),'med_r2':r.r2.median(),'med_b_tau':r.b_tau.median(),'med_b_cand':r.b_cand.median(),
    'med_cruda_ab':r.cruda_ab.median(),'med_cruda_ax':r.cruda_ax.median(),'med_cruda_bx':r.cruda_bx.median()}
 g=group(s,by,detail);f=group(s,['serie']+by,detail)
 a=g.query("lado=='pre' and region=='Hipp' and grupo=='PHAD' and transforma=='rango' and ajuste=='completo'").copy()
 assert len(a)==6 and (a.n==9).all()
 a['holm']=holm(a.p);a['holm_t']=holm(a.p_t)
 save(a,'syn_principal');save(g,'syn_completo');save(f,'syn_series')
 cq=['grupo','region','lado','canal']
 zz=group(q,cq,lambda v:{'n':len(v),**v[['neg','cero','uno','dos','cinco','med','p90','p95','p99','p999','maximo','sd']].median().to_dict()})
 save(zz,'syn_calidad')
 print(report(a,'candidato y n n_eventos media mediana li ls positivos p holm min_frac med_b_tau med_b_cand',5))
def main():
 t=metadata()
 assert len(t)==161
 ss=[];qq=[]
 f=t[t.lado.eq('pre')&t.grupo.ne('tecnico')].copy()
 f['orden']=np.select([f.grupo.eq('PHAD')&f.region.eq('Hipp'),f.region.eq('Hipp'),f.grupo.eq('PHAD')],[0,1,2],default=3)
 for i,d in enumerate(f.sort_values('orden').itertuples(index=False)):
  dest=S/(d.md5+'.m1.parquet');qc=S/(d.md5+'.qc.parquet')
  if dest.exists() and qc.exists():
   s,q=pd.read_parquet(dest),pd.read_parquet(qc)
  else:
   v,w=apply_one(d);s=pd.DataFrame(v);q=pd.DataFrame(w)
   s.to_parquet(dest,index=False);q.to_parquet(qc,index=False)
  ss.append(s);qq.append(q)
  if i%5==0:print(i+1,flush=True)
  if i==8 or i+1==len(f):
   s=pd.concat(ss).merge(t,on='l');q=pd.concat(qq).merge(t,on='l')
   resumen(s,q)
if __name__=='__main__':main()
