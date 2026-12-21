from gvd_lectura import *
from gvd_asignaciones import exhaustive
from scipy.stats import rankdata
from itertools import combinations as unordered
from dbt_quimica import pm2
from math import comb
YFILE=C/'gvd_directo.parquet'
METHODS=['principal','sin_modificar','dos_peptidos','mitad0','mitad1']
def readpairs(recompute=False):
 if YFILE.exists() and not recompute:return pd.read_parquet(YFILE)
 m,ann,x,ms,cov,selected=peptide0()
 pairs=[]
 for tag,s in m.groupby('cohort'):
  for i,j in unordered(s.index,2):
   use=ms[i]&ms[j]
   t=ann[use].copy()
   a=x.loc[use,i];b=x.loc[use,j]
   t['delta']=a-b;t['inv']=b-a
   t['media']=(a+b)/2
   assert np.isfinite(t.delta).all() and (t.delta==-t.inv).all()
   var=t.groupby('gen')
   z=var.delta.median().rename('principal').to_frame()
   assert np.allclose(z.principal,-var.inv.median())
   z['media']=var.media.median();z['peptide']=var.size()
   z['dos_peptidos']=z.principal.where(var.seq.nunique()>=2)
   for opt,test in [('sin_modificar',t.unmod),('mitad0',t.mitad.eq(0)),('mitad1',t.mitad.eq(1))]:
    z[opt]=t[test].groupby('gen').delta.median()
   pairs.append(z.reset_index().assign(i=i,j=j,lote=tag))
 h=pd.concat(pairs,ignore_index=True)
 assert len(h.groupby(['i','j']))==comb(17,2)+comb(18,2)
 h.to_parquet(YFILE)
 return h
def estimate(z,w,variant='coef'):
 sel=np.isfinite(z)&np.isfinite(w)
 y=z[sel];x=w[sel]
 size=len(x)
 if size<30:return np.nan,size
 if variant=='cuartiles':
  a,b=np.quantile(x,[.25,.75]);return y[x>=b].mean()-y[x<=a].mean(),size
 if variant=='rangos':
  x=rankdata(x);y=rankdata(y)
 if variant=='p5':
  x=np.clip(x,*np.quantile(x,[.05,.95]))
 return st(x)@y/(size-1),size
def square(t,cols,n=35):
 arrays={k:np.full((n,n),np.nan) for k in cols}
 for k in cols:
  take=t[k].to_numpy(dtype=float)
  i,j=t.i.to_numpy(dtype=int),t.j.to_numpy(dtype=int)
  arrays[k][i,j]=take;arrays[k][j,i]=-take
  np.fill_diagonal(arrays[k],0)
  assert np.allclose(arrays[k],-arrays[k].T,equal_nan=True)
 return arrays
def between(m,A,typ,check=True):
 vals=[];p=[];cnt=0
 for batch in ['A','B']:
  ii=m.index[(m.type==typ)&(m.cohort==batch)]
  jj=m.index[(m.type=='control')&(m.cohort==batch)]
  n1,n2=len(ii),len(jj);k=np.r_[ii,jj]
  a=A[np.ix_(k,k)]
  if not np.isfinite(a).all():return {}
  effect=a[:n1,n1:].mean()
  t=pm2(n1,n2)@a.mean(axis=1)
  assert abs(t[0]-effect)<1.e-10
  if check:
   for j in [1,-1,12]:
    mask=pm2(n1,n2)[j]>0
    assert abs(t[j]-a[mask,:][:,~mask].mean())<1.e-10
  vals.append(effect);p.append(t);cnt+=int((a[:n1,n1:]<0).sum())
 prob=(abs(p[0][:,None]+p[1][None,:])>=abs(sum(vals))-1.e-10).mean()
 return {typ+'_b':np.mean(vals),typ+'_bA':vals[0],typ+'_bB':vals[1],typ+'_p':prob,typ+'_menores':cnt}
def extract(m,A,N):
 a,b,c,d=ind(m)
 u=A[np.ix_(a,b)];v=A[np.ix_(c,d)]
 n1=abs(N[np.ix_(a,b)]);n2=abs(N[np.ix_(c,d)])
 info={'n_min_A':n1.min(),'n_min_B':n2.min(),'n_med_A':np.median(n1),'n_med_B':np.median(n2),'faltan':int(np.isnan(u).sum()+np.isnan(v).sum())}
 if info['faltan']:return info
 return info|exhaustive(u,v)|between(m,A,'AT8')|between(m,A,'GVD')
def run_direct():
 h=readpairs(True);m,e=read_raw();r=gr()[STRUCT]
 h=h.join(r,on='gen')
 print('intersecciones',len(h),flush=True)
 rows=[]
 for (i,j),q in h.groupby(['i','j']):
  rec=dict(i=i,j=j)
  for ref in STRUCT:
   w=q[ref].to_numpy(dtype=float)
   for how,var in [(s,'coef') for s in METHODS]+[('principal',t) for t in ['cuartiles','p5','rangos']]:
    z=q[how].values
    b,n=estimate(z,w,var)
    if np.isfinite(b):assert abs(b+estimate(-z,w,var)[0])<1.e-9
    key=ref+'_'+how+'_'+var
    rec[key]=b;rec['n_'+key]=n
  rows.append(rec)
 z=pd.DataFrame(rows);arr=square(z,[s for s in z if s not in ['i','j']])
 vals=[]
 for k,A in arr.items():
  if k.startswith('n_'):continue
  nf=k.split('_')
  out=extract(m,A,arr['n_'+k])
  vals.append(dict(panel=nf[0],variante='_'.join(nf[1:]),**out))
  if k=='SP_principal_coef':print(k,str(out)[:452],flush=True)
 t=pd.DataFrame(vals)
 t['holm']=holm(t.p_signo_max.fillna(1.))
 t['holm4']=t.groupby('variante').p_signo_max.transform(lambda x:holm(x.fillna(1.)))
 main=t[t.variante.eq('principal_coef')].copy()
 for a in ['AT8_p','GVD_p']:main[a+'_holm']=holm(main[a].fillna(1.))
 save(main,'gvd_msms_directo');save(t,'gvd_msms_sensible')
 print(report(t[(t.panel=='SP')|t.variante.eq('principal_coef')],'panel variante n_min_A n_min_B n_med_A n_med_B faltan A_menores B_menores b_min b_max neg_min p_signo_max holm4 holm',5))
 print(report(main,'panel AT8_b AT8_p GVD_b GVD_p omite_min omite_max',6))
if __name__=='__main__':run_direct()
