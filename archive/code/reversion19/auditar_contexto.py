"""Independent reanalysis of conditioned and neutral freezing (Ellingford Fig. 6)."""
from auditar_calcio import *
from scipy.optimize import linear_sum_assignment
import re
def behavior(folder):
 names={'WT':'sano','Untreated':'enfermo','BACE-I & DOX':'doble'}
 x,y=(col(folder,6,k).rename(columns=names) for k in ('6F','6G'))
 z=raw(folder,6,'6H')[0].astype(float)
 assert np.allclose(z.iloc[:,0].values,np.around((x>0).sum(axis=0).values/x.count().values*100))
 assert np.allclose(z.sum(axis=1),100) and (y.count()==x.count()).all()
 path=folder/'18623500__AnalyseShockBehaviour.txt'
 src=None
 if path.exists():
  assert hashlib.sha256(path.read_bytes()).hexdigest()=='abc82c5f62a40e4d9501f108f25a0cec48ebb4acdbdba5cbc7289854450c2c0e'
  src=path.read_text(encoding='utf-8-sig',errors='replace')
 q={}
 for a,k in zip('ABC',x):
  s=x[k].dropna().to_numpy();t=y[k].dropna().to_numpy()
  if src:
   text=re.search(r'(?m)^'+a+r' = \[([^\]]*)\]',src)[1]
   vals=np.fromstring(text,sep=' ')
   vals=vals[np.isfinite(vals)]
   assert len(s)==len(vals) and np.allclose(s*s,vals,atol=2.e-8,rtol=0.)
  q[k]=s,t
 return q
def binary(rows):
 x=np.array([np.sum(v>0) for v in rows])
 n=np.array([len(v) for v in rows])
 freq=(x+.5)/(n+1)
 null=(x.sum()+.5)/(n.sum()+1)
 def ll(p):return (x*np.log(p)+(n-x)*np.log(1-p)).sum()
 D=2*(ll(freq)-ll(null));p=stats.chi2.sf(D,len(n)-1)
 ans=dict(desv=D,p=p)
 if len(rows)==2:
  lod=np.diff(special.logit(freq))[0]
  test=stats.fisher_exact(np.c_[x,n-x])
  ans.update(odds=np.exp(lod),log_odds=lod,bonf=min(1.,p*2),fisher=test.pvalue,fisher_dos=min(1.,test.pvalue*2))
 return ans
def counts(q):
 rows=[]
 for col in [0,1]:
  vals=[v[col] for v in q.values()]
  for k,sub in [('tres',vals),('doble',[vals[1],vals[2]]),('sano',[vals[1],vals[0]])]:
   row=binary(sub)
   if col==0:
    assert abs(row['desv']-(9.68 if k=='tres' else 6.43))<.005
   rows.append(dict(contexto=['condicionado','neutro'][col],comparacion=k,**row))
 return rows
def ranges(x,y):
 assert x.shape==y.shape
 better=(x[:,None]>y[None,:]+1.e-7).astype(int)
 def count(z,minmax):
  idx=linear_sum_assignment(z,maximize=minmax=='max')
  return z[idx].sum()
 v=np.sort(x);u=np.sort(y)
 d=x-y;ds=v-u;dr=v-u[::-1]
 solo=((x[:,None]>0)&(y[None,:]==0)).astype(int)
 assert np.isclose(ds.mean(),dr.mean()) and ds.std()<=d.std()+1.e-11 and d.std()<=dr.std()+1.e-11
 n=len(x)
 return dict(n=n,orden_positivo=(d>1.e-7).sum(),minimo=count(better,'min'),maximo=count(better,'max'),
     solo_min=count(solo,'min'),solo_max=count(solo,'max'),media=d.mean(),sd_orden=d.std(ddof=1),sd_min=ds.std(ddof=1),sd_max=dr.std(ddof=1))
def contexts(q):
 raw=[];diff=[]
 for label,tr in [('raiz',lambda x:x),('original',lambda x:x*x),('binaria',lambda x:(x>0).astype(float))]:
  z={k:ranges(tr(s),tr(t)) for k,(s,t) in q.items()}
  for k,a in z.items():raw.append(dict(escala=label,grupo=k,**a))
  for k,r in [('doble','enfermo'),('sano','enfermo'),('doble','sano')]:
   a,b=z[k],z[r]
   val=a['media']-b['media']
   def se(key):return np.sqrt(a[key]**2/a['n']+b[key]**2/b['n'])
   lo,hi=se('sd_min'),se('sd_max')
   dfmin=min(a['n'],b['n'])-1;dfmax=a['n']+b['n']-2
   pmin=2*stats.t.sf(abs(val)/lo,dfmax) if lo>0 else 0
   pmax=2*stats.t.sf(abs(val)/hi,dfmin) if hi>0 else 1.
   h1,h0=q[k],q[r]
   v1,v0=tr(h1[0])-tr(h1[1]),tr(h0[0])-tr(h0[1])
   t=stats.ttest_ind(v1,v0,equal_var=False)
   assert pmin-1.e-9<=t.pvalue<=pmax+1.e-9
   w=hi*stats.t.ppf(.975,dfmin)
   diff.append(dict(escala=label,grupo=k,referencia=r,cambio=val,se_min=lo,se_max=hi,orden_se=se('sd_orden'),min_gl=dfmin,max_gl=dfmax,p_inferior=pmin,p_superior=pmax,p_orden=t.pvalue,li_ext=val-w,ls_ext=val+w))
 return raw,diff
@lru_cache(None)
def asigna(n,m):
 return np.asarray(list(combinations(range(n+m),n)),dtype=np.int16)
def direct(x,y):
 n=len(x);m=len(y)
 z=np.r_[x,y];a=asigna(n,m)
 def perm(v):
  Q=v[a].sum(axis=1)
  t=Q/n-(v.sum()-Q)/m
  return np.mean(np.abs(t)>=abs(t[0])-1.e-9)
 sel,neg=x[x>0],y[y>0]
 v=stats.ttest_ind(x,y,equal_var=False)
 ax=sel.mean();ay=neg.mean()
 px=len(sel)/n;py=len(neg)/m
 pres=(px-py)*(ax+ay)/2
 amp=(ax-ay)*(px+py)/2
 assert np.isclose(pres+amp,x.mean()-y.mean())
 om=np.r_[(sum(x)-x)/(n-1)-y.mean(),x.mean()-(sum(y)-y)/(m-1)]
 return dict(n1=n,n0=m,dif=x.mean()-y.mean(),dif_mediana=np.median(x)-np.median(y),presencia=pres,magnitud=amp,welch_p=v.pvalue,perm_media=perm(z),perm_rangos=perm(stats.rankdata(z)),
             om_min=min(om),om_max=max(om),om_med_min=min(np.median(np.delete(x,j))-np.median(y) for j in range(len(x))),
             om_med_max=max(np.median(np.delete(x,j))-np.median(y) for j in range(len(x))),p_magnitud=stats.ttest_ind(sel,neg,equal_var=False).pvalue)
def compare(q):
 stats1=[];d=[];sen=[]
 for i,axis in enumerate(['condicionado','neutro']):
  for scale in ['raiz','original']:
   t={k:x[i] if scale=='raiz' else x[i]**2 for k,x in q.items()}
   F,p=stats.f_oneway(*t.values())
   if scale=='raiz':assert abs(F-[3.78,.21][i])<.006
   cut=np.quantile(np.concatenate(list(t.values())),.75)
   for k,x in t.items():
    u=x[x>0]
    stats1.append(dict(contexto=axis,escala=scale,grupo=k,n=len(x),mayores=len(u),media=x.mean(),mediana=np.median(x),media_cond=u.mean(),mediana_cond=np.median(u),
      num_top3=min(3,len(x)),parte_top3=np.sort(x)[-3:].sum()/x.sum(),maximo=max(x),F=F,p=p))
   for k,r in [('doble','enfermo'),('sano','enfermo'),('doble','sano')]:
    a,b=t[k],t[r]
    d.append(dict(contexto=axis,escala=scale,grupo=k,referencia=r,**direct(a,b)))
    for n in range(5):
     u=a if n==0 else np.minimum(cut,a) if n==4 else np.sort(a)[:-n]
     v=b if n==0 else np.minimum(cut,b) if n==4 else np.sort(b)[:-n]
     sen.append(dict(contexto=axis,escala=scale,grupo=k,referencia=r,metodo=['todos','om_1','om_2','om_3','clip75'][n],n1=len(u),n0=len(v),media1=u.mean(),media0=v.mean(),dif=u.mean()-v.mean(),corte=cut if n==4 else np.nan))
 return stats1,d,sen
def validate():
 rng=np.random.default_rng(41322)
 for n in [5,6,7]:
  a=rng.integers(0,6,size=n);b=rng.integers(0,6,size=n)
  r=ranges(a,b)
  z=np.asarray(list(permutations(b)))
  h=(a>z).sum(1)
  assert h.min()==r['minimo'] and h.max()==r['maximo']
  se=(a-z).std(axis=1,ddof=1)
  assert np.allclose([se.min(),se.max()],[r['sd_min'],r['sd_max']])
def audit(folder,out):
 validate()
 q=behavior(folder)
 b=emit(out,'ca_binario',counts(q))
 r,s=contexts(q)
 a=emit(out,'ca_contextos',r);f=emit(out,'ca_distingue',s)
 t,u,z=compare(q)
 m=emit(out,'ca_conducta',t);p=emit(out,'ca_diferencia',u);g=emit(out,'ca_sens_conducta',z)
 print(b.head(2).round(6).to_string(index=False))
 for v,exp in [(a,"escala=='original'"),(f,"grupo=='doble' and referencia=='enfermo'"),(m,"escala=='original' and contexto=='condicionado'"),(p,"grupo=='doble' and referencia=='enfermo' and contexto=='condicionado'"),(g,"grupo=='doble' and referencia=='enfermo' and contexto=='condicionado' and escala=='original'")]:
  print(v.query(exp).round(5).to_string(index=False))
if __name__=='__main__':audit(*prep([6],__doc__))
