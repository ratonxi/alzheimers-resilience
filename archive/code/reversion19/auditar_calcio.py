"""Reanalysis of the fraction with at least one reported Ca transient.
Python 3.12, NumPy, pandas, SciPy. Run without -O.
Input contains observations per mouse, not longitudinal cell identities.
"""
from datos_prism import *
from scipy import stats,special
from itertools import permutations,product,combinations

TARGET=['A_T','T','A','WT_AT']
def panels(folder):
 out={}
 for group,tag in [('T','5D'),('A','5E'),('A_T','5F'),('WT_AT','S6')]:
  if tag=='S6':f,a=col(folder,'S6','S6E'),col(folder,'S6','S6F')
  else:f,a=col(folder,5,tag+'_Rate'),col(folder,5,tag+'_Silent')
  assert f.shape==a.shape==(4,2) and f.columns.tolist()==a.columns.tolist()==['Baseline','Posttreatment']
  out[group]=f.to_numpy(),1-a.to_numpy()/100
 f=col(folder,1,'1B');a=col(folder,1,'1C')
 for i,group in enumerate(['basal_sano','basal_doble']):
  w=f.iloc[:,i].dropna().to_numpy()[:,None];u=a.iloc[:,i].dropna().to_numpy()[:,None]
  assert w.shape==u.shape==(4+i,1)
  out[group]=w,1-u/100
 return out
def holm(p):
 p=np.asarray(p);id0=np.argsort(p)
 return np.minimum(1,np.maximum.accumulate(p[id0]*np.arange(len(p),0,-1))[np.argsort(id0)])
def change(h):
 return h[:,1]-h[:,0]
def dlog(h):
 return change(np.log(h))
def exact_sign(x):
 y=np.asarray(list(product([-1,1],repeat=len(x))))
 d=x.mean()
 a=y@x/len(x)
 return np.mean(np.abs(a)>=abs(d)-1.e-12)
def errtest(x):
 n=len(x);mu=x.mean();se=stats.sem(x);bd=se*stats.t.ppf(.975,n-1)
 return dict(n=n,delta=mu,se=se,li=mu-bd,ls=mu+bd,t=mu/se,p=2*stats.t.sf(abs(mu/se),n-1),exacta=exact_sign(x),
       om_min=min((x.sum()-x)/(n-1)),om_max=max((x.sum()-x)/(n-1)),mas=int(sum(x>0)),menor=x.min(),mayor=x.max())
def summarize(f,a):
 assert f.shape==a.shape and np.all(f>0) and np.all(a>0) and np.all(a<1)
 r=f/a
 if f.shape[1]==2:
  da=change(a)*r.mean(axis=1);dr=change(r)*a.mean(axis=1)
  assert np.allclose(change(f),da+dr)
  va=dlog(a);vr=dlog(r);vf=dlog(f)
  assert np.allclose(vf,va+vr)
  vals=dict(f_log=vf,a_log=va,r_log=vr,a_menos_r_log=va-vr,f=change(f),a=change(a),r=change(r),aporte_a=da,aporte_r=dr,
      a_menos_r=da-dr,logit_a=change(special.logit(a)))
  return vals
def logbreak(f,a):
 r=f/a
 df,da,dr=(dlog(x) for x in [f,a,r])
 return dict(delta_f=df.mean(),delta_a=da.mean(),delta_r=dr.mean(),frac_log=da.mean()/df.mean(),frac_omit_min=min((sum(da)-da)/(sum(df)-df)),frac_omit_max=max((sum(da)-da)/(sum(df)-df)),
  frac_media=sum(change(a)*r.mean(1))/sum(change(f)),positivos_a=int(sum(da>0)),positivos_r=int(sum(dr>0)),mas_a_que_r=int(sum(da>dr)),
  media_r0=r[:,0].mean(),media_r1=r[:,1].mean(),menor_dr=dr.min(),mayor_dr=dr.max(),
  delta_r_original=change(r).mean(),sd_log_r=dr.std(ddof=1),sd_a_menos_r=(da-dr).std(ddof=1),
  p_r=stats.ttest_1samp(dr,0).pvalue,p_a_r=stats.ttest_1samp(da-dr,0).pvalue,permut_r=exact_sign(dr),permut_a_r=exact_sign(da-dr))
def levels(q):
 for label,(f,a) in q.items():
  for j in range(f.shape[1]):
   for key,w in [('f',f),('a',a),('r',f/a)]:
    v=w[:,j]
    yield dict(grupo=label,visita=j,metrica=key,n=len(w),media=v.mean(),geo=np.exp(np.log(v).mean()),minimo=v.min(),maximo=v.max(),sd=v.std(ddof=1))
def linkbounds(q):
 for key in TARGET:
  f,a=q[key]
  z=pd.DataFrame([logbreak(f,a[list(p)]) for p in permutations(range(4))])
  for c in ['delta_f','delta_a','delta_r','frac_log']:assert np.ptp(z[c])<1.e-11
  # Even without longitudinal pairing, the grand log difference is determined.
  assert np.isclose(z.delta_r.iloc[0],np.log(f[:,1]).mean()-np.log(f[:,0]).mean()-np.log(a[:,1]).mean()+np.log(a[:,0]).mean())
  for n in z.columns:
   v=z[n]
   yield dict(grupo=key,metrica=n,orden=v.iloc[0],minimo=v.min(),maximo=v.max(),mediana=v.median(),n=len(v))
def baseline(q):
 f0,a0=q['basal_sano'];f1,a1=q['basal_doble']
 for j,(y,z) in enumerate([(f0,f1),(a0,a1),(f0/a0,f1/a1)]):
  t=stats.ttest_ind(y[:,0],z[:,0])
  yield dict(metrica=['f','a','r'][j],n0=len(y),n1=len(z),t=t.statistic,p=t.pvalue,media_0=y.mean(),media_1=z.mean(),g0=np.exp(np.log(y).mean()),g1=np.exp(np.log(z).mean()),delta=np.log(y).mean()-np.log(z).mean())
def overlap(q):
 for term in ['basal_sano','basal_doble']:
  g,h=q[term]
  for key in TARGET:
   f,a=q[key]
   mf=abs(g-f[:,0][None,:])<1.e-8
   ma=abs(h-a[:,0][None,:])<5.e-5
   match=mf&ma
   yield dict(basal=term,grupo=key,n_basal=len(g),n_grupo=len(f),coincide_f=int(mf.sum()),coincide_a=int(ma.sum()),ambas=int(match.sum()))
def between(x,y):
 assert x.ndim==1 and y.ndim==1
 a=x.mean()-y.mean()
 se1, se2=x.var(ddof=1)/len(x), y.var(ddof=1)/len(y)
 se=(se1+se2)**.5
 df=(se1+se2)**2/(se1**2/(len(x)-1)+se2**2/(len(y)-1))
 w=stats.t.ppf(.975,df)*se
 test=stats.ttest_ind(x,y,equal_var=False)
 assert np.isclose(a/se,test.statistic) and np.isclose(test.df,df)
 z=np.r_[x,y];comb=np.array(list(combinations(range(len(z)),len(x))))
 sums=z[comb].sum(1)
 d=sums/len(x)-(z.sum()-sums)/len(y)
 return dict(diferencia=a,t=a/se,gl=df,li=a-w,ls=a+w,p=test.pvalue,n_orden=len(d),exacta=np.mean(abs(d)>=abs(a)-1.e-12),
     todos=bool(x.min()>y.max() or x.max()<y.min()),bajo=min(a-(x-x.mean())/(len(x)-1)),alto=max(a-(x-x.mean())/(len(x)-1)))
def ancova(h1,h0):
 h=np.r_[h1,h0];n=len(h)
 u=np.arange(n)<len(h1);w=h[:,0]-h[:,0].mean()
 v=h[:,1]
 X=np.c_[np.ones(n),u,w]
 B=np.linalg.pinv(X);hat=(B.T*X).sum(1);b=B@v
 y=v-X@b
 se=np.sqrt(((B[1,:]*y/(1-hat))**2).sum())
 return dict(adj=b[1],se_hc3=se,p_hc3=2*stats.t.sf(abs(b[1]/se),n-3),pendiente=b[2],maxhat=hat.max(),solapa=bool(max(h1[:,0].min(),h0[:,0].min())<=min(h1[:,0].max(),h0[:,0].max())))
def axes(f,a):
 return dict(f=f,a=a,r=f/a,f_log=np.log(f),a_log=np.log(a),r_log=np.log(f/a),logit_a=special.logit(a),a_menos_r_log=2*np.log(a)-np.log(f))
def contrasts(q):
 z={k:axes(*q[k]) for k in TARGET}
 rows=[];sens=[]
 for term in z['A_T']:
  g=z['A_T'][term]
  for k in TARGET[1:]:
   h=z[k][term]
   result=between(change(g),change(h))
   rows.append(dict(metrica=term,frente=k,primaria=term in ['f','a'],**result,**ancova(g,h)))
  # Required counterfactual trend if the two effects are additive.
  x,v,w=(change(z[k][term]) for k in TARGET[:3])
  req=v.mean()+w.mean()-x.mean()
  se2=np.array([i.var(ddof=1)/len(i) for i in [x,v,w]])
  df=se2.sum()**2/((se2**2)/3).sum()
  lim=np.sqrt(se2.sum())*stats.t.ppf(.975,df)
  sens.append(dict(metrica=term,faltante=req,li=req-lim,ls=req+lim,gl=df,estado_inicial=g[:,0].mean(),estado_bajo_aditividad=g[:,0].mean()+req,
   log_razon=np.exp(req) if term.endswith('_log') else np.nan))
 t=pd.DataFrame(rows);m=t.primaria
 assert m.sum()==6
 for c in ['exacta','p','p_hc3']:t.loc[m,'holm_'+c]=holm(t.loc[m,c])
 return t,pd.DataFrame(sens)
def analyze(folder,out):
 q=panels(folder)
 a=emit(out,'ca_niveles',list(levels(q)))
 b=emit(out,'ca_enlace',list(linkbounds(q)))
 c=emit(out,'ca_inicial',list(baseline(q)))
 d=emit(out,'ca_coincidencias',list(overlap(q)))
 assert np.allclose(abs(c.t[:2]),[3.91,5.46],atol=.0051)
 assert d.ambas.sum()==9
 t,u=contrasts(q)
 emit(out,'ca_entre',t);emit(out,'ca_ausente',u)
 info=[]
 for group in TARGET:
  y=summarize(*q[group])
  for k,v in y.items():
   r=errtest(v)
   if group=='A' and k=='f':
    w=stats.wilcoxon(v,method='exact');r['p_rangos']=w.pvalue
    assert np.isclose(w.pvalue,.375)
   info.append(dict(grupo=group,metrica=k,**r))
 h=emit(out,'ca_cambio',info)
 for group,v in [('T',(2.75,.82)),('A',(None,1.75)),('A_T',(3.33,3.88))]:
  for key,s in zip(('f','a'),v):
   if s is not None:assert abs(abs(h[(h.grupo==group)&(h.metrica==key)].t.item())-s)<.0051
 print(t[t.primaria][['metrica','frente','diferencia','p','exacta','holm_exacta','holm_p','adj','p_hc3']].round(5).to_string(index=False))
 print(b[b.grupo.eq('A_T')][['metrica','orden','minimo','maximo']].round(5).to_string(index=False))
 print(u.round(4).to_string(index=False))
if __name__=='__main__':analyze(*prep([1,5,'S6'],__doc__))
