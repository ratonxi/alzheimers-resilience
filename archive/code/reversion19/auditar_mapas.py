"""Independent check of two public protein tables. No subject-level outputs.
Install numpy, scipy and openpyxl. Run python auditar_mapas.py fuentes --download
"""
from auditar_itg_vgf import book,temporal,second
from pathlib import Path
import numpy as np
from scipy import stats,special
import math,csv,argparse
from functools import lru_cache

TARGETS={'S8_GR':('O00217','Q9UBQ7'),'S8_HR':('O00217','O43390'),'S8_ACOT9':('O00217','Q9Y305'),
         'PRKCG_PDCD6':('P05129','O75340'),'PRKCG_S100B':('P05129','P04271'),
         'TMEM163_STMN2':('Q8TC26','Q93045'),'PHACTR1_DDB1':('Q9C0D0','Q16531'),'VGF_SCG2':('O15240','P13521')}
def data(root,download):
 a=book(root,2026,download);b=book(root,2025,download)
 try:
  ua,qa=temporal(a);ub,qb=second(b)
 finally:a.close();b.close()
 return (ua,qa),(ub,qb)
def subset(t,labels):
 u,q=t
 v=np.vstack([q[name] for name in labels])
 return {name for name,keep in zip(u,np.isfinite(v).all(axis=(0,1))) if keep}
def groups(root,download):
 t,s=data(root,download)
 com=sorted(subset(t,('AD','MCI')) & subset(s,('LOAD','Control')))
 assert len(com)==1407
 m=len(com)*(len(com)-1)
 pairs=[]
 for (u,z),a,b in [(t,'AD','MCI'),(s,'LOAD','Control')]:
  indices=[u.index(ac) for ac in com]
  x=z[a][:,:,indices].transpose(2,0,1).copy()
  y=z[b][:,:,indices].transpose(2,0,1).copy()
  assert np.isfinite(x).all() and np.isfinite(y).all()
  pairs.append((x,y))
 return com,pairs,m,t,s
@lru_cache(None)
def exact_U(n,m):
 # Integer coefficients of the Gaussian binomial polynomial. Independent from binary-word recurrence.
 if n>m:n,m=m,n
 z=[0]*(n*m+1);z[0]=1
 for k in range(1,n+1):
  for j in range(len(z)-1,m+k-1,-1):z[j]-=z[j-m-k]
  for j in range(k,len(z)):z[j]+=z[j-k]
 assert z==z[::-1] and sum(z)==math.comb(n+m,n)
 return np.asarray([sum(z[j:])/sum(z) for j in range(len(z))])
def test(x,y):
 # x = largest observed log ratio in the more affected group, y = smallest in reference group.
 n=x.shape[1];m=y.shape[1]
 a=x.var(axis=1,ddof=1)/n;b=y.var(axis=1,ddof=1)/m
 delta=x.mean(axis=1)-y.mean(axis=1)
 df=(a+b)**2/(a*a/(n-1)+b*b/(m-1))
 welch=special.stdtr(df,delta/np.sqrt(a+b))
 return delta,welch
def ranktest(x,y):
 n=x.shape[1];m=y.shape[1]
 total=np.zeros(len(x),dtype=np.int32)
 for j in range(n):total+=(x[:,j,None]<y).sum(axis=1,dtype=np.int32)
 return total,exact_U(n,m)[total]
@lru_cache(None)
def fisher(n,m):
 a=np.arange(n+1)[:,None];b=np.arange(m+1)[None,:]
 return stats.hypergeom.cdf(n-a,n+m,n-a+b,n)
def metrics(x,y,i,j):
 u=(x[i]-x[j]).max(axis=2);v=(y[i]-y[j]).min(axis=2)
 d,p=test(u,v)
 s=(u<0).sum(axis=1);r=(v>0).sum(axis=1)
 return u,v,d,p,s,r,fisher(u.shape[1],v.shape[1])[s,r]
def simplecheck(t,s,out):
 u,v=t
 for k in [0,1]:
  names=['AD','MCI'] if k==0 else ['AD','MCI','Control']
  wide=np.vstack([v[j][:,k] for j in names])
  complete=np.isfinite(wide).all(axis=0)
  for m in ['todo','completo']:
   z={j:np.nanstd(v[j][:,k] if m=='todo' else v[j][:,k,complete],axis=1,ddof=1) for j in names}
   for comp in [g for g in names if g!='MCI']:
    yes=z['MCI'];no=z[comp]
    score=stats.mannwhitneyu(yes,no,alternative='greater',method='exact').statistic
    out.append(['dispersion','placa' if k==0 else 'vecina',comp,m,int(complete.sum()) if m=='completo' else len(u),len(yes),len(no),f'{yes.mean():.7f}',f'{no.mean():.7f}',int(score),f'{score/len(yes)/len(no):.7f}'])
    if k==1 and comp=='AD' and m=='completo':assert score==1890
 if len(u)==3175:
  d=[v[tag][:,1] for tag in ['AD','MCI','Control']]
  mask=np.isfinite(np.vstack(d)).all(axis=0)
  a,b,c=[g[:,mask].mean(axis=0) for g in d]
  assert mask.sum()==2121 and ((b-a)*(b-c)>0).sum()==1698
def selected(t,s,m,out):
 for title,(left,right) in TARGETS.items():
  for (u,q),label,opponent in [(t,'AD','MCI'),(s,'LOAD','Control'),(s,'EOAD','Control'),(s,'DS','Control'),(s,'Total','Control'),(t,'AD','Control'),(t,'MCI','Control')]:
   i,j=u.index(left),u.index(right)
   def score(group):
    z=q[group][:,:,i]-q[group][:,:,j]
    return z[np.isfinite(z).all(axis=1)]
   a=score(label);b=score(opponent)
   x=a.max(axis=1);y=b.min(axis=1)
   cnt,p=ranktest(x[None,:],y[None,:])
   if (title,label,opponent)==('S8_GR','MCI','Control'):
    lo=100*np.expm1((a.min(axis=1).mean()-b.max(axis=1).mean())*np.log(2))
    assert 22.38<lo<22.40
    out.append(['extremo_inferior',title,label,opponent,f'{lo:.7f}'])
   welch=stats.ttest_ind(x,y,equal_var=False,alternative='less').pvalue
   n=len(a);r=len(b)
   if (label,opponent) in [('AD','MCI'),('LOAD','Control')]:
    p0=stats.mannwhitneyu(x,y,method='exact',alternative='less')
    if not np.any(x[:,None]==y):assert np.isclose(p[0],p0.pvalue,atol=1.e-23,rtol=1.e-9)
   out.append(['par',title,left,right,label,opponent,n,r,int((x<0).sum()),int((y>0).sum()),cnt[0],n*r,
    f'{cnt[0]/n/r:.8f}',f'{100*np.expm1((x.mean()-y.mean())*np.log(2)):.7f}',f'{welch:.7g}',f'{p[0]:.7g}'])
def scan(com,pairs,m):
 # Visit every ordered pair. Prune only if a threshold has become unreachable from the 2025 sample.
 count=0;ok1=[];ok2=[];best=[];rt=None;nf=0;fmin=1.;highest=0.
 cols=np.arange(len(com))
 for h in range(0,len(com),12):
  ii,jj=np.nonzero(cols[h:h+12,None]!=cols[None,:])
  ii+=h;count+=len(ii)
  u,v,d,p,a,b,f=metrics(*pairs[1],ii,jj)
  ux,vy,e,q,c,l,g=metrics(*pairs[0],ii,jj)
  indices=np.flatnonzero(np.maximum(p,q)*m<.05)
  for ix in indices:ok1.append((com[ii[ix]],com[jj[ix]],max(p[ix],q[ix])*m))
  smallest=np.minimum.reduce([a/20,b/20,c/53,l/36])
  j=int(smallest.argmax())
  if smallest[j]>highest:highest=smallest[j];rt=(com[ii[j]],com[jj[j]],int(c[j]),int(l[j]),int(a[j]),int(b[j]))
  fmin=min(fmin,np.maximum(f,g).min())
  u25,p25=ranktest(u,v)
  choices=(p25*m<.05)|(u25>=360)
  if not np.any(choices):continue
  u26,p26=ranktest(ux[choices],vy[choices])
  for k,ix in enumerate(np.flatnonzero(choices)):
   pmax=max(p25[ix],p26[k])*m;minauc=min(u25[ix]/400,u26[k]/1908)
   ac=(com[ii[ix]],com[jj[ix]])
   if pmax<.05:ok2.append(ac+(pmax,))
   if minauc>=.90:best.append(ac+(u26[k],u25[ix]))
 assert count==m==1978242
 assert {p[:2] for p in ok1}=={TARGETS['S8_GR'],TARGETS['S8_HR']}
 assert {p[:2] for p in ok2}=={TARGETS['S8_GR'],TARGETS['S8_ACOT9']}
 assert {p[:2] for p in best}=={TARGETS['PRKCG_PDCD6'],TARGETS['PRKCG_S100B']}
 assert fmin*m>.05 and rt[:2]==TARGETS['TMEM163_STMN2']
 out=[['orientaciones',count],['orden_minimo',*rt],['fisher_min',f'{fmin:.7g}']]
 for label,z in [('Welch_Bonf',ok1),('U_Bonf',ok2)]:
  for a,b,v in sorted(z):out.append([label,a,b,f'{v:.8g}'])
 for row in sorted(best):out.append(['U90',*row])
 return out
def main():
 a=argparse.ArgumentParser()
 a.add_argument('carpeta',type=Path);a.add_argument('--download',action='store_true');a.add_argument('--salida',default='mapas_independiente.tsv');a.add_argument('--breve',action='store_true')
 g=a.parse_args()
 com,pairs,m,t,s=groups(g.carpeta,g.download)
 out=[]
 simplecheck(t,s,out);selected(t,s,m,out)
 if not g.breve:
  v=scan(com,pairs,m)
  for r in v:print(*r)
  out+=v
 with open(g.salida,'w',encoding='utf-8',newline='') as h:csv.writer(h,delimiter='\t',lineterminator='\n').writerows(out)
if __name__=='__main__':main()
