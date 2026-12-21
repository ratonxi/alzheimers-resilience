"""Associations between held-out C(t) and cross-day spatial maps. Use of C does not recover electrical spike trains."""
from c74_silencio import *
from scipy.fft import rfft,irfft
def center(a,c=None):
 if c is None:return a-a.mean(0)
 b=csr_matrix((np.ones(len(c)),(c,np.arange(len(c)))),shape=(6,len(c)))
 d=np.maximum(1,np.bincount(c,minlength=6))
 return a-((b@a)/d[:,None])[c]
def normalize(a):
 norm=np.linalg.norm(a,axis=0)
 return a/np.maximum(norm,1.e-12)[None,:],norm>1.e-12
def partial(a,b):
 w=(a*b).sum(0)/np.maximum((b*b).sum(0),1.e-15)
 return normalize(a-b*w[None,:])
def strata(z):
 return np.digitize(z['speed'],[2,5])*2+(z['r']>=.8)
def decoder(z,t):
 h=tabulate(ofseries(z));m,n=model(h)
 g=m/(m@t['zone'].mean(0))[:,None]
 f=np.log2(1+.1*(g-1));M=neighbors(n)
 x=t['zone']@f.T
 return x,M,n>0
def corr(P,Q):
 # time lags positive for calcium after position, circular with constant support
 v=irfft(rfft(P,axis=0).conj()*rfft(Q,axis=0),axis=0,n=len(P))
 assert np.allclose(v[0],(P*Q).sum(0))and np.allclose(v[1],(P*np.roll(Q,-1,axis=0)).sum(0))
 return v
def pair_stats(x0,z,tag,full=True):
 y0=z['trace'].astype(float);g=strata(z)
 raw,other,valid=x0
 y,b=normalize(center(y0,g));pop=y.sum(1,keepdims=True)-y
 y2,b2=partial(y,pop)
 tests={}
 x,m=normalize(center(raw,g))
 x2=(other@x.T).T
 v=valid&m&b
 for typ,Y,ok in [('cond',y,v),('limpia',y2,v&b2)]:
  real=corr(x,Y);oth=corr(x2,Y)
  tests[typ]=(real,oth,ok)
 if full:
  f,d=normalize(center(raw));a,c=normalize(center(y0))
  tests['bruta']=(corr(f,a),corr((other@f.T).T,a),valid&d&c)
 return tests
def metric(mask,real,ctrl):
 if not mask.sum():return []
 a=real[:,mask].mean(1);b=ctrl[:,mask].mean(1)
 d=a-b;out0=[]
 u=np.arange(len(d))
 shifts=(u>=120)&(u<=len(u)-120)
 for tag,v in [('propia',a),('otras',b),('ventaja',d)]:
  p=v[shifts];r=v[0]
  out0.append(dict(medida=tag,n=int(mask.sum()),corr=r,previa=v[-1],posterior=v[1],control=p.mean(),dif=r-p.mean(),
                 p_mas=(1+sum(p>=r-1.e-12))/(1+len(p)),sd=p.std(),media_corta=v[[0,1,2,3]].mean()))
 return out0
def run():
 rr=[]
 for meta,g,tr,ii in trace_groups():
  y=number(g)[g[0]['accepted']];m=subsets(y)
  for dst in range(3):
   a,b=[j for j in range(3)if j!=dst]
   results={}
   for src in (a,b):
    v=decoder(g[src],tr[dst])
    results[str(src+1)]=pair_stats(v,tr[dst],src,dst==1)
   results['ambos']={k:((x[0]+y[0])*.5,(x[1]+y[1])*.5,x[2]&y[2])for k,x in results[str(a+1)].items()for y in [results[str(b+1)][k]]}
   for h,z0 in results.items():
    for how,(real,ctrl,ok)in z0.items():
     for key in ['cero','cinco','tres','tres15','escasa','quinto','n011','n110']:
      mask=m[key]&ok
      if not mask.any():continue
      for row in metric(mask,real,ctrl):
       rr.append(dict(**meta,destino=dst+1,origen=h,modelo=how,seleccion=key,**row))
  print('Correlaciones',meta['animal']+1,flush=True)
 a=pd.DataFrame(rr);private(a,'correlacion');summary(a)
def summary(a):
 rows=[]
 for key,y in a.groupby(['destino','origen','modelo','seleccion','medida']):
  t=dict(zip(['destino','origen','modelo','seleccion','medida'],key,strict=True))
  main=t['destino']==2 and t['seleccion']in ('cero','tres','escasa')and t['origen']=='ambos'and t['modelo']in('cond','limpia')and t['medida']!='otras'
  for k in ['corr','previa','posterior','control','dif','media_corta']:
   rows.append(dict(**t,valor=k,n=y.n.sum(),cola05=sum(y.p_mas<=.05),**fit(y[k],main and k=='corr')))
 r=pd.DataFrame(rows);ix=r.p_signos.notna()
 r.loc[ix,'holm']=holm(r.loc[ix,'p_signos']);out(r,'traza_lugar')
 print(r[ix][['modelo','seleccion','medida','n','n_animales','media','li','ls','positivos','cola05','p_signos','holm']].round(5).to_string(index=False),flush=True)
 p=a.query("destino==2 and origen=='ambos'and seleccion in ('cero','tres','escasa')and modelo in ('cond','limpia')").rename(columns={'medida':'lectura'})
 out(present(p,['modelo','seleccion','lectura'],['corr','dif'],['n']),'traza_grupos')
if __name__=='__main__':run()
