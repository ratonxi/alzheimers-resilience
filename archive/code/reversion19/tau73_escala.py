"""What numerical transforms are consistent with the precision of deposited observations?"""
from tau73_solapa import *
from fractions import Fraction
def zeros(x):
 p=max(float(x),1.e-12)
 return p
def min_den(y,lo,hi):
 if not lo<y<hi:raise AssertionError((y,lo,hi))
 u=1
 while True:
  r=Fraction(float(y)).limit_denominator(u)
  if lo<=float(r)<=hi:break
  u*=2;assert u<1.e9
 # Is there a rational number in [lo,hi] with denominator <=u? Closest to the midpoint, not to the transformed value.
 m=Fraction(float((lo+hi)*.5))
 d=0
 while u>d+1:
  mid=(u+d)//2;r=m.limit_denominator(mid)
  if lo<=float(r)<=hi:u=mid
  else:d=mid
 return u
def check_transform(v,area,stage,dec,full=True):
 v=v[v>0];vv=np.round(v,dec)
 tol=.50001*10**(-dec)
 t=[]
 for tag,fn in [('directo',lambda x:x),('cuadrado',lambda x:x*x),('cubico',lambda x:x**3),('seno2',lambda x:np.sin(x)**2),('expm1',np.expm1)]:
  a=fn(vv);lo=fn(vv-tol);hi=fn(vv+tol)
  n=np.rint(1/a);single=(n>=1)&(1/n>=lo)&(1/n<=hi)
  below=a<=1
  if full:
   den=np.array([min_den(z,l,u)for z,l,u in zip(a,lo,hi)])
   if tag in ('directo','cuadrado'):
    # Independent exhaustive integer search for denominators up to 1000.
    k=np.arange(1,1001)
    ok=np.ceil(lo[:,None]*k)<=np.floor(hi[:,None]*k)
    first=np.where(ok.any(1),ok.argmax(1)+1,1001)
    assert np.array_equal(first,np.minimum(den,1001))
  else:den=np.repeat(0,len(vv))
  t.append(dict(area=area,periodo=stage,decimales=dec,escala=tag,n=len(vv),en_rango=sum(below),
     numerador_uno=sum(single),distintos_1=len(np.unique(n[single])),menores_100=sum(den<=100),menores_1000=sum(den<=1000),mediana=np.median(den),p90=np.quantile(den,.9),maximo=max(den)))
 return t
def check_order(d):
 out0=[]
 for area,panel in [('sup','left'),('prof','middle'),('ca1','right')]:
  u,labels,xx=raw(F,'S2','S2K_'+panel)
  z=u.astype(float).to_numpy();assert np.array_equal(z[:,0],np.arange(4,13))
  for j,stage in enumerate(('WT','antes')):
   v,q=d[area,stage];mu,err,n=z[6,1+3*j:4+3*j]
   assert n==len(v)
   opts,r=feasible(q,len(v),sum(v==0),5.001e-7)
   ss=[]
   if r is not None:
    for den in r:
     for o in possible_orders(v,den):
      vv=np.split(v,den[list(o),0].cumsum()[:-1])
      g=np.array([t.mean()for t in vv])
      ss.append((g.mean(),g.std(ddof=1),stats.sem(g),np.mean([np.mean(t*t)for t in vv])))
   info=dict(area=area,periodo=stage,n=n,nratones=len(q),deposito=mu,barras=err,agrupado=v.mean(),sem_celda=stats.sem(v),
           sd_celda=v.std(ddof=1),opciones=opts,bloques=len(ss) if r is not None else -1)
   if len(ss):
    a,b,c,e=np.array(ss).T
    info.update(minima=a.min(),maxima=a.max(),dif_min=abs(a-mu).min(),dif_sd=abs(b-err).min(),dif_se=abs(c-err).min(),
         encajan_m_y_sd=sum((abs(a-mu)<2.e-6)&(abs(b-err)<2.e-6)),encajan_m_y_se=sum((abs(a-mu)<2.e-6)&(abs(c-err)<2.e-6)),
         dif_cuadrado=abs(e-mu).min())
   out0.append(info)
 out(out0,'elli_10ms')
 print(pd.DataFrame(out0).round(7).to_string(index=False),flush=True)
def compare(d):
 rows=[];ranges=[];gaps=[]
 for area in ('sup','ca1'):
  for deg in [1,2]:
   orig,xx=summary_arrays(d,area,'antes')
   post,yy=summary_arrays(d,area,'tras')
   val={};cut={}
   for stage,vec,n in [('antes',orig,xx),('tras',post,yy)]:
    w=vec**deg
    rt=n[:,0]-n[:,1]
    pos=w[w>0];pr=len(pos)/len(w);avg=w.mean()
    assert abs(avg-pr*pos.mean())<1.e-10
    val[stage]=np.array([pr,pos.mean(),avg])
    for label,q in [('todas',n[:,0]),('positivas',rt)]:
     weights=np.repeat(1./q,rt)/len(q)
     z=np.sort(pos)
     low=z@np.sort(weights)[::-1];high=z@np.sort(weights)
     contig=[]
     for order in possible_orders(w,n):
      score=sum(float(gr.sum())/q[j]for j,gr in zip(order,np.split(w,n[list(order),0].cumsum()[:-1])))/len(q)
      contig.append(score)
     cut[stage,label]=np.array([low,high,min(contig),max(contig)])
   pa,a,xa=val['antes'];pb,b,xb=val['tras'];delta=xb-xa
   v=(pb-pa)*(a+b)/2;r=(b-a)*(pa+pb)/2
   rows.append(dict(area=area,potencia=deg,antes=xa,tras=xb,activa_antes=a,activa_tras=b,delta=delta,cobertura=v,condicional=r,
         peso_cobertura=v/delta,peso_log=math.log(pb/pa)/math.log(xb/xa),media_WT=(d[area,'WT'][0]**deg).mean()))
   for name in ['todas','positivas']:
    q=cut['tras',name]-cut['antes',name][[1,0,3,2]]
    ranges.append(dict(area=area,potencia=deg,tipo=name,minimo=q[0],maximo=q[1],bloques_min=q[2],bloques_max=q[3]))
    lower=np.sort((orig if name=='todas'else orig[orig>0])**deg)
    upper=np.sort((post if name=='todas'else post[post>0])**deg)
    best=lower[-len(upper):]
    gaps.append(dict(area=area,potencia=deg,tipo=name,pre=lower.mean(),tras=upper.mean(),recorte=best.mean(),exceso=upper.mean()-best.mean()))
 out(rows,'elli_escalas');out(ranges,'elli_escalas_limites');out(gaps,'elli_escalas_recorte')
 print(pd.DataFrame(rows).round(6).to_string(index=False))
def run():
 d=groups()
 t=[]
 for (a,e),(v,q) in d.items():
  if e=='base2':continue
  t+=check_transform(v,a,e,6)
  if e=='WT':t+=check_transform(v,a,e,9)
 out(t,'elli_precision')
 z=pd.DataFrame(t)
 print(z[z.escala.isin(['directo','cuadrado'])].round(1).to_string(index=False),flush=True)
 check_order(d);compare(d)
if __name__=='__main__':run()
