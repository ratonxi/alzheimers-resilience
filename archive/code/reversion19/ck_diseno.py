from ck_cotas import *
from fractions import Fraction
def dominating(arranged):
 w=np.sort(arranged.ravel());n=len(w)//2
 return w[:n],w[n:][::-1]
def pairings(L):
 if not L:yield ();return
 i=L[0]
 for j in L[1:]:
  for rest in pairings(tuple(k for k in L if k!=i and k!=j)):
   yield ((i,j),)+rest
def block_sensitivity(a,b):
 # 6 cortes por brazo, 3 ratones hipotéticos y 2 cortes por ratón.
 aa=np.asarray(list(pairings(tuple(range(6)))))
 assert aa.shape==(15,3,2)
 y=np.stack([a[:6],b[:6]])
 f=np.diff(y.mean(axis=1))[0]
 xy=y[:,aa].mean(axis=-1)
 w=np.stack([np.r_[i,j] for i in xy[0]for j in xy[1]])
 r=np.sort(w,axis=1)
 maxp=arrange(y,n=3)
 ext=np.sort(maxp.ravel())
 assert np.all(np.cumsum(r,axis=1)>=np.cumsum(ext)[None,:]-1.e-8)
 u,v=dominating(maxp)
 zz=distribution(u,v,'mismos')
 upper0,c=upper(zz,f)
 dif=w[:,aa[:,:,0]]-w[:,aa[:,:,1]]
 gaps=np.sort(np.abs(dif),axis=2)[:,:,::-1]
 gap0=np.abs(v-u)
 assert (np.cumsum(gaps,axis=2)<=np.cumsum(gap0)[None,None,:]+1.e-9).all()
 truth=np.abs(dif@signs(3).T/3.)
 pp=np.mean(truth>=abs(f)-1.e-9,axis=2)
 assert pp.max()<=upper0+1.e-7
 # Correspondencia exacta de asignación de 3 de 6 con el promedio sobre las 15 parejas posibles.
 assigned=np.sort(distribution(a[:3],b[:3],'distintos'))
 pairmatrix=np.r_[a[:3],b[:3]][aa]
 mixed=np.sort(((pairmatrix[:,:,0]-pairmatrix[:,:,1])@signs(3).T/3.).ravel())
 assert np.allclose(mixed,np.repeat(assigned,6))
 return dict(agrupaciones=w.shape[0],parejas=aa.shape[0],total=pp.size,max_p=pp.max(),min_p=pp.min(),p_limite=upper0,max_asignacion=np.max(abs(mixed-np.repeat(assigned,6))))
def exact_scaled(seq):
 # Control independiente de la envolvente para la última ventana en aritmética entera.
 # Las entradas de cada curva se conservan hasta 10⁻⁷. Verificar el efecto del redondeo.
 vv=[];num=0
 for a in seq:
  y=np.rint(a*1e7).astype(np.int64)
  z=np.sort(np.sort(y,axis=1).reshape(8,3).sum(axis=1))
  vv.extend((z[4:][::-1]-z[:4]).tolist())
  num+=int(y[1].sum()-y[0].sum())
 seq0=[0]
 for v in vv:seq0=[i+t*v for i in seq0 for t in (1,-1)]
 t=sorted(abs(i)for i in seq0)
 n=len(t)
 assert n==4096
 limit=abs(num);best=Fraction(1);total=sum(t)
 for i,u in enumerate([0]+t):
  if i>0:total-=u
  if u>=limit:break
  q=Fraction(total-u*(n-i),n*(limit-u))
  if q<best:best=q
 return int(best.numerator),int(best.denominator),float(best)
def run_design(src,out):
 tables={};checks=[]
 for (tag,area,age),raw,en in curves(src):
  if tag!='agudo':continue
  checks.append(dict(area=area,edad=age,**block_sensitivity(*means(raw,'ultimo10'))))
  for term in WIN:tables.setdefault((area,term),[]).append(means(raw,term))
 acc=[]
 for (r,term),y in tables.items():
  assert len(y)==3
  obs=np.mean([v[1].mean()-v[0].mean() for v in y])
  v=[dominating(arrange(t))for t in y]
  k=sumdist(v,'mismos')
  mx,t0=upper(k,obs)
  names={}
  if term=='ultimo10':
   p,q,calc=exact_scaled(y)
   assert abs(calc-mx)<1e-7
   names=dict(numerador_redondeo=p,denominador_redondeo=q,cota_redondeo=calc)
  acc.append(dict(area=r,ventana=term,b=obs,umbral=t0,p_limite=mx,**names))
 t=pd.DataFrame(acc)
 t['holm2']=t.groupby('ventana').p_limite.transform(holm)
 t['holm22']=holm(t.p_limite)
 save(t,out,'diseno');save(pd.DataFrame(checks),out,'diseno_prueba')
 return t
if __name__=='__main__':
 t=run_design(Path('fuentes'),Path('res'));print(t.loc[t.ventana.isin(['ultimo10','hora'])].to_string(index=False))
