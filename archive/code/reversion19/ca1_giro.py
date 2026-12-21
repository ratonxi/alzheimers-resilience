from ca1_mapas import *
from base import tab
def inversions(x): # exactas sin una matriz grande
 x=np.asarray(x);n=len(x)
 assert n<=28 and np.isfinite(x).all()
 def suma(a):
  t=np.array([0.])
  for z in a:t=np.r_[t+z,t-z]
  return t
 u=suma(x[:n//2]);v=suma(x[n//2:])
 return np.mean(np.abs(u[:,None]+v[None,:])>=abs(x.sum())-1.e-12)
def prueba(x):
 x=np.asarray(x);n=len(x)
 ss=x.std(ddof=1)/np.sqrt(n);q=stats.t.ppf(.975,n-1)*ss
 m=x.mean();ou=(x.sum()-x)/(n-1)
 return dict(n=n,media=m,li=m-q,ls=m+q,mediana=np.median(x),minimo=x.min(),maximo=x.max(),omite_min=ou.min(),omite_max=ou.max(),pos=int(np.sum(x>0)),
             p_media=inversions(x),p_signo=stats.binomtest(np.sum(x>0),n-np.sum(x==0)).pvalue if np.any(x) else 1.,p_t=stats.ttest_1samp(x,0).pvalue)
def prueba_larga(d,keys):
 r=pd.DataFrame([{'valor':k,**prueba(d[k])} for k in keys]);r['holm']=holm(r.p_media)
 return r
def particion(n,k=100,seed=15402):
 rng=np.random.default_rng(seed)
 M=np.zeros((k,n),bool)
 M[np.arange(k)[:,None],np.argsort(rng.random((k,n)),axis=1)[:,:n//2]]=True
 return np.vstack([M,~M])
def curvas(z,x,y): # z es la matriz de selección de las celdas que intervienen
 z=np.asarray(z,float);n=z.sum(1)
 assert len(x)==len(y)==z.shape[1] and np.min(n)>=2
 u=z@x;v=z@y
 return np.array([100*(z@np.sum(x*np.roll(y,i,axis=1),axis=1)-np.sum(u*np.roll(v,i,axis=1),axis=1)/n)/(n-1) for i in range(x.shape[1])]).T
def validacion(z,x,y=None):
 # El giro se elige con z; las identidades de prueba están en ~z.
 if y is None:y=x
 c=[curvas(z,x[i],x[j]) for i,j in ((0,1),(1,2),(0,2))]
 b=[curvas(~z,y[i],y[j]) for i,j in ((0,1),(1,2),(0,2))]
 g=[u.argmax(1) for u in c]
 approx=(g[0]+g[1])%x[0].shape[1]
 ans={}
 for k,t,q in zip(['12','23','13','comp'],g+[approx],b+[b[2]]):
  raw=q[:,0];s=q[np.arange(len(z)),t]
  ans['directo'+k]=raw.mean();ans['alineado'+k]=s.mean();ans['ganancia'+k]=(s-raw).mean()
  ans['cero'+k]=np.mean(t==0)
  ans['angulo'+k]=np.bincount(t,minlength=q.shape[1]).argmax()
  ans['masa'+k]=np.bincount(t).max()/len(s)
 ans['trans']=np.mean(approx==g[2])
 ans['ret']=ans['alineado13']-.5*(ans['alineado12']+ans['alineado23'])
 ans['ret_directo']=ans['directo13']-.5*(ans['directo12']+ans['directo23'])
 return ans
def harmon(x,y): # primer armónico, orientación relativa entre células
 assert x.shape==y.shape
 v=np.exp(2j*np.pi*np.arange(x.shape[1])/x.shape[1])
 a=(x-x.mean(0))@v;b=(y-y.mean(0))@v
 z=a*b.conj();n=len(z)
 return dict(direccion=180*np.angle(z.mean())/np.pi,amplitud=abs(z.mean())*100,real=z.mean().real*100,
      coherencia=(abs(z.sum())**2-np.vdot(z,z).real)*10000/(n*(n-1)))
def modos():
 return [('inicial',{}),('radial',dict(mode='rad')),('rumbo',dict(mode='radpath')),('cabeza',dict(mode='radhead')),('cuerpo',dict(mode='radbody')),('tiempo',dict(mode='time')),('marcha',dict(include='walk')),('calidad',dict(include='calidad')),('medio',dict(offset=1/16)),('dieciseis',dict(nsec=16)),('cuatro',dict(nsec=4))]
def mapas(a,fun=lambda v: {},**kw):
 return [coord(make(v,**kw,**fun(v)))[0] for v in a]
def main():
 d=tabla();out=[];alt=[];curs=[];hars=[]
 for ii,(animal,td) in enumerate(d.groupby('raton')):
  row=mkbase(td.iloc[0]);a=triplet(td)
  n=a[0]['n'];z=particion(n,seed=15402+ii)
  x=mapas(a)
  for i,j in ((0,1),(1,2),(0,2)):
   t=curvas(np.ones((1,n)),x[i],x[j])[0]
   assert abs(t[0]-sim(x[i],x[j]))<1e-10
   c0=dict(par=10*(i+1)+(j+1))
   curs.append(row|c0|{'g'+str(w):val for w,val in enumerate(t)})
   hars.append(row|c0|harmon(x[i],x[j]))
  out.append(row|validacion(z,x))
  for modo,kw in modos():
   w=mapas(a,**kw)
   r=validacion(z,w)
   alt.append(row|dict(modo=modo)|r)
  for k in ['center_x','center_y','snr']:
   v=a[0][k];mask=np.argsort(np.argsort(v))<n//2
   r=validacion(np.stack([mask,~mask]),x)
   alt.append(row|dict(modo='corte_'+k)|r)
  for th in [30,60,120,360]:
   u,w=[mapas(a,lambda v:{'extra':((v['t']//th)%2==j)}) for j in [0,1]]
   r=pd.DataFrame([validacion(z,u,w),validacion(z,w,u)]).mean().to_dict()
   alt.append(row|dict(modo='bloques_'+str(th))|r)
  for th in [30,60]:
   sets=[]
   for j in (0,1):
    q=[coord(make(v,extra=v['t']//th%2==j))[0] for v in a]
    sets.append(q)
   r=pd.DataFrame([validacion(z,u,w) for u,w in [(sets[0],sets[1]),(sets[1],sets[0])]]).mean().to_dict()
   assert np.isclose(r['alineado13'],next(y['alineado13'] for y in alt if y['raton']==animal and y['modo']=='bloques_'+str(th)))
 save(out,'ca1_giros');save(alt,'ca1_giro_alt');save(curs,'ca1_angular');save(hars,'ca1_relacion')
 p=pd.DataFrame(out)
 t=prueba_larga(p,['alineado13','ganancia13','alineadocomp','gananciacomp'])
 save(t,'ca1_giro_prueba')
 print(t.round(5).to_string(index=False),flush=True)
 a=pd.DataFrame(alt);u=[];co=[]
 for modo,v in a.groupby('modo'):
  for key in ['alineado13','ganancia13','alineadocomp','gananciacomp','alineado12','alineado23']:
   u.append(dict(modo=modo,valor=key,**prueba(v[key])))
  for key in ['alineado13','ganancia13','ret','alineadocomp']:
   co.extend(dict(modo=modo,**s) for s in contrast(v,key))
 save(u,'ca1_giro_sens');save(co,'ca1_giro_inter')
 print(p.groupby(['ad','mk'])[['directo13','alineado13','alineadocomp','ganancia13','ret','ret_directo']].mean().round(4).to_string())
if __name__=='__main__':main()
