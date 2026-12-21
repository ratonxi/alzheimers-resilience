from ca1_giro import *
from scipy.linalg import solve
import time
def area(v,seg=1.,campo='con',lag=0.,ref='sector',extra=None):
 t=v['t']
 sec=np.floor(t/seg).astype(int);m=len(t)
 ct=np.bincount(sec)
 ok=v['dentro']&np.isfinite(v['speed'])&np.isfinite(v['xy']).all(1)&np.isfinite(v['head'])
 def avg(z):return np.bincount(sec,weights=np.nan_to_num(z)*ok)/np.maximum(1,np.bincount(sec,weights=ok))
 b=np.flatnonzero((ct>=.85*np.median(ct))&(avg(ok)>.5)&(np.bincount(sec,weights=ok)>=.8*ct))
 tm=avg(t)[b];p=np.c_[avg(v['xy'][:,0]),avg(v['xy'][:,1])][b]-v['centro']
 vel=avg(v['speed'])[b];dist=np.linalg.norm(p,axis=1)
 th=np.arctan2(p[:,1],p[:,0])
 head=np.arctan2(avg(np.sin(v['head']))[b],avg(np.cos(v['head']))[b])
 x0=np.interp(tm+seg/2,t,v['xy'][:,0])-np.interp(tm-seg/2,t,v['xy'][:,0])
 y0=np.interp(tm+seg/2,t,v['xy'][:,1])-np.interp(tm-seg/2,t,v['xy'][:,1])
 rumbo=np.arctan2(y0,x0)
 ang=(np.exp(th*1j))
 S=np.digitize(vel,[2,6,12]);B=np.digitize(dist,[22,40])
 def hh(z,n=8):return np.floor((z/(2*np.pi)%1)*n).astype(int).clip(0,n-1)
 U=hh(rumbo);H=hh(head)
 Q=S*24+B*8+U
 def dummy(a,count):return np.eye(count)[a]
 if campo=='sin':Z=np.ones((len(b),1))
 elif campo=='vel':Z=dummy(S,4)
 elif campo=='simple':Z=np.hstack([dummy(S,4),dummy(B,3),dummy(U,8)])
 elif campo=='cabeza':Z=np.hstack([dummy(S,4),dummy(B,3),dummy(U,8),dummy(H,8),dummy(Q,96),dummy(B*8+H,24),dummy(S*8+H,32)])
 else:Z=np.hstack([dummy(S,4),dummy(B,3),dummy(U,8),dummy(Q,96)])
 ix=np.floor((t[v['fr']]-lag)/seg).astype(int);a=(ix>=0)&(ix<len(ct))&ok[v['fr']]
 nr=v['n']
 x=np.sqrt(np.bincount(ix[a]*nr+v['ne'][a],minlength=len(ct)*nr).reshape(len(ct),nr)[b])
 return dict(X=x,Y=np.column_stack([ang.real,ang.imag]),t=tm,Z=Z,Q=Q,vel=vel,dist=dist,theta=th,sector=hh(th))
def pick(w,mask):return {k:v[mask] for k,v in w.items()}
def center0(a):return a-a.mean(0)
def cr(A,B):
 x=center0(A);y=center0(B)
 return (x*y).sum()/max(1.e-14,np.sqrt((x*x).sum()*(y*y).sum()))
def blockrotate(X,Y):
 x=center0(X);y=center0(Y)
 a=np.dot(x[:,0],y[:,0])+np.dot(x[:,1],y[:,1])
 b=np.dot(x[:,0],y[:,1])-np.dot(x[:,1],y[:,0])
 return np.array([[a,b],[-b,a]])/max(1.e-14,np.hypot(a,b))
def proj(a,b,r):
 u=a.mean(0)
 w=a-u
 return solve(w.T@w+np.eye(w.shape[1])*r,w.T@b,assume_a='pos')
def fit(t,u,lam=1.):
 # Con modelo lineal de movimiento entrenado SOLO en t.
 zc=t['Z'].shape[1]
 common=max(zc,u['Z'].shape[1])
 Z=np.pad(t['Z'],((0,0),(0,common-zc)))
 Z2=np.pad(u['Z'],((0,0),(0,common-u['Z'].shape[1])))
 zmean=Z.mean(0);Z=Z-zmean;Z2=Z2-zmean
 Y=np.c_[t['Y'],t['X']]
 c=Y.mean(0)
 b=proj(Z,Y,6.)
 f=Y-c-Z@b
 tx=f[:,2:];scale=np.maximum(.10,np.sqrt((tx*tx).mean(0)))
 X=tx/scale
 beta=proj(X,f[:,:2],lam*X.shape[1])
 z=Z2@b+c
 pred=(u['X']-z[:,2:])/scale@beta
 return pred,u['Y']-z[:,:2],z[:,:2],(beta/scale[:,None]),z[:,2:]
def fold(t,gap=10,nparts=4):
 end=t[-1]+.5;fr=np.arange(nparts+1)*end/nparts
 for a,b in zip(fr[:-1],fr[1:]):
  r=(t>=a)&(t<b)
  train=(t<=a-gap)|(t>=b+gap)
  assert not np.any(r&train) and r.any() and train.any()
  yield train,r
def partial(p,r,g):
 # Métrica de evaluación adicional. Centrado de las dos variables dentro de los estratos del conjunto de evaluación.
 b=np.bincount(g)
 def demean(x):
  return x-np.column_stack([np.bincount(g,weights=y)/np.maximum(b,1) for y in x.T])[g]
 return cr(demean(p),demean(r))
def evaluate(p,r,y,z,g,sector):
 delta=np.mean(np.sum(r*r,axis=1))-np.mean(np.sum((p-r)**2,axis=1))
 idx=np.unique(sector)
 balanced=np.mean([np.mean(np.einsum('ij,ij->i',p[sector==j],r[sector==j])) for j in idx])
 return dict(cos=cr(p,r),mejora=delta,cov_bal=balanced,cond=partial(p,y,g),angular=cr(y,p+z),base=cr(y,z))
def session(tr,te,lam=1.,gap=10,nparts=4):
 direct,y,z,B,E=fit(tr,te,lam)
 cal=np.zeros_like(direct);nw=np.zeros_like(direct);ny=np.zeros_like(y);nz=np.zeros_like(z)
 hits=np.zeros(len(y));rots=[]
 for i,j in fold(te['t'],gap,nparts):
  rot=blockrotate(direct[i],y[i]);rots.append(np.arctan2(rot[0,1],rot[0,0])*180/np.pi)
  cal[j]=direct[j]@rot
  nw[j],ny[j],nz[j],_,_=fit(pick(te,i),pick(te,j),lam)
  hits[j]+=1
 assert np.all(hits==1)
 res={}
 for name,p,r,m in [('directo',direct,y,z),('calibrado',cal,y,z),('nuevo',nw,ny,nz)]:
  st=evaluate(p,r,te['Y'],m,te['Q'],te['sector'])
  for k,v in st.items():res[name if k=='cos' else name+'_'+k]=v
 for key in ['','_cond','_mejora','_angular','_cov_bal']:
  res['gana'+key]=res['calibrado'+key]-res['directo'+key]
  res['ventaja'+key]=res['nuevo'+key]-res['calibrado'+key]
 res['n']=len(y);res['consenso']=np.abs(np.exp(1j*np.radians(rots)).mean())
 res['angulo']=np.degrees(np.angle(np.exp(1j*np.radians(rots)).mean()))
 for secs in [30,60,120,240,360]:
  i=te['t']<secs;j=te['t']>max(secs+gap,370.)
  if not np.any(j):continue
  M=blockrotate(direct[i],y[i])
  res['inicio'+str(secs)]=cr(direct[j]@M,y[j])
  if secs==360:
   res['sin_giro_final']=cr(direct[j],y[j])
   pt,rt,*_=fit(pick(te,i),pick(te,j),lam)
   res['nuevo_final']=cr(pt,rt)
 return res
def assemble(a,k):
 # Fijar columnas de los indicadores entre sesiones, incluso sin observaciones de una categoría.
 p=[area(v,**k) for v in a]
 return p
def run():
 d=tabla();start=time.time();res=[];extra=[];inter=[]
 for ii,(animal,td) in enumerate(d.groupby('raton')):
  row=mkbase(td.iloc[0]);a=triplet(td)
  for modo,kwa in [('inicial',{}),('sin',{'campo':'sin'}),('vel',{'campo':'vel'}),('simple',{'campo':'simple'}),('cabeza',{'campo':'cabeza'}),('medio',{'seg':.5}),('dos',{'seg':2.}),('tres',{'seg':3.}),('retraso',{'lag':.5}),('anticipa',{'lag':-.5})]:
   w=assemble(a,kwa)
   for i,j in ([(0,2),(0,1),(1,2),(2,0),(1,0),(2,1)] if modo=='inicial' else [(0,2),(0,1),(1,2)]):
    out=session(w[i],w[j])
    res.append(row|dict(modo=modo,par=10*(i+1)+(j+1))|out)
   if modo=='inicial':
    for name,l,g,f in [('poca',.1,10,4),('alta',10.,10,4),('distante',1.,60,4),('medio_dia',1.,10,2),('doce_bloques',1.,10,12)]:
     res.append(row|dict(modo=name,par=13)|session(w[0],w[2],lam=l,gap=g,nparts=f))
  print(ii,round(time.time()-start,1),flush=True)
 t=pd.DataFrame(res)
 save(t,'ca1_lectura')
 df=t.query("modo=='inicial' and par==13")
 h=prueba_larga(df,['directo','calibrado','gana','ventaja'])
 save(h,'ca1_lectura_prueba')
 print(h.round(5).to_string(index=False),flush=True)
 for (modo,par),s in t.groupby(['modo','par']):
  for key in ['directo','calibrado','nuevo','gana','ventaja','directo_cond','calibrado_cond','nuevo_cond','directo_mejora','calibrado_mejora','nuevo_mejora','inicio30','inicio60','inicio120','inicio240','inicio360','nuevo_final','sin_giro_final']:
   x=s[key].to_numpy();b=stats.ttest_1samp(x,0);ci=b.confidence_interval()
   extra.append(dict(modo=modo,par=par,metrica=key,media=x.mean(),mediana=np.median(x),pos=int((x>0).sum()),li=ci.low,ls=ci.high,p=b.pvalue))
  if modo=='inicial':
   for key in ['directo','calibrado','nuevo','gana','ventaja','consenso']:
    inter.extend(dict(par=par,**q) for q in contrast(s,key))
 save(extra,'ca1_lectura_alt');save(inter,'ca1_lectura_inter')
if __name__=='__main__':run()
