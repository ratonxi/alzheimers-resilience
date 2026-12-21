"""Sensibilidad al desconocer qué cortes comparten animal.
No se infieren vínculos de individuos por el índice de una hoja de cálculo."""
from ck_funcion import *
AGE=[7,12,18]
REG=['corteza','hipocampo']
WIN={'ultimo10':(51,60),'primero10':(1,10),'11a20':(11,20),'21a30':(21,30),'31a40':(31,40),'41a50':(41,50),'ultimo5':(56,60),'ultimo15':(46,60),'primera_mitad':(1,30),'segunda_mitad':(31,60),'hora':(1,60)}
def curves(src):
 w=books(src)[1];a=read0(w,10,'Fig.6');b=read0(w,12,'Fig.7')
 for j,r in enumerate(REG):
  for i,t in enumerate(AGE):
   k=j*27;h=i*85
   assert str(t)+'mo' in a.iat[h,k]
   assert a.iat[h+1,k+1]=='VEH'and a.iat[h+1,k+13]=='CCK-4'
   z=a.iloc[h+2:h+83,k:k+25]
   assert a.iat[2+i,k+54]==t
   end=a.iloc[2+i,k+55:k+79].to_numpy(dtype=float).reshape(2,12)
   yield ('agudo',r,t),clean(z,12),end
  k=46+43*j
  assert b.iat[1,k+1]=='VEH'and b.iat[1,k+21]=='HT-267'
  z=b.iloc[2:83,k:k+41]
  end=b.iloc[86:,k+1:k+3].to_numpy(dtype=float).T
  yield ('prolongado',r,9),clean(z,20),end
def clean(z,m):
 time=z.iloc[:,0].to_numpy(float)
 assert np.array_equal(time,np.arange(-20,61))
 Y=z.iloc[:,1:].apply(pd.to_numeric,errors='coerce').to_numpy(float).reshape(-1,2,m)
 assert np.array_equal(np.isnan(Y),np.broadcast_to(((time>=-5)&(time<=0))[:,None,None],Y.shape))
 return Y
def means(y,term):
 t1,t2=WIN[term]
 return y[t1+20:t2+21].mean(axis=0)
@lru_cache(maxsize=8)
def signs(n):
 return np.array(list(itertools.product([-1.,1.],repeat=n)))
def distribution(u,x,mode):
 if mode=='distintos':
  return (2*pattern(len(x))-1)@np.r_[u,x]/len(x)
 if mode=='mismos':return signs(len(x))@(x-u)/len(x)
 raise ValueError(mode)
def sumdist(allcurves,mode):
 # Las salidas son diferencias en puntos de porcentaje de amplitud normalizada.
 t=np.array([0.])
 for a,b in allcurves:
  y=distribution(a,b,mode)
  t=(t[:,None]+y[None,:]).ravel()
 return t/len(allcurves)
def upper(z,obs):
 # Máximo de sumas parciales en cada estrato. Inventario de puntos de cambio de la envolvente.
 m=abs(obs)
 if m<1.e-9:return 1.,0.
 a=np.sort(np.abs(z))
 # Evitar restas de redondeo en la cota. Se redondea la magnitud hacia arriba.
 a+=1.e-10
 k=np.searchsorted(a,m-1.e-8)
 u=np.arange(len(a),0,-1).astype(float)
 s=np.cumsum(a[::-1],dtype=np.float64)[::-1]
 tb=np.r_[0.,a[:k]]
 vals=np.r_[s[0],s[:k]-u[:k]*a[:k]]/len(a)/(m-tb)
 j=np.argmin(vals)
 bound=float(min(1.,vals[j]+1.e-9))
 assert bound+1.e-8>=(a>=m).mean()
 return bound,float(tb[j])
def arrange(X,n=4):
 q=len(X[0])//n
 assert q*n==len(X[0])
 yy=np.sort(X,axis=1).reshape(2,n,q).mean(axis=2)
 return np.array([yy[0,::-1],yy[1]])
def natural(Y,n=4):
 return Y.reshape(2,n,-1).mean(axis=2)
def contrast(cases,mode):
 arg=sorted(cases)
 extreme=[arrange(cases[k]) for k in arg]
 plain=[natural(cases[k]) for k in arg]
 eff=np.mean([v.mean()-u.mean()for u,v in extreme])
 v=sumdist(extreme,mode);u=sumdist(plain,mode)
 hi,t=upper(v,eff)
 p0=(abs(v)>=abs(eff)-1.e-8).mean()
 p1=(abs(u)>=abs(eff)-1.e-8).mean()
 assert hi+1e-8>=max(p0,p1)
 e0=np.sqrt(sum(np.sum(np.var(z,axis=1,ddof=1))/len(z[0]) if mode=='distintos' else np.var(z[1]-z[0],ddof=1)/len(z[0])for z in extreme))/len(arg)
 return dict(hipotesis=mode,fases=len(cases),asignaciones=len(v),b=eff,p_orden=p1,p_extremos=p0,p_cota=hi,umbral=t,ee_max=e0)
def endpoint(values):
 # Para 4 animales hay 3 cortes cada uno. Para 6 hay 2×4 y 4×3.
 n=len(values[0]);assert n in [12,20]
 cc=[3]*4 if n==12 else [3,3,3,3,4,4]
 def extremes(d):
  dd=np.sort(d)
  vals=[]
  for sizes in sorted(set(itertools.permutations(cc))):
   vals.append([v.mean()for v in np.split(dd,np.cumsum(sizes)[:-1])])
  v=np.asarray(vals)
  return [v.mean(axis=1).min(),v.mean(axis=1).max(),v.std(axis=1,ddof=1).max()]
 x,y=map(extremes,values)
 lo=y[0]-x[1];hi=y[1]-x[0]
 m=len(cc)
 ee_max=np.sqrt((x[2]**2+y[2]**2)/m)
 amin=0 if lo*hi<=0 else min(abs(lo),abs(hi))
 c=stats.t.ppf(.975,m-1)*ee_max
 pt=2*stats.t.sf(amin/ee_max,m-1)
 return dict(animales_brazo=m,cortes_brazo=n,sd_max0=x[2],sd_max1=y[2],b_min=lo,b_max=hi,li_t=lo-c,ls_t=hi+c,p_limite_t=pt,ee_limite=ee_max)
def perm_controls(a,b):
 # Comprobar la dirección de la cota también en un espacio donde caben TODAS las particiones.
 def pairs(L):
  if not L:yield ();return
  i=L[0]
  for j in L[1:]:
   for w in pairs(tuple(k for k in L if k!=i and k!=j)):
    yield ((i,j),)+w
 def allpartition(d):
  p=np.array(list(pairs(tuple(range(6)))))
  z=np.asarray(d[:6])[p].mean(axis=2);assert len(z)==15
  return z
 g=[];z=np.vstack([a[:6],b[:6]]);obs=np.diff(z.mean(axis=1))[0]
 x=arrange(z,n=3)
 for mode in ['mismos','distintos']:
  hi,_=upper(distribution(*x,mode),obs)
  p=[]
  for v in allpartition(a):
   for t in allpartition(b):
    for w in (itertools.permutations(t) if mode=='mismos'else [t]):
     p.append((abs(distribution(v,np.asarray(w),mode))>=abs(obs)-1.e-8).mean())
  assert hi+1.e-8>=max(p)
  g.append(dict(hipotesis=mode,formas=len(p),min_p=min(p),max_p=max(p),limite=hi))
 return g
def run_curve(src,out):
 params=[];checks=[];ac={};alltab=[];totals=[];qt=[]
 for (tag,area,age),raw,end in curves(src):
  common=dict(modo=tag,area=area,mes=age)
  f=means(raw,'ultimo10')
  z=np.max(abs(f-end))
  norm=abs(raw[:15].mean(axis=0)-100)
  assert z<.001 and np.isfinite(norm).all()
  checks.append(dict(**common,cortes=f.size,diferencia_tabla=z,base_media=raw[:15].mean(),base_desvio_max=norm.max(),huecos=np.isnan(raw).sum()))
  if tag=='agudo':
   for rr in perm_controls(*f):qt.append(dict(**common,**rr))
  for term in WIN:
   mat=means(raw,term)
   vx=welch(*mat)
   full={k+'_cortes':v for k,v in vx.items()if k in ['n0','n1','media0','media1','p_t','b','li','ls']}
   params.append(dict(**common,ventana=term,**full,**endpoint(mat)))
   if tag=='agudo':
    ac.setdefault((area,term),{})[age]=mat
    for mode in ['distintos','mismos']:
     alltab.append(dict(**common,ventana=term,**contrast({age:mat},mode)))
 for (area,term),cases in ac.items():
  assert len(cases)==3
  for mode in ['distintos','mismos']:
   totals.append(dict(area=area,ventana=term,**contrast(cases,mode)))
 t=pd.DataFrame(totals)
 t['holm22']=t.groupby('hipotesis').p_cota.transform(holm)
 t['holm2']=t.groupby(['hipotesis','ventana']).p_cota.transform(holm)
 t['peor']=t.groupby(['area','ventana']).p_cota.transform('max')
 t['peor_holm22']=t.groupby('hipotesis').peor.transform(holm)
 t['peor_holm2']=t.groupby(['hipotesis','ventana']).peor.transform(holm)
 w=pd.DataFrame(alltab);w['holm6']=w.groupby(['ventana','hipotesis']).p_cota.transform(holm)
 for nm,a in [('senal',pd.DataFrame(params)),('por_edad',w),('tres_edades',t),('coincidencia',pd.DataFrame(checks)),('validacion',pd.DataFrame(qt))]:save(a,out,nm)
 return pd.DataFrame(params),w,t
if __name__=='__main__':
 p,w,t=run_curve(Path('fuentes'),Path('res'))
 print(t[t.ventana.isin(['ultimo10','hora'])][['area','ventana','hipotesis','b','p_orden','p_extremos','p_cota','peor_holm2','peor_holm22']].round(6).to_string(index=False))
 print(p[p.ventana=='ultimo10'][['area','mes','b_min','b_max','p_limite_t','p_t_cortes']].round(5).to_string(index=False))
