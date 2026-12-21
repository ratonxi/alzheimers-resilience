"""Relectura de medidas de CCK, memoria y plasticidad, suplementos de 2026.
La inferencia experimental se restringe al modelo animal."""
from pathlib import Path
from functools import lru_cache
import numpy as np,pandas as pd,itertools,math
from python_calamine import CalamineWorkbook
from scipy import stats
from vf_comun import holm,bh
A='PMC12960918__10571_2026_1689_MOESM2_ESM.xlsx'
B='PMC12960918__10571_2026_1689_MOESM3_ESM.xlsx'
def save(t,out,name):
 t.to_csv(out/('ck_'+name+'.tsv'),sep='\t',float_format='%.12g',index=False,lineterminator='\n')
def books(src):
 return [CalamineWorkbook.from_path(str(src/name))for name in [A,B]]
def read0(w,j,name):
 assert w.sheet_names[j]==name
 return pd.DataFrame(w.get_sheet_by_index(j).to_python())
def welch(u,x):
 # Primer grupo de referencia, efecto del segundo menos el primero.
 n,m=len(u),len(x)
 r=stats.ttest_ind(x,u,equal_var=False)
 v=r.confidence_interval()
 a=np.mean(x)-np.mean(u)
 return dict(n0=n,n1=m,media0=np.mean(u),media1=np.mean(x),sd0=np.std(u,ddof=1),sd1=np.std(x,ddof=1),b=a,li=v.low,ls=v.high,p_t=r.pvalue,gl=r.df)
@lru_cache(maxsize=8)
def pattern(n,balanced=False):
 if balanced:
  assert n%2==0
  half=pattern(n//2)
  N=len(half)
  table1=np.repeat(half,N,axis=0);table2=np.tile(half,(N,1))
  w=np.column_stack([table1[:,:n//2],table2[:,:n//2],table1[:,n//2:],table2[:,n//2:]])
 else:
  assert n<=10
  N=math.comb(2*n,n)
  z=np.fromiter(itertools.chain.from_iterable(itertools.combinations(range(2*n),n)),dtype=np.int16,count=N*n).reshape(N,n)
  w=np.zeros((N,2*n))
  np.put_along_axis(w,z,1.,axis=1)
 assert w[0,:n].sum()==n and w[-1,n:].sum()==n
 return w
def exact(u,x,balanced=False):
 assert len(x)==len(u)
 n=len(x);y=np.r_[u,x];y=y-y.mean()
 w=pattern(n,balanced)
 f=w@y
 assert abs(2*f[-1]/n-x.mean()+u.mean())<1.e-8
 a=int(np.sum(abs(f)>=abs(f[-1])-1e-9))
 return {'cambios':len(f),'extremos':a,'p_exacta':a/len(f)}
def beforeafter(base,y):
 # Ajustar a línea de base en el mismo animal. Asignación 10 y 10.
 t=pattern(base.shape[1])
 v=base.ravel();z=y.ravel()
 M=np.c_[np.ones(len(v)),v]
 R=np.eye(len(v))-M@np.linalg.pinv(M)
 res=t@R
 nr=np.linalg.norm(res,axis=1)
 assert nr.min()>1e-6
 scores=(res@z)/nr
 b=scores[-1]/nr[-1]
 design=np.c_[M,t[-1]]
 pin=np.linalg.pinv(design);cof=pin@z
 err=z-design@cof
 keep=1.-(design*pin.T).sum(axis=1)
 ee=np.linalg.norm(pin[-1]*err/keep)
 assert abs(b-cof[-1])<1e-9
 delta_p=stats.t.ppf(.975,len(v)-3)*ee
 return dict(b=b,li=b-delta_p,ls=b+delta_p,p_robusta=2*stats.t.sf(abs(b)/ee,len(v)-3),p_exacta=(abs(scores)>=abs(scores[-1])-1.e-9).mean(),min_omite=np.min(b-pin[-1]*err/keep),max_omite=np.max(b-pin[-1]*err/keep))
def bounds_change(pre,after):
 # Ordenar en la misma dirección minimiza la varianza de diferencias. Orden opuesto la maximiza.
 g=np.sort(pre,axis=1);h=np.sort(after,axis=1)
 chang=after-pre
 worst=h-g[:,::-1];best=h-g
 v=welch(*worst)
 # gl mínimo para dos muestras de 10 independientes con varianzas desconocidas.
 se=np.linalg.norm(np.std(worst,axis=1,ddof=1))/np.sqrt(10.)
 p=2*stats.t.sf(abs(v['b'])/se,9)
 dt=stats.t.ppf(.975,9)*se
 return dict(min_sd0=best[0].std(ddof=1),max_sd0=worst[0].std(ddof=1),min_sd1=best[1].std(ddof=1),max_sd1=worst[1].std(ddof=1),p_cota_t=p,li_cota_t=v['b']-dt,ls_cota_t=v['b']+dt,**{'ajuste_'+k:dt for k,dt in beforeafter(pre,after).items()})
def series(x,r,c=24):
 return x.iloc[r,c:c+20].to_numpy(dtype=float).reshape(2,10)
def measure(d,sex=False):
 v=welch(*d)
 u=exact(*d)
 t=exact(*d,True) if sex else {}
 return dict(**v,**u,**{k+'_sexo':s for k,s in t.items()},p_rango=stats.mannwhitneyu(*d).pvalue)
def behavior(src,out):
 stat,w=books(src)
 g=read0(w,8,'Fig.5');s=read0(w,9,'Supp Fig.6')
 h=read0(w,12,'Fig.7')
 a=[];b=[];c=[];tr=[];cl=[];sens=[]
 for term,p0,p1,p2 in [('reconocimiento',10,8,7),('lugar',2,2,2)]:
  for i,age in enumerate([2,5,7,12,18]):
   assert g.iat[p0+i,0]==age
   full=series(g,p0+i,1)
   sex=series(s,p0+i,1).reshape(4,5)[[0,2,1,3]].reshape(2,10)
   assert np.allclose(full,sex)
   a.append(dict(prueba=term,mes=age,**measure(full,True)))
   if age>=7:
    ii=i-2
    assert g.iat[p1+ii,23]==age
    mm=series(g,p1+ii)
    q=series(s,p1+ii,70).reshape(4,5)[[0,2,1,3]].reshape(2,10)
    assert np.allclose(q,mm)
    c.append(dict(prueba=term,mes=age,**measure(mm,True)))
    for label,sl in [('m',slice(5)),('h',slice(5,None))]:
     tr.append(dict(prueba=term,mes=age,sexo=label,**measure(mm[:,sl])))
    # Comparación descriptiva, distinta tanda de animales.
    cl.append(dict(prueba=term,mes=age,wt=full[0].mean(),ad=full[1].mean(),veh=mm[0].mean(),con=mm[1].mean(),dif_con_wt=mm[1].mean()-full[0].mean(),dif_veh_ad=mm[0].mean()-full[1].mean()))
  assert h.iat[p2,23]=='Before treatment'and h.iat[p2+1,23]=='After treatment'
  pre=series(h,p2);aft=series(h,p2+1)
  gap=aft-pre
  F=stats.ttest_ind(*gap,equal_var=True).statistic**2
  assert abs(F-({'reconocimiento':18.20,'lugar':2.649}[term]))<.006
  for when,arr in [('inicio',pre),('final',aft),('diferencia',gap)]:
   b.append(dict(prueba=term,momento=when,**measure(arr)))
  sens.append(dict(prueba=term,F=F,F_tabla={'reconocimiento':18.20,'lugar':2.649}[term],mejoran0=(gap[0]>0).sum(),mejoran1=(gap[1]>0).sum(),**bounds_change(pre,aft)))
 mov=[]
 for key,j in [('distancia',0),('velocidad',10),('centro',20)]:
  Y=h.iloc[2+j:9+j,1:21].to_numpy(float).reshape(7,2,10)
  assert np.isfinite(Y).all()
  for key2,V in [('inicio',Y[0]),('final',Y[-1]),('media',Y.mean(axis=0)),('diferencia',Y[-1]-Y[0])]:
   mov.append(dict(prueba=key,momento=key2,**measure(V)))
 ax=[]
 for key,j in [('entrenamiento',92),('prueba',115)]:
  # Conservar la edad realmente indicada en la hoja S6E y S6F.
  for i in [2,3,4]:
   test=series(s,i,j+1)
   aux=series(s,i+6,j+1).reshape(4,5)[[0,2,1,3]].reshape(2,10)
   ax.append(dict(prueba=key,mes_rotulo=s.iat[i,j],fila=i+1,coincide_por_sexo=np.allclose(test,aux),**measure(test,True)))
 zall=[]
 for tag,lst in [('genotipo',a),('agudo',c),('prolongado',b),('movimiento',mov),('exploracion',ax),('por_sexo',tr)]:
  z=pd.DataFrame(lst)
  z['holm_bloque']=holm(z.p_exacta)
  if 'p_exacta_sexo' in z:z['holm_bloque_sexo']=holm(z.p_exacta_sexo)
  zall.append(z.assign(analisis=tag))
 t=pd.concat(zall,ignore_index=True);t['holm_todo']=holm(t.p_exacta)
 save(t,out,'conducta')
 save(pd.DataFrame(cl),out,'grupos_distintos')
 save(pd.DataFrame(sens),out,'cambios')
 return t
if __name__=='__main__':
 t=behavior(Path('fuentes'),Path('res'))
 print(t[t.analisis.isin(['agudo','prolongado'])][['analisis','prueba','mes','momento','b','li','ls','p_exacta','p_exacta_sexo','holm_bloque','holm_todo']].round(5).to_string(index=False))
