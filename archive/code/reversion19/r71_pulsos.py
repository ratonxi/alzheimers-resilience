"""Comparación cinética sin diferencias de disparo o de circuito.
Tiempo en segundos. La serie de impulsos es impuesta, no se ajusta a pacientes.
"""
from pathlib import Path
import math,sys,numpy as np,pandas as pd
def train(f,T,n,gap,m,tau,qmax):
 times=[(cycle,idx,cycle*(T+gap)+idx/f)for cycle in range(n)for idx in range(int(round(f*T)))]
 previous=0.;x=1.;q=qmax;reservoir_eq=0.;charge_paid=0.;released=0.;rows=[]
 for cycle,idx,tm in times:
  dt=tm-previous
  x=1-(1-x)*math.exp(-dt/.25)
  q0=q
  q=qmax-(qmax-q)*math.exp(-dt/tau)
  r=.35*x
  out=q*r
  rows.append(dict(hz=f,duracion=T,pausa=gap,reserva=m,tau=tau,Q=qmax,tren=cycle+1,i=idx+1,t=tm,x=x,q=q,fusiones=r,entrega=out))
  charge_paid+=out
  if np.isfinite(m):
   reservoir_eq+=m*(q-q0)
   q-=out/m
   assert abs(m*q-(m*qmax+reservoir_eq-charge_paid))<2.e-10
  x-=r
  released+=r
  assert 0<=x<=1 and 0<=q<=qmax and released<=1+tm*4.+1.e-8
  previous=tm
 return pd.DataFrame(rows)
def sweep(out):
 y=[]
 for f in [4,10,20,40]:
  for gap in [2.,20.,80.]:
   for m in [2.,10.,50.,np.inf]:
    for tt,Q in [(20.,1.),(80.,1.),(np.inf,1.),(20.,.7),(80.,.7)]:
     a=train(f,1.5,8,gap,m,tt,Q)
     first=a.iloc[0]
     assert first.entrega==.35*Q
     y.append(a)
 d=pd.concat(y,ignore_index=True)
 ix=['hz','duracion','pausa','reserva','tau','Q','tren']
 b=d.groupby(ix,sort=False).agg(primera=('entrega','first'),ultima=('entrega','last'),total=('entrega','sum'),fusiones=('fusiones','sum'),n=('i','size'),x_inicio=('x','first'),q_inicio=('q','first'),x_final=('x','last'),q_final=('q','last')).reset_index()
 b['fraccion_final']=b.ultima/b.primera
 b['promedio_q_entregado']=b.total/b.fusiones
 b['por_primera']=b.primera/(.35*b.Q)
 # La disponibilidad no depende de la recarga de contenido.
 assert b.groupby(['hz','pausa','tren']).fusiones.nunique().max()==1
 base=b[b.Q==1.]
 for _,df in base.groupby(['hz','pausa','tren','reserva']):
  assert np.all(np.diff(df.sort_values('tau').total)<=1.e-10)
 for _,df in b[b.tau.ne(np.inf)].groupby(['hz','pausa','tren','reserva','tau']):
  assert len(df)==2
  v=df.total/df.Q
  assert abs(v.max()-v.min())<2.e-11
 b.to_csv(out/'r71_carga_pulsos.tsv',sep='\t',index=False)
 # Verificación paso a paso de una serie corta, con el mismo intervalo que la red.
 err=[]
 for f in [4,10,20,40]:
  for m in [2,10,50]:
   for tau,Q in [(20.,1.),(80.,.7),(np.inf,1.)]:
    theory=train(f,1.5,3,2.,m,tau,Q)
    x=1.;q=Q;rows=[];ev=np.rint(theory.t.values*8000).astype(int);j=0
    dc=math.exp(-.000125/.25);dr=-math.expm1(-.000125/tau)
    for i in range(ev[-1]+1):
     if i==ev[j]:
      r=.35*x;deliv=q*r
      rows.append([x,q,r,deliv])
      q-=deliv/m;x-=r;j+=1
     q+=(Q-q)*dr;x=1-(1-x)*dc
    residual=np.abs(theory[['x','q','fusiones','entrega']].to_numpy()-np.array(rows)).max()
    err.append(dict(hz=f,reserva=m,tau=tau,Q=Q,error=residual))
 assert max(k['error']for k in err)<1.e-9
 pd.DataFrame(err).to_csv(out/'r71_carga_pulsos_control.tsv',sep='\t',index=False)
 print(b.query("hz==20 and pausa==2 and reserva==10 and tren in [1,8]")[['tau','Q','tren','primera','ultima','total','fusiones','q_inicio','q_final']].round(5).to_string(index=False))
 return b
if __name__=='__main__':sweep(Path(sys.argv[1]))
