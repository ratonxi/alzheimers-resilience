from gvb_tardio import raw
from gvb_cambio import *
SIZE=[1.5,2.,3.]
K=5.4
def poly(t):return .05*t**2-.3*t+.2
def exp_f(x):return poly(x)/100
def fit():
 J=raw('1J');J['dia']=J.cond.str.split('d ').str[0].astype(int)
 v=J.groupby(['dia','exp']).pct.mean().unstack()
 d=raw('S2o')
 d['time']=d.tiempo.map({'6h':.25,'24h':1,'48h':2,'8d':8})
 d=d[d.time>=1];z=d.groupby(['time','exp','drug']).mean(numeric_only=True)
 y=z.pct.unstack()
 qs={'pozo':y['CK1δi']/y.Ctr}
 y=(z.pos/z.tot).unstack()
 qs['celulas']=y['CK1δi']/y.Ctr
 q2=z.pos.unstack()
 qs['numero']=q2['CK1δi']/q2.Ctr
 out=[]
 def add(ty,which,fit,weight,el,drop):
  t=el.index.to_numpy(float);expected=fit(22-t)/fit(22)
  r=el.to_numpy()
  assert len(t)==3 and min(expected)>0
  g=np.log(expected/r)
  k=t@g/(t@t)
  val=np.log(2)/k if k>0 else np.nan
  ok=np.all(g>0)
  meta=dict(curva=ty,omite_J=which,medida=weight,omite_O=drop,conjunto=val,k=k,crece=not ok,media=(np.log(2)*t/g).mean() if ok else np.nan)
  for s,a,b,c,h in zip(t,expected,r,g,[4.86,5.77,5.58]):
   out.append({**meta,'dias':s,'pre':a,'observado':b,'tasa':c/s,'semivida':np.log(2)*s/c if c>0 else np.nan,'S6C':h})
 for j in [0,1,2,3,4]:
  q=v if j==0 else v.drop(columns=[j])
  day=q.index.to_numpy(float)
  a=q.mean(axis=1).to_numpy()
  tests={'ajuste':np.poly1d(np.polyfit(day,a,2)),'interpolacion':lambda t:np.interp(t,day,a)}
  if j==0:tests['publicada']=poly
  for nom,f in tests.items():
   for name,h in qs.items():
    u=h.unstack()
    for b in [0,1,2,3]:
     eff=u if b==0 else u.drop(columns=[b])
     add(nom,j,f,name,eff.mean(axis=1),b)
 save(out,'gvb_semivida');return pd.DataFrame(out)
def rate():
 out=[]
 for fig,m in [('6F','ARC'),('6G','c-FOS')]:
  c=panel(fig);c=c[(c.cond=='Ctr')&(c.tau=='tau+')]
  for i,t in tab('gvb_etiquetas').query('medida==@m').iterrows():
   u=c[c.exp.eq(t.replica)]
   for typ,p in [('medida',t.inicial),('igual_final',t.final)]+[('pozo'+str(j+1),f) for j,f in enumerate((u.np/(u.nm+u.np)).tolist())]:
    q=t.final;a,b,k=masas(p,q,t.base_p,t.base_m,t.final_p,t.final_m)
    exit_min=max(p-q,0)/p
    for top in SIZE:
     U=top*max(t.final_p,t.final_m)
     h=minima(p,q,a,b,k,U)
     m1=(h+p-q)/2/p
     plus_out=1-np.exp2(-4/(24*K))
     hmax=2*p*plus_out+q-p
     impossible=exit_min>plus_out+1e-10
     if impossible:li=ls=np.nan
     else:
      a1,a2=banda(p,q,a,b,U,hmax)
      li=(a1-k)/(p*(1-p)*t.den);ls=(a2-k)/(p*(1-p)*t.den)
      assert (li<=1e-8 and ls>=-1.e-8)==bool(m1<=plus_out+1.e-10)
     out.append(dict(medida=m,replica=int(t.replica),tipo=typ,p=p,q=q,tope=top,salida=plus_out,salida_min_neta=exit_min,salida_igual=m1,semivida_max=-(4/24)/np.log2(1-m1) if m1>1e-12 and m1<1 else (np.inf if m1<=1.e-12 else 0),li=li,ls=ls,estado='margenes' if impossible else ('compatible' if m1<=plus_out+1e-10 else 'respuesta')))
 save(out,'gvb_salida')
 # El inicio del bloqueo fue el día 13. El marcador en el control final ya incluye su aparición espontánea.
 a=tab('gvb_cotas')
 r=1-np.exp2(-2/K)
 p=a.xp/(a.xm+a.xp);q=a.yp/(a.ym+a.yp)
 g=exp_f(15)-exp_f(13)*(1-r)
 t=pd.DataFrame({'replica':a.replica,'p_control_15':p,'q_15':q,'diferencia':q-p,'salida_fraccion':r,'aparicion_curva':g,'aparicion_hipotetica_desde_control_15':q-p*(1-r),'aparicion_desde_curva_13':q-exp_f(13)*(1-r),'aparicion_curva_reescalada':p*g/exp_f(15),'aparicion_desde_13_reescalado':q-p*exp_f(13)*(1-r)/exp_f(15)})
 save(t,'gvb_entrada')
 return pd.DataFrame(out)
if __name__=='__main__':
 a=fit()
 print(a.query("medida=='pozo' and omite_O==0 and omite_J==0")[['curva','dias','pre','observado','semivida','conjunto','media','S6C']].round(4).to_string(index=False))
 q=rate()
 print(q.query("tope==2 and tipo in ['medida','igual_final']")[['medida','replica','tipo','p','q','salida_min_neta','salida_igual','li','ls','estado']].round(4).to_string(index=False))
