"""El mismo criterio a otras escalas de salida y concentración de las respuestas."""
from r6_red import T,parts,data,auc,bs,stats,binary,stack,dic,save
from r6_lee_nueva import data as fixed
import numpy as np,pandas as pd
from scipy.special import xlogy
def apply(q,g):
 a,c,z,v,h=(q[j]*g for j in ('t','c','bg','y','h'))
 return (a>=10)&(a>np.maximum(c*1.35,z+4)),(v>=10)|(h>=12)
def train(q):
 a,b,c,z=(q[j] for j in ['t','bg','y','h'])
 x=[]
 for v,t in [(a,10),(a-b,4),(c,10),(z,12)]:
  x.extend(t/v[v>0])
 # Puntos medios geométricos de intervalos de decisión constantes, extremos y ganancia 1.
 x=np.unique(x);u=np.unique(np.r_[1.,x[0]*.99,np.sqrt(x[1:]*x[:-1]),x[-1]*1.01])
 h,w=apply(q,u[:,None])
 i=np.lexsort((u,abs(np.log(u)),w.sum(1)-h.sum(1)))[0]
 return u[i]
def div(x,y,fill=0.):
 return np.divide(x,y,out=np.full_like(x,fill),where=y>0)
def main():
 t=data('remove',16,True)
 m={k:parts(x) for k,x in t[t.semilla<7216].groupby(T)}
 assert all(len(q['t'])==16 for q in m.values()) and len(m)==100
 c={k[-1]:parts(x) for k,x in data('common',0).groupby(T) if k[1]=='ref'}
 W=bs(256)
 out=[];rel=[]
 h_all={u:train(stack([q for k,q in m.items() if k[2]==u])) for u in c}
 for k,x in t[t.semilla>=7216].groupby(T):
  d=dic(k);u=k[2];q=parts(x);v=m[k]
  assert len(q['t'])==256 and x.semilla.min()==7216
  for key,g in [('uno',1.),('propia',train(v)),('comun',h_all[u]),('referencia',train(c[u]))]:
   h,a=apply(q,g)
   if g==1:assert all(np.array_equal(i,j) for i,j in zip([h,a],binary(q,10.,'r6')))
   tr=apply(v,g)
   out.append(dict(**d,modo=key,ganancia=g,cal_h=int(tr[0].sum()),cal_f=int(tr[1].sum()),**stats(h,a,W)))
  for name,y,z in [('directa',q['x'],q['y']),('relativa',div(q['x'],q['bg']),div(q['y'],q['h']))]:
   rel.append(dict(**d,modo=name,gana=q['win'].mean(),**auc(y,z,W)))
 save(pd.DataFrame(out),'r6_ganancia')
 save(pd.DataFrame(rel),'r6_ganancia_auc')
 s=pd.DataFrame(out)
 print(s.groupby(['tiempo','modo']).pasa.sum().unstack())
 print(s.query("modo=='propia' and tiempo=='r6'")[['regimen','ganancia','aciertos','alarmas','pasa']].round(4).to_string(index=False),flush=True)
 f=fixed();res=[];W=bs(128)
 for (l,t),b in f[f.lectura=='fija'].groupby(['regimen','tiempo']):
  sc={}
  for i,r in b.groupby('intensidad'):
   r=r.sort_values('semilla')
   x=r[[f'm{j}' for j in range(8)]].to_numpy(float)
   p=div(x,x.sum(1)[:,None],1/8)
   y=np.sort(p,axis=1)
   ok=(x.argmax(1)==(r.objetivo if i>8 else r.alternativo).to_numpy())&(y[:,-1]>y[:,-2])
   assert np.allclose(p.sum(1),1) and len(x)==128
   sc[i]=dict(maximo=y[:,-1],ventaja=y[:,-1]-y[:,-2],hhi=(p**2).sum(1),concentracion=1+xlogy(p,p).sum(1)/np.log(8)),ok
  for i,(scores,ok) in sc.items():
   if i==8:continue
   for name,y in scores.items():
    z=sc[8][0][name]
    w=auc(y,z,W)
    if t=='antes':assert w['auc']==w['par']==.5
    positive=((y[:,None]>z)+.5*(y[:,None]==z)).mean(1)
    res.append(dict(regimen=l,tiempo=t,intensidad=i,medida=name,**w,gana=ok.sum(),auc_con_acierto=np.mean(ok*positive),par_con_acierto=np.mean(ok*((y>z)+.5*(y==z)))))
 s=pd.DataFrame(res)
 save(s,'r6_ganancia_fija')
 print(s.query("medida=='maximo' and intensidad==16").pivot(index='tiempo',columns='regimen',values='auc').round(3))
if __name__=='__main__':main()
