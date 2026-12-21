"""Estabilidad del algoritmo. Todas las filas son simulaciones sintéticas."""
from r6_red import DIR,stats,bs,auc,span,save,side,parts,binary
from scipy.stats import binomtest
import numpy as np,pandas as pd,sys
def lee(lote,ns,factores):
 frames=[]
 for i in ns:
  for b in factores:
   for c in [0,1]:
    seed=7200+16*i
    x=pd.read_parquet(DIR/f'paso_{seed}_{b}_{c}.parquet')
    assert set(x.semilla)==set(range(seed,seed+16)) and x.ruido.eq(2000+i if i else 22).all()
    assert x.acotada.eq(c).all() and x.factor.eq(b).all() and len(x)==640
    assert not x.duplicated(['semilla','prueba','regimen','tiempo']).any()
    assert x.groupby(['semilla','prueba','regimen']).agg({'tiempo':'nunique','S_disparos':'nunique','E_disparos':'nunique'}).eq([5,1,1]).all().all()
    frames.append(x)
 d=pd.concat(frames,ignore_index=True)
 n=16*len(ns);W=bs(n);out=[];events=[];pairs=[];v={}
 for (l,t,b,c),u in d.groupby(['regimen','tiempo','factor','acotada']):
  key=dict(lote=lote,regimen=l,tiempo=t,factor=b,acotada=c,paso_ms=.5/b)
  y=parts(u);p,q=side(u,'partial'),side(u,'lure')
  assert len(p)==n and len(q)==n
  a,h=p.pasa.to_numpy(),q.pasa.to_numpy()
  h1,f1=binary(y,10.,'r6')
  n_diff=np.sum(a!=h1)+np.sum(h!=f1)
  assert n_diff<=1
  v[(l,t,b,c)]=dict(aciertos=a,alarmas=h,utilidad=a-h,objetivo=y['t'],maximo_senuelo=y['y'],ventaja=y['t']-y['c'],tasa_sst=p.tasa_sst.to_numpy())
  r=stats(a,h,W);z=auc(y['x'],y['y'],W)
  out.append({**key,**r,**z,'gana':y['win'].mean(),'discrepancias':n_diff,
              'objetivo':y['t'].mean(),'competidor':y['c'].mean(),'tasa_sst':p.tasa_sst.mean()})
  if t=='r6':
   for tipo in ['E','S']:
    g=u.filter(regex='^'+tipo+'_').rename(columns=lambda k:k[2:]);num=g.disparos.sum()
    more=dict(n=n,disparos=int(num),proporcion_100=g.extra_100.sum()/num,extremo=g.extremo.max())
    for col in ['extra_pA','rel_extra','exceso']:
     more[col]=np.average(g[col],weights=g.disparos)
    events.append(dict(**{k:a for k,a in key.items() if k!='tiempo'},**more,tipo=tipo))
 for (l,t,b,c),val in v.items():
  for comp,(f,j) in [('original',(1,0)),('sin_cota',(b,0)),('doblar',(b//2,c))]:
   if (f,j)==(b,c) or f<1:continue
   source=v[(l,t,f,j)]
   for nombre,vec in val.items():
    diff=vec-source[nombre]
    pos=int((diff>0).sum());neg=int((diff<0).sum())
    pairs.append(dict(lote=lote,regimen=l,tiempo=t,factor=b,acotada=c,comparador=comp,otro_factor=f,otra_cota=j,
          medida=nombre,n=n,delta=diff.mean(),**span(W@diff/n,'delta'),positivos=pos,negativos=neg,p_signo=binomtest(pos,pos+neg).pvalue if pos+neg else 1.))
 return out,events,pairs
def main():
 allrows=[[],[],[]]
 for tag,z,fs in [('calibracion',[0],[1,2,4]),('reservadas',range(1,5),[1,2,4]),('fina',[1],[1,2,4,8])]:
  for a,h in zip(allrows,lee(tag,z,fs)):a.extend(h)
 for file,rows in zip(['r6_paso','r6_paso_exceso','r6_paso_pares'],allrows):save(pd.DataFrame(rows),file)
 r=pd.DataFrame(allrows[0])
 print(r[(r.lote!='calibracion')&(r.tiempo=='r6')].pivot(index=['lote','factor','acotada'],columns='regimen',values=['aciertos','alarmas']).to_string())
 print('Discrepancias de precisión con la lectura de los valores en coma flotante',r.discrepancias.sum())
if __name__=='__main__':main()
