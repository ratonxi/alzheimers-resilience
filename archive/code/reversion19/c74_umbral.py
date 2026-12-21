"""Threshold training on one animal split only. Accepted component labels are surrogate references."""
from c74_imputar import *
import itertools
def hit(r,param,prefix=''):
 d,s,m=param
 return (r[prefix+'dist'].to_numpy()<=d)&(r[prefix+'sim'].to_numpy()>=s)&(r[prefix+'margen'].to_numpy()>=m)
def evaluate(r,param):
 ok=hit(r,param)&r.reciproco.to_numpy()
 right=ok&r.coincide.to_numpy();wrong=ok&~r.coincide.to_numpy()
 no=hit(r,param,'sin_')
 a=r.animal.to_numpy().astype(int)
 groups=np.bincount(a)
 w=1/groups[a]/sum(groups>0)
 assert np.isclose(w.sum(),1)
 avg=lambda v:float(w@v)
 return dict(sensibilidad=avg(right),fallo=avg(wrong),falsa=avg(no),falsa_total=no.mean(),
      correctas=sum(right),malas=sum(wrong),sin_correcta=sum(no),n=len(r),ratones=sum(groups>0))
def calibrate(v):
 v=v[v.conocida&(v.uso=='calibrar')]
 assert set(v.animal)==trainset()
 out0=[]
 for p in itertools.product([1,2,3,4,5,6,8],np.arange(40,100,5)*.01,[0.,.02,.05,.10,.15,.20]):
  p=(p[0],round(p[1],2),p[2])
  e=evaluate(v,p)
  ok=e['falsa']<=.01+1.e-14 and e['falsa_total']<=.01+1.e-14
  out0.append(dict(distancia=p[0],similitud=p[1],margen=p[2],valida=ok,**e))
 t=pd.DataFrame(out0)
 cols=['valida','sensibilidad','falsa','falsa_total','distancia','similitud','margen']
 t=t.sort_values(cols,ascending=[False,False,True,True,True,False,False],kind='stable')
 assert len(t)==504 and t.valida.any()
 return t
def first(t):
 a=t.iloc[0];return a.distancia,a.similitud,a.margen
def run():
 v=private_read('geometria');t=calibrate(v)
 assert np.array_equal(t.iloc[0][['ratones']].to_numpy(),[8])
 out(t,'umbral')
 print(t.head(3).to_string(index=False),flush=True)
if __name__=='__main__':run()
