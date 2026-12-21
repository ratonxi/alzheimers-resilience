from analisis import *
from itertools import combinations
def pairs():
 l=read('lothian').dropna(subset=['mht11','mht70','par_t'])
 rec=[]
 for x,y in combinations(l.itertuples(),2):
  if x.braak!=y.braak or x.thal!=y.thal:continue
  if x.mht70<y.mht70:x,y=y,x
  def gap(k):return abs(getattr(x,k)-getattr(y,k))
  def rel(k):return 200*gap(k)/(getattr(x,k)+getattr(y,k))
  r=dict(mayor=x.id,menor=y.id,braak=int(x.braak),thal=int(x.thal),mismo_sexo=int(x.mujer==y.mujer),dif_11=gap('mht11'),dif_70=gap('mht70'),dif_par_porcentaje=rel('par_t'),dif_grosor_porcentaje=rel('grosor_t'))
  for j,u in enumerate([x,y]):
   for k in ['mht11','mht70','mht1','mht3','edad','par_t','grosor_t','dem','mujer','ab_t','pt_t']:
    r[k+str(j)]=getattr(u,k) if k not in ['ab_t','pt_t'] else np.expm1(getattr(u,k))
  rec.append(r)
 write(pd.DataFrame(rec).sort_values('dif_11'),'parejas')
if __name__=='__main__':pairs()
