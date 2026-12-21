from orden_dos import *
from math import comb
from scipy.stats import mannwhitneyu
@lru_cache(None)
def prob_table(a,b):
 # Count binary words of a positives and b negatives by the number of ordered pairs.
 last=[[1] for _ in range(b+1)]
 for i in range(1,a+1):
  line=[[1]]
  for j in range(1,b+1):
   x=last[j];y=line[-1];z=[0]*(i*j+1)
   for k,v in enumerate(x):z[k+j]=v
   for k,v in enumerate(y):z[k]+=v
   assert z==z[::-1] and sum(z)==comb(i+j,i)
   line.append(z)
  last=line
 total=comb(a+b,a);s=0;tail=[]
 for v in last[-1][::-1]:
  s+=v;tail.append(s/total)
 return np.array(tail[::-1])
def check_dp():
 n=0
 for a,b in [(4,5),(5,5),(6,3)]:
  scores=[sum(u)-a*(a-1)//2 for u in itertools.combinations(range(a+b),a)]
  for i,t in enumerate(prob_table(a,b)):
   assert abs(t-np.mean(np.asarray(scores)>=i))<1.e-14;n+=1
 for a,b in [(20,20),(53,36)]:
  for i in [0,1,7,17,28,37,77,160,a*b]:
   score=a*b-i;cut,left=divmod(score,b)
   dif=np.array([0]*(a-cut-(left>0))+([left] if left else [])+[b]*cut)
   k=np.arange(a)+dif;v=np.arange(a+b)
   w=np.setdiff1d(v,k);assert len(k)==a and len(w)==b
   t,p=mannwhitneyu(k,w,method='exact',alternative='greater')
   assert t==score and np.isclose(p,prob_table(a,b)[score],atol=1.e-25,rtol=1.e-10),(t,score,p)
   n+=1
 return n
def main():
 print('controlled',check_dp(),flush=True)
 g=pd.read_parquet(C/'mapas_orden.parquet');d=pd.read_parquet(C/'mapas_dos.parquet')
 assert np.array_equal(d[['a','b']].values,g[['a','b']].values)
 ann=tab('mapas_proteinas');loc=pd.Series(ann.index,index=ann.ac)
 g['p_rango26']=prob_table(53,36)[g.pares26]
 g['p_rango25']=prob_table(20,20)[g.pares25]
 g['p_rango']=np.maximum(g.p_rango26,g.p_rango25)
 g['q_rango']=bh(g.p_rango);g['bonf_rango']=np.minimum(1.,g.p_rango*len(g))
 g['prioridad']=stats.rankdata(g.p_rango,method='min').astype(np.int32)
 g.to_parquet(C/'orden_dp.parquet',index=False)
 use=(g.prioridad<=150)|(g.ord_auc<=80)|(g.ord_bal<=40)|(g.ord_pf<=30)|(g.ord_min<=30)
 for aa,bb in FT:
  if aa in loc and bb in loc:use|=(g.a==loc[aa])&(g.b==loc[bb])
 z=attach(ann,d[use]).join(g.loc[use].drop(columns=['a','b']))
 save(z,'mapas_rango')
 s=dict(m=len(g),min_p=g.p_rango.min(),min_bonf=g.bonf_rango.min(),bonf=(g.bonf_rango<.05).sum(),q05=(g.q_rango<.05).sum())
 print(s,flush=True)
 save([s],'mapas_resumen_dp')
 print(report(z.nsmallest(14,'p_rango'),'gen_a gen_b pares26 pares25 auc26 auc25 bonf_rango q_rango ord_auc',6))
 print(report(z[z.ord_auc<=3],'gen_a gen_b pares26 pares25 auc26 auc25 bonf_rango q_rango prioridad',6))
if __name__=='__main__':main()
