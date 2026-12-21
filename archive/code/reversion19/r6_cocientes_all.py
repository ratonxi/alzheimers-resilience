from r6_cel_cruce import *
from pares_exactos import allpairs,proofs
import time
def compose(idx,raw,xx,ec,metodo,frontales,ecs=MS):
 BA=[xx['BA9',k,metodo]for k in frontales]
 EC=[ec[k]for k in ecs]
 ST=[xx['STG','mediana',metodo]]
 v=[np.stack(zz,axis=1)for zz in [BA,EC,ST]]
 x=[d for z in v for d in z]
 def ok(site,k):
  a,b,*_=raw[site,k]
  return (a>0)&(b>0)
 good=np.vstack([np.logical_and.reduce([ok('BA9',k)for k in frontales]),np.ones_like(EC[0],bool),ok('STG','mediana')])
 return x,good
def describe(x,good,idx,e):
 rows=[]
 for a,b,num,both in e:
  ok=good[:,a]&good[:,b]
  z=np.array([max(i[:,a]-i[:,b])for i in x])
  z[~ok]=np.nan
  assert (z< -1.e-10).sum()==num
  q=dict(menor=idx[a],mayor=idx[b],neg=num,completo=int(both),escasas=int((~ok).sum()),b_med=np.nanmedian(z),distancia27=np.sort(z)[26],delta_bajo=100*np.expm1(np.nanmean(z)*np.log(2)),n20=int(np.sum(z<np.log2(.8))))
  for tag,k in zip(LOCI,[slice(0,8),slice(8,18),slice(18,28)]):
   q[tag+'_b']=np.nanmean(z[k]);q[tag+'_neg']=int((z[k]< -1.e-10).sum())
  rows.append(q)
 return pd.DataFrame(rows)
def run():
 proofs()
 idx,raw,xx,ec=all0()
 allrows=[];counts=[];start=time.time()
 for mode,f in [('empate',['si_9','qc_-1']),('tasa',['si_9','qc_-1']),('tasa',['qc_-1']),('empate',['qc_-1'])]:
  x,good=compose(idx,raw,xx,ec,mode,f)
  print(mode,len(f),int((good.sum(axis=0)>=27).sum()),'elegibles',flush=True)
  c,e=allpairs(x,good,step=25,verbose=False)
  z=describe(x,good,idx,e)
  tag=mode+'_'+str(len(f))
  allrows.append(z.assign(metodo=tag))
  counts.append(dict(metodo=tag,observados=len(e),perfectos=sum(i[2]==28 for i in e),todos=sum(i[3]for i in e),**c))
  print(tag,len(e),c,round(time.time()-start,1),flush=True)
  print(z[['menor','mayor','neg','completo','BA9_neg','EC_neg','STG_neg']].head(6).to_string(index=False),flush=True)
  save(pd.DataFrame(counts),'r6_cocientes_cuenta')
  save(pd.concat(allrows,ignore_index=True),'r6_cocientes_extremos')
if __name__=='__main__':run()
