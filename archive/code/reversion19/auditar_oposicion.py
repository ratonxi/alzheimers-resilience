"""Material agregado humano frente a las siete columnas S14 de rata."""
from auditar_nerve import data0
from itertools import combinations
from pathlib import Path
import numpy as np,pandas as pd
from scipy.stats import ttest_ind
import argparse

def wt(x):
 v=np.clip(x,*np.percentile(x,[1.,99.]))
 assert np.all(v!=0)
 y=v-v.mean()
 return y/y[y>0].sum()
def test(src,ref):
 d,x=data0(src)
 by=d.simbolo[d.enlace]
 q=pd.Series(np.arange(len(d)),index=d.index).loc[by.index].set_axis(by.values)
 t=pd.read_csv(ref,sep='\t',keep_default_na=False)
 y=[]
 m=np.zeros((35,7),dtype=bool)
 for i,a in enumerate(combinations(range(7),3)):m[i,list(a)]=True
 for nm,a in t.groupby('fuente',sort=False):
  assert a.simbolo.is_unique
  ref=a.referencia.to_numpy()
  h=x[q.loc[a.simbolo].values,:]
  v=wt(ref)@h
  t1=[]
  rp=[]
  for mask in m:
   t1.append(ttest_ind(v[mask],v[~mask],equal_var=True).statistic)
   delta=h[:,mask].mean(axis=1)-h[:,~mask].mean(axis=1)
   rp.append(wt(delta)@ref)
  first=h[:,:3].mean(axis=1)-h[:,3:].mean(axis=1)
  row=dict(fuente=nm,genes=len(h),pearson=np.corrcoef(first,ref)[0,1],b=v[:3].mean()-v[3:].mean(),t=t1[0],
           num_t=int(np.sum(np.abs(t1)>=abs(t1[0])-1.e-10)),directa=rp[0],num_d=int(np.sum(np.abs(rp)>=abs(rp[0])-1.e-10)))
  y.append(row)
 a=pd.DataFrame(y)
 a['p_t']=a.num_t/35
 order=a.p_t.sort_values().index
 a['holm4']=(a.loc[order,'p_t']*np.arange(4,0,-1)).cummax().clip(upper=1)
 assert len(a)==4
 return a
if __name__=='__main__':
 p=argparse.ArgumentParser(description=__doc__)
 p.add_argument('fichero',type=Path)
 p.add_argument('--ref',type=Path,default=Path('referencia_humana.tsv'))
 p.add_argument('--out',type=Path,default=Path('oposicion.tsv'))
 args=p.parse_args()
 res=test(args.fichero,args.ref)
 res.to_csv(args.out,sep='\t',float_format='%.12g',index=False)
 print(res.round(5).to_string(index=False))
