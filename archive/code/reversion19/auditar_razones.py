"""Independent check of conservative bounds on trajectory from the public two workbooks.
Run after auditar_blsa.py with the same arguments and a different --salida.
"""
from auditar_blsa import common,matrices,admissible
from razon_teorema import box,interval,s_box_strict
from pathlib import Path
import math,csv,argparse
from scipy import stats
import numpy as np
from collections import Counter
KEYS={'S8_GR':('O00217','Q9UBQ7'),'S8_HR':('O00217','O43390'),'S8_ACOT9':('O00217','Q9Y305'),'S8_S4':('O00217','O43181'),
      'PRKCG_PDCD6':('P05129','O75340'),'PRKCG_S100B':('P05129','P04271'),'TMEM163_STMN2':('Q8TC26','Q93045'),
      'VGF/SCG2':('O15240','P13521'),'NRN1/SCG2':('Q9NPD7','P13521'),'PRKCE/PDCD6':('Q02156','O75340'),
      'GRIA2/PDCD6':('P42262-2','O75340'),'GRIA2_canon/PDCD6':('P42262','O75340'),
      'DBT/PAFAH1B3':('P11182','Q15102'),'TRAPPC3/PAFAH1B3':('O43617','Q15102'),'PHACTR1/DDB1':('Q9C0D0','Q16531')}
def get(tab,site,maxn):
 names,f=matrices({k:z[site] for k,z in tab.items()})
 acc=[n.partition('|')[2] for n in names]
 counts=Counter(acc)
 take=f[7][0]==maxn
 result={};shapes=[]
 for k,nvar in [(4,2),(7,4)]:
  _,b,se,p,q,_=f[k]
  check=admissible(b,se,p,np.array([maxn]),nvar)
  assert check[0,take].all()
  df=maxn-nvar
  shapes.append(box(b[take],se[take],df))
  result[k]={a:(b[j],se[j],df) for j,a in enumerate(acc) if take[j] and counts[a]==1}
 lim=s_box_strict(*shapes)
 return result,len(lim),lim.min()
def coefficient(a,b):
 # Derivation by transforming each t to a partial correlation and using the triangle inequality.
 beta,err,n=a;theta,se,nt=b
 assert n==nt
 def comp(b,e):
  r=(b/e)/math.sqrt(n+(b/e)**2)
  ell=abs(r/b)
  return ell*r,ell*math.sqrt(1.-r*r)
 x,v=comp(beta,err);y,w=comp(theta,se)
 delta=x-y
 nominal=math.sqrt(n)*delta/(v+w)
 u=box(np.array([beta,theta]),np.array([err,se]),n)
 safe=interval(u[2][0],u[3][0],u[5][0],u[2][1],u[3][1],u[5][1])
 assert abs(nominal)+1.e-10>=abs(safe) and nominal*safe>=0
 low=safe/math.sqrt(n+safe*safe)
 return n,nominal,safe,low,2*stats.t.sf(abs(safe),n)
def evaluate(tab):
 out=[['modelo','par','ac_A','ac_B','serie','n','t','t_con_redondeo','r_cota','p_cota','p_mayor','p_Z','Holm_mayor','Holm_Z']]
 panels=[]
 for site,n in [('Banner',104),('BLSA',39)]:
  a,nobs,s=get(tab,site,n)
  panels.append(a);print(site,'completas',nobs,'s_max',f'{s:.10f}')
 for k in [7,4]:
  rows=[];pvals=[]
  for j,(tag,(left,right)) in enumerate(KEYS.items()):
   both=[];entry=[]
   for a,site,n in zip(panels,['Banner','BLSA'],[104,39]):
    h=a[k]
    if left not in h or right not in h:continue
    values=coefficient(h[left],h[right])
    both.append(values)
    entry.append([{4:2,7:5}[k],tag,left,right,site,n]+[f'{x:.9g}' for x in values[1:]])
   if len(both)!=2 or both[0][2]*both[1][2]<=0:pvals.append([1.,1.])
   else:
    weights=np.sqrt([v[0] for v in both]);pv=np.array([v[4] for v in both])
    prob=2*stats.norm.sf(np.dot(weights,stats.norm.isf(pv/2))/np.linalg.norm(weights))
    pvals.append([max(pv),prob])
   rows.append(entry or [[{4:2,7:5}[k],tag,left,right,'NA','','','','','']])
  holm=np.ones_like(pvals)
  for sl in [slice(0,7),slice(7,None)]:
   for j in [0,1]:
    p=np.asarray(pvals)[sl,j];order=sorted(range(len(p)),key=lambda i:p[i])
    top=0
    for rank,i in enumerate(order):
     top=max(top,min(1,p[i]*(len(p)-rank)))
     holm[sl,j][i]=top
  for j,row in enumerate(rows):
   for t in row:out.append(t+[f'{p:.9g}' for p in list(pvals[j])+list(holm[j])])
 return out
def main():
 a=argparse.ArgumentParser()
 a.add_argument('fuentes',type=Path);a.add_argument('--download',action='store_true');a.add_argument('--salida',default='razones.tsv')
 g=a.parse_args();rows=evaluate(common(g.fuentes,g.download))
 with open(g.salida,'w',encoding='utf-8',newline='') as h:csv.writer(h,delimiter='\t',lineterminator='\n').writerows(rows)
if __name__=='__main__':main()
