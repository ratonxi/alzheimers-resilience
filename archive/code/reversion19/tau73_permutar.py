"""Independent arithmetic and exhaustive sensitivity of deep-cortex vs CA1 contrast to unlabelled block order."""
import itertools,statistics,math,csv,json,functools
from pathlib import Path
from zipfile import ZipFile
from io import BytesIO,TextIOWrapper
import numpy as np,pandas as pd
from tau73_curvas import out,R,F,holm
from datos_prism import get
def extract0(fn,panel,stage,row):
 with ZipFile(get(F,fn))as z:
  w=[json.loads(z.read(n))for n in z.namelist()if n.startswith('data/sheets/')and n.endswith('/sheet.json')]
  tab,=[u['table']for u in w if u.get('title','')=='Figure '+panel]
  s='data/tables/'+tab['uid']+'/data.csv'
  raw=list(csv.reader(TextIOWrapper(BytesIO(z.read(s)),encoding='utf-8-sig')))
 if row is not None:
  n=tab['replicatesCount'];first=int('rowTitlesDataSet'in tab)
  v=raw[row][first+n*stage:first+n*(1+stage)]
 else:v=[q[stage]if stage<len(q)else''for q in raw]
 t=[list(map(float,y))for k,y in itertools.groupby(v,key=lambda h:len(h)>0)if k]
 assert len(t)==6
 return t
def direct(x,y):
 m=x+y
 z=math.fsum(x)-math.fsum(y)
 a=[2*math.fsum(k)-math.fsum(m)for k in itertools.combinations(m,6)]
 return sum(abs(t)>=abs(z)-1.e-10 for t in a)
@functools.lru_cache(None)
def matrices(k):
 sets=list(itertools.combinations(range(6),k));m=len(sets)
 lookup={s:i for i,s in enumerate(sets)}
 B=np.array([[int(j in s)for j in range(6)]for s in sets],dtype=float)
 A=np.zeros((720,m*m))
 for i,r in enumerate(itertools.permutations(range(6))):
  for j,s in enumerate(sets):
   b=tuple(sorted(r[v]for v in s))
   A[i,m*j+lookup[b]]=1.
 assert (A.sum(axis=1)==m).all()
 return A,B
def enumerate_p(a,b,c,d):
 # Labels within each genotype are permuted independently to pair two regions.
 # A competing group allocation exchanges the same number k in the two groups.
 # For a positive grand contrast its signed statistic is at least the observed one
 # iff the exchanged WT sum is at least the exchanged sum with pathology.
 aa=(np.mean(a)-np.mean(b))-(np.mean(c)-np.mean(d));assert aa>0
 total=np.zeros((720,720))
 for k in range(7):
  M,T=matrices(k)
  x=((T@a)[:,None]-(T@b)[None,:]).ravel()
  y=((T@c)[:,None]-(T@d)[None,:]).ravel()
  hit=(y[None,:]>=x[:,None]-1.e-11)
  total+=M@hit.astype(float)@M.T
 perm=list(itertools.permutations(range(6)))
 nn=(total*2).astype(int);assert nn.max()<=924
 for i,j in [(0,0),(719,719),(123,456),(341,555),np.unravel_index(nn.argmax(),nn.shape),np.unravel_index(nn.argmin(),nn.shape)]:
  assert direct((a-b[list(perm[i])]).tolist(),(c-d[list(perm[j])]).tolist())==nn[i,j]
 return nn
def run():
 v={}
 for j in [0,1]:
  for region,(fn,panel,r)in enumerate([('2','2D',1),('S2','S2J_left',None)]):
   u=extract0(fn,panel,j,r)
   for label,metric in [('indice',lambda a:statistics.mean(t*t for t in a)),('raiz',statistics.mean),
      ('pos_frac',lambda a:sum(q>0 for q in a)/len(a)),('indice_cond',lambda a:statistics.mean(t*t for t in a if t>0)),
      ('tope5',lambda a:statistics.mean(min(t*t,.05)for t in a)),('tope10',lambda a:statistics.mean(min(t*t,.1)for t in a)),('tope20',lambda a:statistics.mean(min(t*t,.2)for t in a))]:
    v[label,j,region]=np.array([metric(q)for q in u])
 ref=pd.read_csv(R/'tau73_elli_capas_interaccion.tsv',sep='\t').query("region1=='prof'and region2=='ca1'").set_index('medida')
 rows=[];dist=[]
 for label in sorted(set(k[0]for k in v)):
  a,b,c,d=[v[label,j,r]for j,r in [(1,0),(1,1),(0,0),(0,1)]]
  obs=statistics.mean(a-b)-statistics.mean(c-d)
  m=enumerate_p(a,b,c,d)
  assert abs(obs-ref.at[label,'d'])<1.e-12 and abs(m[0,0]/924-ref.at[label,'p_ex'])<1.e-12
  p=m/924
  auc=((a[:,None]-b[:,None])>(c-d)[None,:]).mean()+.5*((a[:,None]-b[:,None])==(c-d)[None,:]).mean()
  rows.append(dict(medida=label,contraste=obs,ordenes=m.size,asignaciones=924,p_bloques=p[0,0],auc_interna=auc,
    margen=(a-b).min()-(c-d).max(),p_min=p.min(),p_med=np.median(p),p_max=p.max(),n_menor_05=np.sum(p<.05),
    n_menor_05_3=np.sum(p<.05/3),n_separan=np.sum(m==2),diferencia_absoluta_menor_posible=(a.min()-b.max())-(c.max()-d.min())))
  z,n=np.unique(m,return_counts=True)
  for t,k in zip(z,n,strict=True):dist.append(dict(medida=label,asignaciones_extremas=t,p=t/924,ordenes=k))
 out(rows,'elli_orden_exhaustivo');out(dist,'elli_orden_distribucion')
 print(pd.DataFrame(rows).round(6).to_string(index=False),flush=True)
if __name__=='__main__':run()
