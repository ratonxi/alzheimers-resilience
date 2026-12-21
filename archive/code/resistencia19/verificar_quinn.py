"""Segunda lectura de las hojas de Quinn con Calamine, sin los módulos de análisis.
Se usan columnas de la edición descargada y se excluyen identificadores de la salida."""
from pathlib import Path
import sys, hashlib
import numpy as np
import pandas as pd
from scipy import stats
base=Path(__file__).resolve().parent
sys.path.insert(0,'data/resistencia_20261219/vendor')
from python_calamine import CalamineWorkbook
def data(n,s=1):
 path=base/'literatura'/f'js2c00341_si_{n+2:03d}.xlsx'
 meta=table('vgf_fuentes')
 assert hashlib.sha256(path.read_bytes()).hexdigest()==meta.loc[meta.clave.str.endswith(path.name),'sha256'].item()
 return np.asarray(CalamineWorkbook.from_path(str(path)).get_sheet_by_index(s).to_python(),object)
def table(n):return pd.read_csv(base/'res'/(n+'.tsv'),sep='\t')
def ind(matrix):
 return stats.zscore(np.median(stats.zscore(matrix.astype(float),axis=1),axis=0))
def control(w,age,sex,lot,*extra):
 v=np.array(w);n=int(v.sum())
 return np.column_stack([np.ones(n),age[v].astype(float)]+[(s[v,None]==np.unique(s[v])[1:]).astype(float) for s in [sex,lot,*extra]])
def fit(a,y):
 return np.linalg.lstsq(a,np.asarray(y),rcond=None)[0]
def check(name,a,b,n):
 diff=abs(float(a-b))
 print(name,a,b,diff)
 assert diff<1e-8
 checks.append([name,n,a,b,diff])
def group_test(source,name,x,labels,g1,g0,C):
 w=np.isin(labels,[g1,g0])
 n=w.sum()
 a=np.column_stack([labels[w]==g1,C]);y=x[w]
 b=fit(a,y)[0]
 # Fórmula de HC3 a partir de los coeficientes al eliminar cada individuo.
 left=[]
 for i in range(n):
  small=np.delete(a,i,axis=0)
  t=fit(small,np.delete(y,i))[0]
  left.append(t)
 err=np.linalg.norm(np.array(left)-b)
 df=n-np.linalg.matrix_rank(a)
 target=table('vgf_grupos')
 z=target.loc[target.fuente.eq(source)&target.variable.eq(name)&target.p_bonf3.notna()].iloc[0]
 assert n==z.n and (labels==g1).sum()==z.n_1
 for k,value in [('beta',b),('li',b-stats.t.ppf(.975,df)*err),('ls',b+stats.t.ppf(.975,df)*err),('p_hc3',2*stats.t.sf(abs(b)/err,df))]:
  check(source+'_'+name+'_'+k,value,z[k],n)
checks=[]
t=data(13)
assert t.shape==(4278,133)
cols=slice(27,129)
assert all(t[0,cols]) and len(set(t[1,cols]))==102
g=t[3,cols]; age=t[7,cols];sex=t[6,cols];lot=t[8,cols]
v=t[:,2]=='GN_VGF'
s=(t[:,2]=='GN_SST')&np.array([len(str(a))==14 for a in t[:,5]])
assert v.sum()==37 and s.sum()==1
V=ind(t[v,cols]);S=ind(t[s,cols])
X=control(np.ones(102,bool),age,sex,lot,g)
partial=stats.pearsonr(S-X@fit(X,S),V-X@fit(X,V)).statistic
check('BA39_VGF_SST14_r',partial,table('vgf_familias').query("tipo=='VGF' and control=='grupo'").r.item(),102)
C=control(np.isin(g,['Resilient','Dementia']),age,sex,lot)
for m,o in [('VGF',V),('SST14',S)]:group_test('BA39',m,o,g,'Resilient','Dementia',C)
u=data(10);d=data(1,0)[1:]
cols=[list(u[0]).index(i) for i in d[:,0]]
assert len(set(cols))==165 and np.array_equal(u[4,cols],d[:,2]) and np.array_equal(u[3,cols].astype(float),d[:,1].astype(float))
g=d[:,3];lot=u[1,cols]
assert sum(g!=u[2,cols])==7
w=u[u[:,1]=='GN_VGF'][:,cols]
r=pd.DataFrame(w).apply(pd.to_numeric,errors='coerce').dropna().to_numpy(float)
assert len(r)==11
C=control(np.isin(g,['AD-Resilient','AD_DEM']),d[:,1],d[:,2],lot)
group_test('LCR','VGF',ind(r),g,'AD-Resilient','AD_DEM',C)
pd.DataFrame(checks,columns=['medida','n','Calamine','XML','error_abs']).to_csv(base/'res'/'quinn_verificado.tsv',sep='\t',index=False)
