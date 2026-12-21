from pathlib import Path
import numpy as np,pandas as pd,itertools,sys
from scipy import stats
from statsmodels.stats.multitest import multipletests
from scipy.linalg import pinv
w=Path(__file__).resolve().parent
data=w/'entrada'
out=w/'resultados';out.mkdir(exist_ok=True)
def write(t,name):
 t.to_csv(out/(name+'.csv'),encoding='utf-8-sig',decimal=',',sep=';',index=False,float_format='%.10g')
def tabla(name):return pd.read_csv(out/(name+'.csv'),encoding='utf-8-sig',sep=';',decimal=',')
z=pd.read_csv(data/'seattle.csv')
a=z[z.act==1].reset_index(drop=True).copy()
e=np.load(data/'arn.npz')
assert np.array_equal(e['ids_sea'],z.id) and len(a)==69
regions=['MTG','HIP','DFC','STG']
tau=['tau_'+c for c in regions]
ab=['ab_'+c for c in regions]
qcols=tau+ab
est=['braak','thal','cerad']
base=['edad','mujer','estudios']+est
cop=['late','lewy','microinfartos','arteriolas','caa']
histo=['neun','iba','activa','gfap']
tech=['rin','pmi','profundidad']
a['profundidad']=np.log(a.umis)
a['media_tau']=np.mean(np.log1p(a[tau]),axis=1)
a['media_ab']=np.mean(np.log1p(a[ab]),axis=1)
x=a.copy()
x[qcols]=np.log1p(a[qcols])
x[histo]=np.log(a[histo])
x['activa']=a.activa/a.iba
x['seguimiento']=a.anos_visitas
m0=base
m1=m0+qcols
m2=m1+cop
m3=m2+histo
m4=m2+tech
cols={'estadios':m0,'areas':m1,'otras':m2,'celulas':m3,'tecnica':m4,'arn':m4}
names=list(cols)
contrastes=[('estadios','areas'),('areas','otras'),('otras','celulas'),('tecnica','arn')]
def standard(z):
 z=np.asarray(z,float);s=z.std(0)
 return (z-z.mean(0))/np.where(s<1e-10,1,s)
def design(df,kk):
 return np.column_stack([np.ones(len(df)),standard(df[kk])])
def resid(X,y):return y-X@(np.linalg.pinv(X)@y)
def partial(y,v,cov):
 c=np.array(cov);df=len(y)-np.linalg.matrix_rank(c)-1
 b=resid(c,np.asarray(v));h=resid(c,np.asarray(y))
 r=h@b/np.sqrt((h@h)*(b*b).sum(axis=0))
 p=2*stats.t.sf(abs(r)*np.sqrt(df/np.maximum(1e-12,1-r**2)),df)
 return r,p
def adjust(p,how='holm'):return multipletests(p,method=how)[1]
