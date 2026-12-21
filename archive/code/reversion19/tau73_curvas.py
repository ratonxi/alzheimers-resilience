"""Reanalysis of public aggregate and animal-level spreadsheets. No executable files are fetched by this reader."""
from pathlib import Path
import numpy as np,pandas as pd,hashlib,itertools,sys
from scipy import stats
D=Path(__file__).parent.resolve()
F=D/'fuentes';R=D/'res'
def get(tag,sheet=0):
 files=list(F.glob('tau73_15044305_Figure'+tag+'*.xls'))
 assert len(files)==1,files
 p=files[0];meta=pd.read_csv(R/'tau73_indice_15044305.tsv',sep='\t').set_index('archivo')
 assert hashlib.md5(p.read_bytes()).hexdigest()==meta.at[p.name,'md5']
 return pd.read_excel(p,engine='calamine',sheet_name=sheet)
def out(t,name):
 if not isinstance(t,pd.DataFrame):t=pd.DataFrame(t)
 p=R/('tau73_'+name+'.tsv')
 tmp=p.with_suffix('.nuevo.tsv');t.to_csv(tmp,index=False,sep='\t',lineterminator='\n');tmp.replace(p)
def holm(p):
 p=np.asarray(p);idx=np.argsort(p)
 return np.minimum(1,np.maximum.accumulate(p[idx]*np.arange(len(p),0,-1))[np.argsort(idx)])
def std(x,axis=0):
 y=x-x.mean(axis=axis,keepdims=True)
 return y/np.linalg.norm(y,axis=axis,keepdims=True)
def exact(t):return np.mean(abs(t)>=abs(t[0])-1.e-11,axis=0)
def corrected(t):
 assert t.ndim==2
 return (abs(t).max(1)[:,None]>=abs(t[0])[None,:]-1.e-11).mean(0)
def extract():
 d=get('4I')
 assert len(d)==216 and d.Genotype.nunique()==1
 assert not d.duplicated(['ID','BurstLength','BurstThreshold']).any()
 assert (d.groupby('ID')[['HMW','LMW']].nunique()==1).all().all()
 a=d.groupby('ID')[['HMW','LMW']].first()
 y=d.pivot(index='ID',columns=['BurstThreshold','BurstLength'],values='Data').sort_index(axis=1)
 centered=d.pivot(index='ID',columns=['BurstThreshold','BurstLength'],values='CenteredData').sort_index(axis=1)
 assert y.shape==(6,36) and y.index.equals(a.index) and centered.index.equals(y.index)
 assert np.isfinite(y).all().all()
 cols=y.columns
 assert np.ptp((y-centered).to_numpy(),axis=0).max()<1.e-11
 p=get('4FG')
 t=p.loc[p.Condition.str.contains('Dox'),['PelletHT7','SupernatentHT7','NormCAV23','LysatesHT7']].copy()
 assert t.shape==(6,4)
 # Check both quantities, not the order of the rows, before aligning further columns.
 e=np.max(abs(t.iloc[:,0:2].to_numpy()[:,None,:]-a.to_numpy()[None,:,:]),axis=2)<1.e-7
 assert np.all(e.sum(0)==1)and np.all(e.sum(1)==1)
 a['Cav']=t.NormCAV23.to_numpy()[e.argmax(0)]
 a['Lys']=t.LysatesHT7.to_numpy()[e.argmax(0)]
 return a,y.to_numpy(),centered.to_numpy(),np.array([round(u*1000)for u,j in cols]),np.array([j for u,j in cols],int)
def pearson():
 a,y,z,t,l=extract()
 perm=np.array(list(itertools.permutations(range(6))))
 assert len(perm)==720
 tests=[];means=[];rho={};features={}
 masks={'todas':np.ones_like(t,bool),'4ms':t==4,'rapidas_largas':(t<=6)&(l>=4),'lentas_cortas':(t>=10)&(l<=3)}
 for j in range(2,6):masks['longitud_'+str(j)]=l==j
 for j in range(4,13):masks['ms_'+str(j)]=t==j
 for mol in ['HMW','LMW','Cav','Lys']:
  x=a[mol].to_numpy()
  ps=std(x)[perm]@std(y);r=ps[0];p=2*stats.t.sf(abs(r)*np.sqrt(4/(1-r*r)),4)
  qs=std(stats.rankdata(x))[perm]@std(stats.rankdata(y,axis=0))
  rho[mol]=ps
  assert np.max(abs(r-std(x)@std(z)))<1.e-8
  if mol=='HMW':
   for i,arr in enumerate([r,p]):
    ref=get('4J',i)
    assert np.allclose(t[::4],ref.BurstThreshold.str.removesuffix('s').astype(float)*1.e3)
    v=ref.iloc[:,:4].to_numpy().reshape(-1)
    assert abs(arr-v).max()<1.e-8,(v-arr).max()
    print('Mayor discrepancia en 4J',i,np.max(abs(arr-v)))
  loo=np.stack([std(np.delete(x,k))@std(np.delete(y,k,axis=0))for k in range(6)])
  stats0=pd.DataFrame(dict(variable=mol,ms=t,disparos=l,pearson=r,p_pearson=p,p_holm=holm(p),p_exacta=exact(ps),p_max36=corrected(ps),
       r_min_5=loo.min(0),r_max_5=loo.max(0),spearman=qs[0],p_rangos=exact(qs),p_max36_rangos=corrected(qs),
       ceros=(y==0).sum(0),media=y.mean(0),sd=y.std(0,ddof=1)))
  tests.append(stats0)
  features[mol]={k:ps[:,m].mean(1)for k,m in masks.items()}
  for label,e in [('gradiente_umbral',t-8.),('gradiente_longitud',l-3.5),('interaccion',(t-8.)*(l-3.5))]:
   features[mol][label]=ps@e/(e@e)
  features[mol]['diferencia_cuadrantes']=features[mol]['rapidas_largas']-features[mol]['lentas_cortas']
  features[mol]['correlacion_media_bruta']=std(x)[perm]@std(y.mean(1))
  features[mol]['correlacion_media_estandar']=std(x)[perm]@std(std(y).mean(1))
 r=pd.concat(tests,ignore_index=True)
 r['p_max144']=corrected(np.column_stack(list(rho.values())))
 features['HMW-LMW']={k:v-features['LMW'][k]for k,v in features['HMW'].items()}
 for mol in features:
  feats=features[mol]
  pp=exact(np.column_stack(list(feats.values())))
  for (label,b),p,p1 in zip(feats.items(),pp,holm(pp),strict=True):
   means.append(dict(variable=mol,contraste=label,observado=b[0],p_simultanea_nula_global=p,p_holm=p1))
 out(r,'curvas');out(means,'promedios')
 print(r.query("variable=='HMW' and (ms==4 or p_pearson<0.03)")[['ms','disparos','pearson','p_pearson','p_exacta','p_max36','p_holm','r_min_5','r_max_5','spearman','p_rangos']].round(5).to_string(index=False))
 print(pd.DataFrame(means).query('variable in ["HMW","LMW"] and contraste in ["todas","rapidas_largas","gradiente_umbral","gradiente_longitud","interaccion","correlacion_media_bruta"]').round(6).to_string(index=False))
 print('desviación en el centrado',np.max(abs(z.mean(axis=0))),np.max(abs((y-z)-(y-z).mean(0))))
 print(a.corr().round(4).to_string())
if __name__=='__main__':pearson()
