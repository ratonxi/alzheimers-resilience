"""Reanalizar las lecturas de corriente y la modulación presináptica en corteza humana. Figuras 2, 3 y 5."""
from pathlib import Path
import numpy as np,pandas as pd,itertools
from scipy import stats
SOURCE='PMC12056048__41467_2025_59262_MOESM4_ESM.xlsx'
ID='Animal/Case_ID'
def permut(y):
 if len(y)>17:return np.nan
 x=np.array(list(itertools.product([-1,1],repeat=len(y))))
 return (abs(x@y)>=abs(y.sum())-1e-10).mean()
def describe(x,center=0.):
 v=np.array(x,float);w=v-center;n=len(v);assert np.isfinite(v).all()
 if n>1:k=stats.t.ppf(.975,n-1)*stats.sem(v)
 else:k=np.nan
 lo=(v.sum()-v)/(n-1)if n>1 else np.zeros(1)+np.nan
 return dict(n_personas=n,media=np.mean(v),mediana=np.median(v),li=v.mean()-k,ls=v.mean()+k,superior=(w>0).sum(),inferior=(w<0).sum(),igual=(w==0).sum(),min_loo=lo.min(),max_loo=lo.max(),p_signos=stats.binomtest((w>0).sum(),(w!=0).sum()).pvalue if (w!=0).any()else 1.,p_flip=permut(w))
def run(src,out):
 maps={'Figure 2 & 3':{'pico':11,'densidad':12,'tonica':13,'lenta':16,'subida':17,'descenso':18,'carga':19},
       'Figure 5':{'EPSC_L1':10,'EPSC_L4':11,'EPSC_L5':12,'PPR_L1':22,'PPR_L4':23,'PPR_L5':24}}
 tables=pd.read_excel(src/SOURCE,sheet_name=list(maps),engine='calamine')
 rows=[];cross=[];age=[];man=[]
 for label,components in maps.items():
  b=tables[label]
  d=b[b.Species.eq('Human')].copy()
  assert d.Group.eq('Control').all()
  for name,k in components.items():
   r=d[[ID,'Layer','Age']].copy()
   r['Age']=pd.to_numeric(r.Age,errors='raise').astype(float)
   r['y']=pd.to_numeric(d.iloc[:,k],errors='coerce')
   man.append(dict(hoja=label,medida=name,columna=d.columns[k],n=len(r),faltan_original=d.iloc[:,k].isna().sum(),faltan_total=r.y.isna().sum()))
   r=r.dropna(subset=['y'])
   center=100. if label=='Figure 5'else 0.
   for layer,z in r.groupby('Layer'):
    u=z.groupby(ID)[['y','Age']].mean()
    if not len(u):continue
    rows.append(dict(hoja=label,medida=name,capa=layer,celulas=len(z),media_celulas=z.y.mean(),centro=center,**describe(u.y,center)))
    if len(u)>=6:
     p=stats.spearmanr(u.y.to_numpy(float),u.Age.to_numpy(float))
     age.append(dict(hoja=label,medida=name,capa=layer,n=len(u),rho=p.statistic,p=p.pvalue))
   both=r.pivot_table(index=ID,columns='Layer',values='y',aggfunc='mean')
   if {'L23','L5'}.issubset(both.columns):
    u=both.dropna(subset=['L23','L5'])
    if len(u):cross.append(dict(hoja=label,medida=name,mediaL23=u.L23.mean(),mediaL5=u.L5.mean(),**describe(u.L23-u.L5)))
 for nm,t in [('resumen',rows),('pares',cross),('edad',age),('fuente',man)]:
  v=pd.DataFrame(t)
  v.to_csv(out/('r7_corriente_'+nm+'.tsv'),sep='\t',index=False)
 print(pd.DataFrame(rows)[['medida','capa','celulas','n_personas','media_celulas','media','mediana','li','ls']].round(2).to_string(index=False))
if __name__=='__main__':run(Path('fuentes'),Path('res'))
