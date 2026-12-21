"""Comprobación de S1 y S3 con analizador XML, por código de columna y filas recalculadas."""
from pathlib import Path
import numpy as np,pandas as pd,zipfile
from scipy import stats
from mapa_columnas import rows,shared
base=Path(__file__).parent.resolve()
def raw(k,keep=None):
 with zipfile.ZipFile(base/'literatura'/f'NIHMS1697078-supplement-Table_S{k}.xlsx') as f:
  x=rows(f,1,shared(f));head=next(x)
  while not head or 'projid' not in head.values() and 'ProteinID' not in head.values():head=next(x)
  a=[]
  for row in x:
   if not row:continue
   if keep and row.get('D') not in keep:continue
   a.append({h:row.get(key) for key,h in head.items() if h and h not in ['Apoe_genotype','projid']})
 return pd.DataFrame(a)
def verify():
 meta=raw(1).sort_values('Code').reset_index(drop=True)
 syn=['SNAP25','STXBP1','SYT1','SYP','SYN1','SYN2']
 Y=raw(3,syn+['VGF','SST','NPTX2'])
 signals={}
 for item in syn+['VGF','SST','NPTX2']:
  block=Y.loc[Y.GeneName==item,meta.Code].apply(pd.to_numeric,errors='coerce')
  if item=='SST':
   assert block.notna().sum(axis=1).item()==83
   continue
  v=np.log2(block.dropna().to_numpy(float).T)
  signals[item]=stats.zscore(np.median(stats.zscore(v,axis=0),axis=1))
 idx=np.where(pd.to_numeric(meta.Braak_score)>4)[0]
 assert len(idx)==50 and len(meta)==100
 syn1=stats.zscore(np.median(np.column_stack([signals[k] for k in syn]),axis=1))
 q=meta.iloc[idx].copy()
 cov=q[['Age_at_death','Education','Post_mortem_interval','Global_pathology_score']].to_numpy(float)
 b=pd.get_dummies(q.Batch,dtype=float).to_numpy()
 sex=q.Sex.to_numpy()=='M'
 y=q.Global_cognition_last_visit.to_numpy(float)
 t=pd.read_csv(base/'res/sinaptica_ajustes.tsv',sep='\t')
 out=[]
 for k in ['VGF','NPTX2']:
  for control in ['principal','sinapsis']:
   C=np.c_[b,sex,cov]
   if control=='sinapsis':C=np.c_[C,syn1[idx]]
   x=signals[k][idx]
   design=np.c_[x,C]
   def fit(a,d):return np.linalg.lstsq(a,d,rcond=None)[0]
   slope=fit(design,y)[0]
   copies=[]
   for i in range(len(idx)):
    inc=(np.arange(len(idx))!=i)
    copies.append(fit(design[inc],y[inc])[0])
   se=np.linalg.norm(np.array(copies)-slope)
   p=2*stats.t.sf(abs(slope)/se,len(idx)-np.linalg.matrix_rank(design))
   r=np.corrcoef(x-C@fit(C,x),y-C@fit(C,y))[0,1]
   a=t.query("fuente=='S3' and muestra=='alta' and respuesta=='cog' and senal==@k and ajuste==@control")
   for name,value in [('beta',slope),('p_hc3',p),('r',r)]:
    v0=a[name].item()
    assert abs(value-v0)<1.e-8
    out.append([k,control,name,v0,value,abs(value-v0)])
 w=pd.DataFrame(out,columns=['senal','ajuste','medida','calamine','xml','error_abs'])
 print(w.shape,w.error_abs.max())
 w.to_csv(base/'res/sinaptica_verificacion.tsv',sep='\t',index=False)
if __name__=='__main__':verify()
