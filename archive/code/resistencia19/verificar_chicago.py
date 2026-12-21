"""Lectura directa independiente de S2 y S13, con remuestreo de personas por bloque."""
from pathlib import Path
import numpy as np,pandas as pd,sys
D=Path(__file__).resolve().parent
sys.path.insert(0,'data/resistencia_20261219/vendor')
from python_calamine import CalamineWorkbook
def raw_inputs():
 def get(k,i=0):
  a=CalamineWorkbook.from_path(str(D/'literatura'/f'js2c00341_si_{k:03}.xlsx'))
  return a.get_sheet_by_index(i).to_python()
 t=get(4)
 cl=pd.DataFrame(t[1:],columns=t[0]).set_index('projid')
 cl.index=pd.to_numeric(cl.index).astype('int64')
 p=np.asarray(get(15,1),dtype=object)
 cols=np.arange(27,129)
 assert np.all(p[0,cols]!='') and len(cl)==102 and cl.index.is_unique
 q=cl.loc[p[1,cols].astype('int64')].reset_index(drop=True)
 assert (q.class1==p[3,cols]).all() and (q.TMTplex_column==p[8,cols]).all()
 m=[]
 for k in ['VGF','SST','CHGA','CHGB','SCG2','SCG3']:
  subset=p[p[:,2]=='GN_'+k]
  if k=='SST':subset=subset[np.array([len(str(v))==14 for v in subset[:,5]])]
  m.append(subset[:,cols].T.astype('float64'))
 assert [z.shape[1] for z in m]==[37,1,30,37,20,11]
 return q[['TMTplex_column','study','class1','cogn_global_lv']],m
def score(tr,te,x,y,C=None):
 a=np.column_stack([tr,te]);nt=tr.shape[1]
 def z(v):
  p=v[:,:nt]
  return (v-p.mean(axis=1,keepdims=True))/np.maximum(p.std(axis=1,keepdims=True),1.e-10)
 def middle(v):return z(np.median(z(v),axis=-1))
 Z=[middle(v[a]) for v in x]
 g1=z((Z[0]+Z[1])*.5)
 g2=middle(np.stack(Z[2:],axis=-1))
 # Aumentar el diseño con dos filas de penalización. El intercepto se elimina por centrado.
 target=y[tr]
 mu=target.mean(axis=1,keepdims=True)
 u=np.stack([g1,g2],axis=2)
 def fit(v):
  r=v[:,:nt];extra=np.tile(np.eye(v.shape[2]),(len(a),1,1))
  B=np.concatenate([r,extra],axis=1)
  t=np.column_stack([target-mu,np.zeros((len(a),v.shape[2]))])
  b=np.linalg.pinv(B)@t[:,:,None]
  return mu+(v[:,nt:]@b).squeeze(-1)
 if C is None:
  base=mu
  hat=fit(u)
 else:
  c=z(C[a]);base=fit(c);hat=fit(np.concatenate([c,u],axis=-1))
 return np.column_stack([((y[te]-base)**2).sum(axis=1),((y[te]-hat)**2).sum(axis=1)])
def build(n=2499):
 q,allz=raw_inputs();results=[]
 data=pd.read_csv(D/'res'/'control_pred.tsv',sep='\t')
 for name,keep in [('alta',q.class1.isin(['Resilient','Dementia'])),('todos',q.index>=0)]:
  y=q.cogn_global_lv.to_numpy(float)[keep]
  genes=[X[keep] for X in allz]
  for key,field in [('lote','TMTplex_column'),('estudio','study')]:
   blocks=q[field].to_numpy()[keep]
   dd=pd.get_dummies(q.class1[keep],dtype=float).to_numpy()
   rng=np.random.default_rng(954)
   trials={}
   for t in np.unique(blocks):
    ii=np.flatnonzero(blocks==t)
    trials[t]=np.vstack([ii,rng.choice(ii,size=(n,len(ii)))])
   costs=np.zeros((n+1,2))
   grouped=np.zeros((1,2))
   for nm,te in trials.items():
    tr=np.column_stack([u for k,u in trials.items() if k!=nm])
    assert not np.intersect1d(tr,te).size
    grouped+=score(tr[:1],te[:1],genes,y,dd)
    for i in range(0,n+1,64):
     sl=slice(i,i+64)
     costs[sl]+=score(tr[sl],te[sl],genes,y)
   d=data.query("modelo=='libre' and base=='ninguna'")
   v=d[(d.muestra==name)&(d.division==key)].iloc[0]
   rm=np.sqrt(costs[0]/len(y))
   assert np.allclose(rm,[v.rmse_media,v.rmse],atol=1.e-8)
   vals=100*(1-np.sqrt(costs[:,1]/costs[:,0]))
   assert abs(vals[0]-v.mejora_media)<1.e-7
   trip=np.quantile(vals[1:],[.025,.5,.975])
   a,b=np.sqrt(grouped[0]/len(y))
   results.append([name,key,len(y),len(trials),n,*rm,vals[0],*trip,(vals[1:]>0).mean(),a,b,100*(1-b/a)])
   print(name,key,'mejora',round(vals[0],4),'reajuste',trip.round(4),'grupo',round(100*(1-b/a),4),flush=True)
 f=pd.DataFrame(results,columns='muestra division n bloques repeticiones ref rmse mejora li mediana ls frecuencia grupo0 grupo1 mejora_grupo'.split())
 f.to_csv(D/'res'/'chicago_reajuste.tsv',sep='\t',index=False)
if __name__=='__main__':build()
