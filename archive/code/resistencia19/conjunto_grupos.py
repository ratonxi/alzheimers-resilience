"""Comparación descriptiva de familias de predictores con selección en cada partición interna."""
from volumen import conjunto,save,np,pd,COV
from lamp5_modelo import features_actual
from collections import Counter
import itertools
Y=['memoria','casi']
IT='Inferior Temporal Cortex Volume'
NREP=200
def design():
 _,_,t=conjunto()
 _,bank=features_actual()
 cols=[k for k in t if k.endswith(' Cortex Volume') and k not in ['Hemisphere Cortex Volume','Parahippocampal Cortex Volume']]+['Hippocampus Volume']
 assert len(cols)==33 and t[cols].to_numpy().min()>0
 A=np.log(t[cols].to_numpy())
 C=np.column_stack([np.ones(len(t)),t[COV].values,np.log(t.corteza)])
 panel={k:x.loc[t.index] for k,x in bank.items()}
 assert list(panel['ARN'].columns)==list(panel['ATAC'].columns) and len(panel['ARN'].columns)==45
 assert np.allclose(t.ARN,panel['ARN'].Sst) and np.allclose(t.razon_ARN,panel['ARN']['Sst/Lamp5'])
 return t[Y].to_numpy(),C,A,cols,panel,t.puntuacion.to_numpy()
def train(C,M,Y0,idx):
 # El algoritmo recibe únicamente las respuestas de las personas de entrenamiento.
 x=C[idx];z=M[idx]
 assert len(x)==len(Y0)
 xx=np.linalg.pinv(x)
 H=np.eye(len(x))-x@xx
 base=H@Y0
 r=H@z
 length=np.linalg.norm(r,axis=0);assert min(length)>1.e-7
 R=r/length
 V=R.T@base
 D=H.diagonal()[:,None]-R**2
 assert D.min()>1.e-8
 err0=base/H.diagonal()[:,None]
 err=(base[:,None,:]-R[:,:,None]*V[None,:,:])/D[:,:,None]
 a=R[:,:33];b=R[:,33:78];dot=a.T@b
 den=1.-dot**2
 assert den.min()>1.e-5
 h=a[:,:,None];l=b[:,None,:]
 W=(l-h*dot)/np.sqrt(den)
 lev=D[:,:33,None]-W**2
 assert lev.min()>1.e-8
 scores=[]
 for y in range(2):
  res=base[:,y,None]-a*V[:33,y]
  gamma=(V[33:78,y][None,:]-dot*V[:33,y,None])/np.sqrt(den)
  ee=(res[:,:,None]-W*gamma)/lev
  scores.append(np.mean(ee**2,axis=0).ravel())
 risk=np.concatenate([(err0**2).mean(axis=0)[None,:],(err**2).mean(axis=0)[:78],np.stack(scores,axis=1)])
 assert risk.shape==(1564,2) and np.isfinite(risk).all()
 return risk
choices=[()]+[(i,) for i in range(78)]+list(itertools.product(range(33),range(33,78)))
def select(risk):
 av=int(risk[:34].argmin())
 c=int(np.argmin(np.r_[risk[0],risk[34:79]]))
 cell=0 if c==0 else c+33
 rest=np.arange(34,79) if av==0 else np.arange(79+(av-1)*45,79+av*45)
 pick=np.r_[av,rest];con=int(pick[risk[pick].argmin()])
 return {'base':(), 'volumen':choices[av],'celular':choices[cell],'una':choices[risk[:79].argmin()],
     'libre':choices[risk.argmin()],'despues':choices[con],'con_indice':choices[av]+(78,)}
def fitpredict(C,M,y,tr,te,indices):
 X=np.column_stack([C,M[:,list(indices)]])
 b=np.linalg.lstsq(X[tr],y,rcond=None)[0]
 return X[te]@b
def check(C,M,Y0,tr,te,risk):
 # Reajuste directo con cada persona fuera. Cambiar todas las respuestas del grupo de prueba.
 alt=Y0.copy();alt[te]=np.pi*1.e5
 assert np.array_equal(train(C,M,alt[tr],tr),risk)
 for y in range(2):
  for j in sorted({0,1,16,33,34,41,78,79,80,900,1563,risk[:,y].argmin()}):
   ix=choices[j]
   p=np.array([fitpredict(C,M,Y0[tr[tr!=k],y],tr[tr!=k],[k],ix)[0] for k in tr])
   assert abs(np.mean((Y0[tr,y]-p)**2)-risk[j,y])<1.e-10
  for i in select(risk[:,y]).values():
   assert np.array_equal(fitpredict(C,M,Y0[tr,y],tr,te,i),fitpredict(C,M,alt[tr,y],tr,te,i))
def compare(scores,Y0,source):
 rs=[];reps=[]
 for y,name in enumerate(Y):
  E={k:v[:,:,y]-Y0[None,:,y] for k,v in scores.items()}
  for model,e in E.items():
   for ref in ['base','volumen']:
    if ref==model:continue
    tag=dict(objetivo=name,fuente=source,modelo=model,referencia=ref)
    b=E[ref]
    r0=np.sqrt((b**2).mean(axis=1));r=np.sqrt((e**2).mean(axis=1))
    v0=np.sqrt((b**2).mean());v=np.sqrt((e**2).mean())
    delta=100*(1.-r/r0)
    low,med,high=np.quantile(delta,[.05,.5,.95])
    rs.append(dict(**tag,n=e.shape[1],repartos=len(e),rmse0=v0,rmse=v,mejora=100*(1-v/v0),p05=low,p50=med,p95=high,
       repartos_mejores=int((r<r0).sum()),fav=int(((e**2).mean(axis=0)<(b**2).mean(axis=0)).sum()),
       mae0=abs(b).mean(),mae=abs(e).mean(),mediana=np.median(abs(e))))
    for j in range(len(r)):reps.append(dict(**tag,reparto=j+1,rmse0=r0[j],rmse=r[j],mejora=delta[j]))
 return rs,reps
def main():
 target,C,A,regions,panel,ind=design()
 rng=np.random.default_rng(202612198)
 n=len(target);assert n==43
 groups=[np.array_split(rng.permutation(n),5) for i in range(NREP)]
 full=np.arange(n)
 hist=Counter();results=[];allrep=[]
 for source,V in panel.items():
  names=regions+list(V.columns)+['Puntuacion']
  Z=np.column_stack([A,V.to_numpy(),ind])
  assert Z.shape==(43,79)
  scores={k:np.full((NREP,n,2),np.nan) for k in select(np.arange(1564))}
  for rep,subsets in enumerate(groups):
   for j,te in enumerate(subsets):
    tr=full[~np.isin(full,te)]
    r=train(C,Z,target[tr],tr)
    if rep in [0,19,199] and j==0:check(C,Z,target,tr,te,r)
    for y,name in enumerate(Y):
     opts=select(r[:,y])
     for model,ix in opts.items():
      pred=fitpredict(C,Z,target[tr,y],tr,te,ix)
      assert np.isnan(scores[model][rep,te,y]).all()
      scores[model][rep,te,y]=pred
      v=next((names[i] for i in ix if i<33),'ninguno')
      m=next((names[i] for i in ix if i>=33),'ninguna')
      hist[(name,source,model,v,m)]+=1
  assert all(np.isfinite(v).all() for v in scores.values())
  if source=='ARN':baseline={k:scores[k] for k in ['base','volumen','con_indice']}
  else:assert all(np.allclose(v,scores[k]) for k,v in baseline.items())
  rs,reps=compare(scores,target,source);results+=rs;allrep+=reps
  print('Comparada',source,flush=True)
 counts=pd.DataFrame([list(k)+[v] for k,v in hist.items()],columns=['objetivo','fuente','modelo','volumen','medida','rondas'])
 assert set(counts.groupby(['objetivo','fuente','modelo']).rondas.sum())=={1000}
 df=pd.DataFrame(results)
 save(df,'conjunto_grupos');save(counts,'conjunto_opciones');save(pd.DataFrame(allrep),'conjunto_repartos')
 print(df.query("objetivo=='memoria' and fuente=='ARN' and referencia=='volumen'")[['modelo','rmse0','rmse','mejora','p05','p50','p95','repartos_mejores','fav','mae0','mae']].round(5).to_string(index=False),flush=True)
if __name__=='__main__':main()
