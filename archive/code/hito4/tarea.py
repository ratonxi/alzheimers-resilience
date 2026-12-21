from estadistica import *
def loo(Q,y,strict=False):
 # Q de 96 x 96. La fila y[0] son etiquetas reales, las demás rotadas dentro de cada serie.
 y=np.asarray(y).reshape(-1,3,32)
 high=y==1;other=y==3 if strict else np.isin(y,[2,3])
 if np.min(high.sum(2))<2 or np.min(other.sum(2))<2:return None,None
 W=(high/high.sum(2,keepdims=True)-other/other.sum(2,keepdims=True)).reshape(-1,96)
 Q=Q.astype(float).copy()
 for j in range(3):
  sl=slice(32*j,32*j+32)
  Q[sl,sl]=0 # ningún ensayo del mismo registro participa en la dirección de predicción
 s=(.5*(W@Q)).reshape(-1,3,32)
 # Prueba equivalente a Mann-Whitney, sin incluir respuestas omitidas ni las dudosas en la variante estricta.
 ranks=stats.rankdata(np.where(high|other,s,np.inf),axis=2,method='average')
 n=high.sum(2);m=other.sum(2)
 auc=((high*ranks).sum(2)-n*(n+1)*.5)/(m*n)
 return auc,s
def residual_gram(Q,m):
 I=np.eye(96)
 for j in range(3):
  sl=slice(32*j,32*j+32)
  z=np.arange(32,dtype=float);z=(z-z.mean())/z.std()
  x=np.column_stack([np.ones(32),z,z**2,m[sl]])
  I[sl,sl]-=x@np.linalg.pinv(x)
 return I@Q@I.T
def activacion(K):
 mat=K.reshape(3,32,3,32).mean(axis=(1,3))
 corr=mat/np.sqrt(np.outer(np.diag(mat),np.diag(mat)))
 return corr[np.triu_indices(3,k=1)].mean()
def aucres(lote=''):
 suf='_'+lote if lote else ''
 q=read('calidad_series'+suf);q['fr']=q.fuera/q.tomos
 z=np.load(data/('similitudes'+suf+'.npz'))
 rng=np.random.default_rng(411213+['','tercera','validacion'].index(lote))
 N=1999
 records=[];allnull=[];preds=[]
 for j,s in enumerate(z['id']):
  sub=q[q.id==s];K=z['K'][j];Q=z['Q'][j];y=z['y'][j].reshape(3,32);m=z['md'][j]
  good=(sub.fd.mean()<=.5 and sub.fr.max()<=.2 and sub.registro.min()>=.95 and sub.gl.min()>=50 and z['n'][j]>=5000)
  mid=(sub.fd.mean()<=.65 and sub.fr.max()<=.4 and sub.registro.min()>=.93 and sub.gl.min()>=30 and z['n'][j]>=3000)
  r=dict(id=s,calidad=int(good),amplia=int(mid),fd=sub.fd.mean(),fr_max=sub.fr.max(),tsnr=sub.tsnr.mean(),reg=sub.registro.min(),gl=sub.gl.min(),vox=z['n'][j],
        alta=(y==1).sum(),baja=(y==2).sum(),olvidadas=(y==3).sum(),omision=(y==4).sum(),frecuencia=(y==1).sum()/(y!=4).sum())
  if not np.isfinite(Q).all() or sub.gl.min()<10:
   assert not good;r['calidad']=r['amplia']=0;records.append(r);continue
  shifts=rng.integers(0,32,(N+1,3,1));shifts[0]=0
  perm=np.take_along_axis(y[None,:,:],(np.arange(32)[None,None,:]-shifts)%32,axis=2)
  assert np.array_equal(perm[0],y)
  a,sc=loo(Q,perm)
  if a is None:
   r['calidad']=r['amplia']=0;records.append(r);continue
  if good:allnull.append(a.mean(1))
  r.update(auc=a[0].mean(),auc1=a[0,0],auc2=a[0,1],auc3=a[0,2],nula=a[1:].mean(),
        p_ind=(1+(a[1:].mean(1)>=a[0].mean()).sum())/(N+1),estable=activacion(K))
  strict,_=loo(Q,y,True);r['estricta']=strict[0].mean() if strict is not None else np.nan
  r['limpia']=loo(residual_gram(Q,m),y)[0].mean()
  r['sin_escala']=loo(K,y)[0].mean()
  r['movimiento']=loo(np.outer(m,m),y)[0].mean()
  tt=np.tile(np.arange(32),3).astype(float);r['orden']=loo(np.outer(tt,tt),y)[0].mean()
  records.append(r)
  for t,(resp,pred) in enumerate(zip(y.flat,sc[0].flat)):
   preds.append(dict(id=s,serie=1+t//32,escena=1+t%32,respuesta=resp,puntuacion=pred,movimiento=m[t],calidad=r['calidad']))
 df=pd.DataFrame(records)
 write(df,'tarea'+suf);write(preds,'escenas'+suf)
 null=np.array(allnull);mu=null.mean(0)
 write(pd.DataFrame(dict(iteracion=np.arange(N+1),auc=mu)),'rotaciones'+suf)
 valid=df[df.calidad==1];rows=[]
 for col in ['auc','estricta','limpia','sin_escala','movimiento','orden','estable','auc1','auc2','auc3']:
  a=valid[col].dropna().to_numpy();boot=rng.choice(a,(9999,len(a))).mean(1)
  row=dict(indicador=col,n=len(a),media=a.mean(),mediana=np.median(a),sd=a.std(ddof=1),lo=np.quantile(boot,.025),hi=np.quantile(boot,.975),mayor_05=(a>.5).sum())
  if col=='auc':
   assert abs(mu[0]-a.mean())<1.e-7
   row.update(p_rot=(1+(mu[1:]>=mu[0]).sum())/(N+1),azar=mu[1:].mean(),azar_lo=np.quantile(mu[1:],.025),azar_hi=np.quantile(mu[1:],.975))
  rows.append(row)
 write(rows,'resumen_tarea'+suf)
 print(pd.DataFrame(rows).round(4).to_string(index=False))
 print('n válidos y flexibles',df.calidad.sum(),df.amplia.sum())
 print('entre series',valid[['auc1','auc2','auc3']].corr().round(2).values)
if __name__=='__main__':
 import sys
 aucres(sys.argv[1] if len(sys.argv)>1 else '')
