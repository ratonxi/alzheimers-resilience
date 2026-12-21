from evolucion import *
def construir(d,pred,y):
 z=d[pred].to_numpy(float)
 mu=z.mean(axis=0);sd=z.std(axis=0)
 X=np.column_stack([np.ones(len(z)),(z-mu)/sd])
 L=np.eye(X.shape[1])*len(X)*.1;L[0,0]=0
 beta=np.linalg.solve(X.T@X+L,X.T@d[y].to_numpy(float))
 return dict(n=len(X),columnas=pred,media=mu.tolist(),escala=sd.tolist(),coef=beta.tolist(),y=y)
def lock():
 a=sample();d=a[a.grupo==1]
 assert len(d)==81
 pack={'ids':d.id.to_list()}
 for y in ['mem3','his3']:
  c=[i for i in base if i!='amiloide']
  if y=='his3':c[c.index('mem2')]='his2'
  pack[y]=[construir(d,c,y),construir(d,c+['auc'],y)]
 return pack
def locked():
 pack=lock()
 p=data/'modelo_fijado.json'
 if p.exists():
  original=json.loads(p.read_text('utf8'))
  assert original['ids']==pack['ids']
  for y in ['mem3','his3']:
   for j in [0,1]:
    for k in ['media','escala','coef']:assert np.allclose(pack[y][j][k],original[y][j][k],atol=1e-8)
  return original
 p.write_text(json.dumps(pack,indent=2))
 return pack
def predict(model,d):
 x=d[model['columnas']].to_numpy()
 t=(x-np.array(model['media']))/np.array(model['escala'])
 return np.column_stack([np.ones(len(t)),t])@np.array(model['coef'])
def eval_new(df,pack,y,tag,rng):
 m0,m1=pack[y]
 Y=df[y].to_numpy(float);P=predict(m0,df);F=predict(m1,df)
 assert np.isfinite(Y+P+F).all()
 def improve(i):return 100*(1-((Y-F)[i]**2).sum(axis=-1)/((Y-P)[i]**2).sum(axis=-1))
 v=improve(np.arange(len(Y)))
 samples=rng.integers(len(Y),size=(9999,len(Y)))
 b=improve(samples)
 cov=des(df,m0['columnas']);A=df.auc.to_numpy()
 r,p=partial(Y,A,cov)
 dfree=len(Y)-np.linalg.matrix_rank(cov)-1
 ci_r=ci(r,dfree) if dfree>1 else (np.nan,np.nan)
 z=dict(test=tag,n=len(Y),mejora=v,lo=np.quantile(b,.025),hi=np.quantile(b,.975),
    rmse0=np.mean((Y-P)**2)**.5,rmse=np.mean((Y-F)**2)**.5,mae0=np.abs(Y-P).mean(),mae=np.abs(Y-F).mean(),
    r=r,rlo=ci_r[0],rhi=ci_r[1],p=p,media_edad=df.edad.mean(),mediana_anos=df.intervalo.median(),
    mejor=int((abs(Y-P)>abs(Y-F)).sum()))
 return z,pd.DataFrame(dict(test=tag,id=df.id,edad=df.edad,y=Y,x=A,pred0=P,pred1=F,x_aj=resid(cov,A),y_aj=resid(cov,Y)))
def transfer():
 pack=locked()
 a=read('visitas_validacion').merge(result('tarea_validacion'),on='id',validate='1:1')
 assert set(a.id).isdisjoint(pack['ids']) and not a.amiloide.notna().any()
 mask=a[pack['mem3'][1]['columnas']+['mem3']].notna().all(axis=1)
 a['grupo']=((a.calidad==1)&mask).astype(int)
 d=a.loc[a.grupo==1].copy()
 print('muestra',len(a),a.calidad.sum(),len(d),'mayores',(d.edad>=60).sum(),'edad',d.edad.min(),d.edad.max())
 write(a,'personas_validacion')
 rng=np.random.default_rng(413850)
 tests=[(d,'mem3','memoria'),(d,'his3','historias')]
 if (d.edad>=60).sum()>=18:tests.append((d[d.edad>=60],'mem3','mayores'))
 rows=[];points=[]
 for f,y,key in tests:
  row,p=eval_new(f,pack,y,key,rng)
  rows.append(row);points.append(p)
 write(rows,'validacion');write(pd.concat(points),'nuevas_predicciones')
 print(pd.DataFrame(rows).round(4).to_string(index=False))
if __name__=='__main__':
 import sys
 if 'fijar' in sys.argv:
  pack=locked()
  print(len(pack['ids']),'personas',pack['mem3'][1]['columnas'],pack['mem3'][1]['coef'][-1])
 else:transfer()
