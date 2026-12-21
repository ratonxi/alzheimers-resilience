from evolucion import *
from tarea import loo
def repeat():
 a=result('tarea');b1=result('tarea_tercera')
 d=a[a.calidad==1].merge(b1[b1.calidad==1],on='id',suffixes=['2','3'],validate='1:1')
 e=read('visitas').set_index('id')
 d['intervalo']=d.id.map(e.intervalo_irm)
 print('válidos',len(a),a.calidad.sum(),b1.calidad.sum(),len(d),d.intervalo.median())
 rng=np.random.default_rng(413122);rows=[]
 for col in ['auc','frecuencia','estable','fd','limpia','estricta']:
  q=d[[col+'2',col+'3']].dropna()
  x,y=q.to_numpy().T;i=rng.integers(len(q),size=(9999,len(q)))
  u=stats.rankdata(x[i],axis=1);v=stats.rankdata(y[i],axis=1)
  u-=u.mean(1,keepdims=True);v-=v.mean(1,keepdims=True)
  bs=(u*v).sum(1)/np.sqrt((u*u).sum(1)*(v*v).sum(1))
  rho,p=stats.spearmanr(x,y)
  rows.append(dict(medida=col,n=len(x),media2=x.mean(),media3=y.mean(),r=stats.pearsonr(x,y).statistic,rho=rho,p=p,lo=np.quantile(bs,.025),hi=np.quantile(bs,.975)))
 write(d[['id','intervalo','auc2','auc3','frecuencia2','frecuencia3','estable2','estable3','fd2','fd3']],'repeticion_puntos')
 write(rows,'repeticion')
 print(pd.DataFrame(rows).round(3).to_string(index=False))
def pairs():
 # Los tres contrastes usan las mismas personas con al menos dos escenas de cada clase por serie.
 rows=[]
 for group in ['','_tercera','_validacion']:
  z=np.load(data/('similitudes'+group+'.npz'))
  valid=result('tarea'+group)
  vals=[]
  for j,sub in enumerate(z['id']):
   if not valid.loc[valid.id==sub,'calidad'].iat[0]:continue
   Q=z['Q'][j];y=z['y'][j]
   if min([(y.reshape(3,32)==k).sum(1).min() for k in [1,2,3]])<2:continue
   row=[]
   for a,b1 in [(1,2),(1,3),(2,3)]:
    labels=np.where(y==a,1,np.where(y==b1,3,4))
    row.append(loo(Q,labels,True)[0].mean())
   vals.append(row)
  v=np.array(vals);rng=np.random.default_rng(45323);bs=v[rng.integers(len(v),size=(9999,len(v)))].mean(axis=1)
  for j,contrast in enumerate(['seguro_dudoso','seguro_olvido','dudoso_olvido']):
   rows.append(dict(serie=group[1:] if group else 'inicial',n=len(v),contraste=contrast,auc=v[:,j].mean(),lo=np.quantile(bs[:,j],.025),hi=np.quantile(bs[:,j],.975)))
 write(rows,'contrastes');print(pd.DataFrame(rows).round(4).to_string(index=False))
def post():
 a=sample();d=a[a.grupo==1].copy()
 # Análisis posteriores al resultado agregado. Mantener el mismo conjunto de personas.
 extra=[]
 for code in ['his','nom','pal']:
  q=code+'2';r=code+'3'
  for var,y,new in [('inmediato','inm_'+r,['inm_'+q]),('demorado',r,[q]),('condicionado',r,[q,'inm_'+q,'inm_'+r])]:
   m,_=score(d,y,'auc',[k for k in base if k!='mem2']+new,code+'_'+var)
   extra.append(m)
 d['sin_historia2']=((d.pal2-5.5)/2.5+(d.nom2-22)/9)/2
 d['sin_historia3']=((d.pal3-5.5)/2.5+(d.nom3-22)/9)/2
 for key,s,x,c,y in [('sin_historia',d,'auc',[k for k in base if k!='mem2']+['sin_historia2'],'sin_historia3'),('sin_top_amiloide',d[d.amiloide<d.amiloide.nlargest(3).min()],'auc',base,'mem3'),('sin_top_interaccion',d[d.amiloide<d.amiloide.nlargest(3).min()],'producto',base+['auc'],'mem3'),('edad_curva',d.assign(edad2=(d.edad-65)**2),'auc',base+['edad2'],'mem3'),('con_techo',d,'auc',base+['mmse2'],'mem3'),('tiempo_y_orden',d,'auc',base+['orden','movimiento','tsnr'],'mem3')]:
  extra.append(score(s,y,x,c,key)[0])
 results=pd.DataFrame(extra)
 results['holm']=adjust(results.p)
 write(results,'exploratorio')
 print(results[['test','n','r','p','holm']].round(4).to_string(index=False))
 # La relación con las etiquetas reales frente a las rotadas, manteniendo fijas las personas.
 zz=np.load(data/'similitudes.npz')
 rng=np.random.default_rng(411213);null=[]
 for j,s in enumerate(zz['id']):
  if not np.isfinite(zz['Q'][j]).all() or a.loc[a.id==s,'gl'].iat[0]<10:continue
  shifts=rng.integers(0,32,(2000,3,1));shifts[0]=0
  if s not in set(d.id):continue
  y=zz['y'][j].reshape(3,32)
  perm=np.take_along_axis(y[None,:,:],(np.arange(32)[None,None,:]-shifts)%32,axis=2)
  null.append(loo(zz['Q'][j],perm)[0].mean(axis=1))
 null=np.array(null);assert np.allclose(null[:,0],d.auc)
 nv=partial(d.mem3,null,des(d,base))[0]
 print('Rotaciones pronóstico',nv[0],np.mean(np.abs(nv)>=np.abs(nv[0])))
 write(pd.DataFrame(dict(iteracion=np.arange(len(nv)),r=nv)),'rotaciones_memoria')
if __name__=='__main__':
 import sys
 for cmd in sys.argv[1:] or ['post','repeat','pairs']:{'post':post,'repeat':repeat,'pairs':pairs}[cmd]()
