from validar import *
from tarea import loo
def verify():
 A=result('personas');V=result('personas_validacion')
 assert A.grupo.sum()==81 and V.grupo.sum()==62 and len(set(A.id)&set(V.id))==0
 assert A.amiloide.notna().all() and V.amiloide.isna().all()
 for group in ['','_tercera','_validacion']:
  task=result('tarea'+group)
  z=np.load(data/('similitudes'+group+'.npz'))
  trial=result('escenas'+group)
  assert len(z['y'])==len(task)
  for j,sub in enumerate(z['id']):
   row=task[task.id==sub].iloc[0]
   if row.calidad==0:continue
   f=trial[trial.id==sub]
   assert np.array_equal(f.respuesta,z['y'][j])
   values=[]
   for count,t in f.groupby('serie'):
    high=t[t.respuesta==1].puntuacion.to_numpy()
    rest=t[t.respuesta.isin([2,3])].puntuacion.to_numpy()
    values.append((high[:,None]>rest).mean()+.5*(high[:,None]==rest).mean())
   assert abs(np.mean(values)-row.auc)<1e-7
   Q=z['Q'][j].copy().astype(float)
   score_orig=loo(Q,z['y'][j])[1][0]
   for k in range(3):
    R=Q.copy();sl=slice(32*k,32*k+32);R[sl,sl]=99
    labels=z['y'][j].copy();labels[sl]=labels[sl][::-1]
    assert np.allclose(loo(R,labels)[1][0,k],score_orig[k])
  summary=result('resumen_tarea'+group).iloc[0]
  assert np.allclose(summary.media,task[task.calidad==1].auc.mean())
 p=result('principales');points=result('predicciones')
 assert p.n.tolist()==[81,81,24]
 for q in p.itertuples():
  d=points[points.test==q.test];assert abs(q.r-d.x_aj.corr(d.y_aj))<1e-7
  assert abs(q.ahorro-100*(1-((d.y-d.pred1)**2).sum()/((d.y-d.pred0)**2).sum()))<1e-6
  assert d.id.nunique()==q.n
 assert len(result('repeticion_puntos'))==73
 ts=result('nuevas_predicciones')
 assert set(ts.id).isdisjoint(locked()['ids'])
 for r in result('validacion').itertuples():
  d=ts[ts.test==r.test]
  assert len(d)==r.n and abs(r.mejora-100*(1-((d.y-d.pred1)**2).sum()/((d.y-d.pred0)**2).sum()))<1e-6
  assert d.id.nunique()==r.n
 assert len(result('parejas').query('margen==1 and sexo==0 and exige_tau==0'))==11
 print('AUC, independencia entre series, identificación de participantes, predicciones y errores verificados.')
if __name__=='__main__':verify()
