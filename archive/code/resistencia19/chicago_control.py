from chicago_predecir import *
def small(A,tr,te,pen=1.):
 a=design(trainz(A,tr))
 c=np.eye(a.shape[1])*pen;c[0]=0
 block=a[te]@np.linalg.solve(a[tr].T@a[tr]+c,a[tr].T)
 # Un vector de pesos por predicción. Ningún peso se estima con su bloque de prueba.
 out=np.zeros((len(te),len(A)))
 out[:,tr]=block
 assert np.max(abs(out.sum(axis=1)-1))<1e-8 and (out[:,te]==0).all()
 return out
def feature(Q,names,tr,allvars=False):
 t=balances(Q,tr)
 U={i:t[i][:,None] for i in ['graninas','promedio','promedio_rel','TAC1','TAC1_rel','SST14','VGF','sinapsis','NAPP19','SST14_rel','VGF_rel','NAPP19_rel']}
 U['libre']=np.c_[t['promedio'],t['graninas']]
 U['trio']=np.c_[trainz((t['SST14']+t['VGF']+t['TAC1'])/3,tr),t['graninas']]
 U['trio_rel']=((t['SST14']+t['VGF']+t['TAC1'])/3-t['graninas'])[:,None]
 U['sinapsis_graninas']=np.c_[t['sinapsis'],t['graninas']]
 U['solo_sinapsis']=np.c_[t['promedio'],t['sinapsis']]
 U['con_sinapsis']=np.c_[U['libre'],t['sinapsis']]
 if allvars:
  for k in names:
   if k in GR:continue
   v=t[k] if k in t else ind(Q[k],tr)
   U[k+'|cond']=np.c_[v,t['graninas']]
   if k not in ['VGF','SST14','TAC1']:U[k+'|rel']=(v-t['graninas'])[:,None]
   if k not in t:U[k+'|solo']=v[:,None]
 return U
def fixed_design(d,part):
 C=d[TECH[:-1]+LES].copy()
 if part=='estudio':C=pd.concat([C,pd.get_dummies(d.lote,drop_first=True,dtype=float)],axis=1)
 else:C['estudio']=d.esMAP
 if part=='persona':C=pd.concat([C,pd.get_dummies(d.lote,drop_first=True,dtype=float)],axis=1)
 return {'ninguna':np.empty((len(d),0)),'lesiones':d[LES].to_numpy(),'compacta':d[TECH[:3]+LES].to_numpy(),'inicial':C.to_numpy(float)}
def audit(t,F,X,g):
 allp=raw_panel(X,g,F);names=list(F.columns)+['SST14'];results=[];obs=[];perms=[];cuts=[]
 reference=read(R/'clinica_pred.tsv')
 for sm,d in systems(t):
  if sm=='baja':continue
  Q={k:x[d.index] for k,x in allp.items()}
  Y=d.cogn_global_lv.to_numpy();ix=np.arange(len(Y))
  bat=d.lote.to_numpy();st=d.esMAP.to_numpy()
  for part,groups in [('lote',bat),('estudio',st),('persona',ix)]:
   allC=fixed_design(d,part);values={};systems0={};held=np.zeros(len(Y))
   print('calculando',sm,part,flush=True)
   for tr,te in folds(groups,ix):
    held[te]+=1
    U=feature(Q,names,tr,part=='lote')
    for key,C in allC.items():
     for k in ['base']+[s for s in U if '|' not in s or key=='inicial']:
      A=C if k=='base' else np.column_stack([C,U[k]])
      b=small(A,tr,te)
      values.setdefault((key,k),np.zeros_like(Y))[te]=b@Y
      if part=='lote' and key=='inicial':
       systems0.setdefault(k,np.zeros((len(Y),len(Y))))[te]=b
      if k=='libre' and key=='inicial':
       pred0=fit_small(A,Y,tr,te)
       assert np.max(abs(b@Y-pred0))<1e-7
    if part=='persona':continue
    choices=[.01,.1,1,10,100,1000,1.e6]
    wanted=['base','libre','promedio','promedio_rel','trio','trio_rel','sinapsis','TAC1_rel','VGF','SST14']
    errors={k:np.zeros(len(choices)) for k in wanted}
    C=allC['inicial']
    for fit,valid in folds(bat,tr):
     assert not set(fit)&set(te)
     vectors=feature(Q,names,fit)
     for name in wanted:
      a=C if name=='base' else np.c_[C,vectors[name]]
      for i,p in enumerate(choices):
       e=small(a,fit,valid,p)@Y-Y[valid]
       errors[name][i]+=e@e
    for name in wanted:
     a=C if name=='base' else np.c_[C,U[name]]
     q=choices[np.argmin(errors[name])]
     values.setdefault(('adaptada',name),np.zeros_like(Y))[te]=small(a,tr,te,q)@Y
   assert np.all(held==1)
   base=values['ninguna','base'];e0=np.mean((base-Y)**2);a0=np.mean(abs(base-Y))
   for (label,k),p in values.items():
    if '|' in k:continue
    init=values[label,'base'];b0=np.mean((init-Y)**2)
    s=np.mean((p-Y)**2);z=np.mean(abs(p-Y))
    if label=='inicial' and k in ['libre','promedio','SST14','VGF','NAPP19','promedio_rel','graninas','sinapsis'] and part!='persona':
     ref=reference[(reference.muestra==sm)&(reference.division==part)&(reference.modelo==k)&(reference.base=='base')].rmse.item()
     assert np.isclose(np.sqrt(s),ref)
    results.append([sm,part,label,k,len(Y),np.sqrt(e0),np.sqrt(b0),np.sqrt(s),100*(1-np.sqrt(s/e0)),100*(1-np.sqrt(s/b0)),1-s/e0,a0,z,100*(1-z/a0)])
    if part!='persona':
     for i,r in enumerate(np.unique(groups)):
      use=groups==r
      cuts.append([sm,part,label,k,i if part=='lote' else ('ROS' if r==0 else 'MAP'),use.sum(),np.sqrt(np.mean((base[use]-Y[use])**2)),np.sqrt(np.mean((p[use]-Y[use])**2))])
   if part=='lote':
    _,_,C=next(configs(d))
    perms.extend(test_perm(sm,Y,systems0,C,bat))
 xx=pd.DataFrame(results,columns='muestra division base modelo n rmse_media rmse_base rmse mejora_media mejora_base r2_media mae_media mae mejora_mae'.split())
 bb=pd.DataFrame(cuts,columns='muestra division base modelo bloque n rmse_media rmse'.split())
 pp=pd.DataFrame(perms,columns='muestra modelo pruebas n permutaciones mejora p pmax'.split())
 pp['q']=pp.groupby('muestra').p.transform(bh)
 save(xx,'control_pred');save(bb,'control_bloque');save(pp,'control_azar')
 print(xx.query("division!='persona' and base in ['inicial','adaptada'] and modelo in ['libre','trio']").round(4).to_string(index=False),flush=True)
 print(pp.query("modelo in ['libre','promedio','trio','promedio_rel','SST14','VGF','TAC1_rel']").round(5).to_string(index=False),flush=True)
def test_perm(sm,y,hats,C,blocks):
 # Estadístico de reducción del error cuadrático respecto al mismo modelo sin las señales del tejido.
 R,_=proj(C);resid=R@y;mu=y-resid
 rng=np.random.default_rng(8145)
 z=np.tile(resid,(4999,1))
 for name in np.unique(blocks):
  j=np.flatnonzero(blocks==name)
  z[:,j]=rng.permuted(z[:,j],axis=1)
 Z=np.r_[y[None,:],z+mu]
 base=np.sum((Z@(np.eye(len(y))-hats['base']).T)**2,axis=1)
 models=[k for k in hats if k!='base'];t0=[]
 for name in models:
  E=np.eye(len(y))-hats[name]
  t0.append(100*(1-np.sqrt(np.sum((Z@E.T)**2,axis=1)/base)))
 T0=np.array(t0)
 p=(1+(T0[:,1:]>=T0[:,[0]]-1e-7).sum(axis=1))/len(Z)
 pm=(1+(T0[:,1:].max(axis=0)>=T0[:,[0]]-1e-7).sum(axis=1))/len(Z)
 return [[sm,k,len(models),len(y),len(Z)-1,T0[j,0],p[j],pm[j]] for j,k in enumerate(models)]
if __name__=='__main__':audit(*clinical())
