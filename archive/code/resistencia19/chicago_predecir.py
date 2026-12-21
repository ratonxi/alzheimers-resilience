from balance import *
def fit_small(A,y,tr,te,penalty=1):
 a=design(trainz(A,tr))
 c=np.eye(a.shape[1])*penalty;c[0]=0
 beta=np.linalg.solve(a[tr].T@a[tr]+c,a[tr].T@y[tr])
 return a[te]@beta
def folds(g,which):
 for nm in np.unique(g[which]):
  test=which[g[which]==nm];train=which[g[which]!=nm]
  assert not set(train)&set(test)
  if len(train)>3 and len(test)>0:yield train,test
def dense(p,names,idx):
 r=balances(p,idx)
 Z=np.column_stack([r[k] if k in r else ind(p[k],idx) for k in names])
 ok=[i for i,k in enumerate(names) if k not in GR]
 A=trainz(Z[:,ok]-r['graninas'][:,None],idx)
 return r,[Z,A]
def select(train,y,C,Z):
 H=proj(C[train])[0]
 u=unorm(H@Z[train]);v=unorm(H@y[train])
 return np.argmax(abs(u.T@v))
penalties=np.array([.01,.1,1,10,100,1000])
def pred_many(C,Z,Y,train,test):
 # Ajustar términos clínicos por mínimos cuadrados, residualizar el panel masivo solo en entrenamiento.
 B=design(trainz(C,train))
 out=np.column_stack([Y,Z]);b=np.linalg.pinv(B[train])@out[train]
 m=B@b;e=out-m;s=trainz(e[:,1:],train);v=e[train,0]
 K=s[train]@s[train].T/Z.shape[1]
 val,vec=np.linalg.eigh(K)
 w=(vec.T@v)[:,None]/(np.maximum(val[:,None],0)+penalties[None,:])
 return m[test,0,None]+((s[test]@s[train].T/Z.shape[1])@vec)@w
def scheme(C,Y,bat,st,P,names,split,seed=609):
 g=bat if split=='lote' else st
 n=len(g);ix=np.arange(n)
 results={};choices=[];held=np.zeros(n)
 relative=[s for s in names if s not in GR]
 for k,(tr,te) in enumerate(folds(g,ix)):
  held[te]+=1
  assert len(set(g[tr])&set(g[te]))==0
  r,blocks=dense(P,names,tr)
  simple={'base':C}
  for label in ['promedio','VGF','SST14','NAPP19','graninas','sinapsis','VGF_rel','SST14_rel','NAPP19_rel','promedio_rel']:
   simple[label]=np.column_stack([C,r[label]])
  for tag,keys in [('doble',['VGF','SST14']),('libre',['promedio','graninas']),('libre_sinapsis',['promedio','graninas','sinapsis']),('rel_sinapsis',['promedio_rel','sinapsis'])]:
   simple[tag]=np.column_stack([C]+[r[lab] for lab in keys])
  splits=list(folds(bat,tr));grid=np.zeros((len(Y),len(penalties),2))
  used=np.zeros(n)
  for train,val in splits:
   assert not set(te)&(set(train)|set(val))
   used[val]+=1
   _,zz=dense(P,names,train)
   for i,z in enumerate(zz):grid[val,:,i]=pred_many(C,z,Y,train,val)
  assert (used[tr]==1).all() and (used[te]==0).all()
  best=((grid[tr]-Y[tr,None,None])**2).sum(axis=0).argmin(axis=0)
  for i,z in enumerate(blocks):
   var=['familia','relativa'][i]
   idx=select(tr,Y,C,z);symbols=[names,relative][i]
   simple['seleccion_'+var]=np.column_stack([C,z[:,idx]])
   choices.append([k,var,symbols[idx],penalties[best[i]],len(tr),len(te)])
   pred=pred_many(C,z,Y,tr,te)
   results.setdefault('panel_'+var,np.zeros(n))[te]=pred[:,best[i]]
  for var,z in simple.items():
   pred=fit_small(z,Y,tr,te)
   results.setdefault(var,np.zeros(n))[te]=pred
   if var in ['base','promedio_rel']:
    # Cambiar la etiqueta reservada deja la predicción invariante.
    y0=Y.copy();y0[te]=-20*Y[te]-124.
    assert np.array_equal(pred,fit_small(z,y0,tr,te))
 assert (held==1).all()
 summary,cuts=[],[]
 G=np.random.default_rng(seed)
 # Intervalos condicionales al remuestrear personas dentro del mismo lote o estudio, sin reentrenar.
 trials=np.column_stack([G.choice(ix[g==u],size=(9999,(g==u).sum()),replace=True) for u in np.unique(g)])
 for ref in ['base','sinapsis','promedio']:
  e0=(Y-results[ref])**2;r0=np.sqrt(e0.mean())
  for label,V in results.items():
   if ref=='sinapsis' and label not in ['rel_sinapsis','libre_sinapsis']:continue
   if ref=='promedio' and label not in ['promedio_rel','libre','libre_sinapsis']:continue
   e=(Y-V)**2;rm=np.sqrt(e.mean())
   gain=(1-rm/r0)*100
   ci=100*(1-np.sqrt(e[trials].mean(axis=1)/e0[trials].mean(axis=1)))
   pos=0
   for j,w in enumerate(np.unique(g)):
    ii=g==w;u=np.sqrt(e0[ii].mean());v=np.sqrt(e[ii].mean())
    pos+=int(v<u)
    cuts.append([ref,label,j if split=='lote' else ('ROS' if w==0 else 'MAP'),ii.sum(),u,v,100*(1-v/u)])
   summary.append([ref,label,n,len(np.unique(g)),pos,r0,rm,gain,*np.quantile(ci,[.025,.975]),np.corrcoef(Y,V)[0,1],(e<e0).sum()])
 return summary,cuts,choices
def run():
 t,F,X,g=clinical();Q=raw_panel(X,g,F);names=list(F.columns)+['SST14'];su=[];bl=[];ch=[]
 for sm,d in systems(t):
  # Los lotes se comparten entre los dos estudios. Al reservar estudio, ajustar por lote.
  if sm=='baja':continue
  pp={k:x[d.index] for k,x in Q.items()}
  for sp in ['lote','estudio']:
   c=d[TECH[:-1]+LES].copy()
   if sp=='lote':c['estudio']=d.esMAP
   else:c=pd.concat([c,pd.get_dummies(d.lote,drop_first=True,dtype=float)],axis=1)
   ss,bb,cc=scheme(c.to_numpy(float),d.cogn_global_lv.to_numpy(float),d.lote.to_numpy(),d.esMAP.to_numpy(),pp,names,sp)
   su.extend([[sm,sp]+x for x in ss]);bl.extend([[sm,sp]+x for x in bb]);ch.extend([[sm,sp]+x for x in cc])
   print(sm,sp,'calculado',flush=True)
 a=pd.DataFrame(su,columns='muestra division base modelo n bloques mejores rmse0 rmse mejora li ls r_pred ganan'.split())
 b=pd.DataFrame(bl,columns='muestra division base modelo grupo n rmse0 rmse mejora'.split())
 c=pd.DataFrame(ch,columns='muestra division indice panel elegido lambda entrenan prueba'.split())
 save(a,'clinica_pred');save(b,'clinica_partes');save(c,'clinica_seleccion')
 print(a.query("base=='base' and modelo in ['VGF','SST14','promedio','promedio_rel','libre','panel_familia','seleccion_familia']")[['muestra','division','modelo','n','mejores','mejora','li','ls']].round(3).to_string(index=False),flush=True)
if __name__=='__main__':run()
