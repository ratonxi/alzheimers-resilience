from fraccion_sinaptica import *
from chicago_predecir import folds
def cv(d,z,rep=2499):
 out=[];chk=read(R/'sinaptica_pred_panel.tsv')
 for gr,g in blocks(d.assign(**z)):
  y=g.cog.to_numpy()
  ix=np.arange(len(g));blocks0=g.lote.to_numpy()
  rng=np.random.default_rng(815)
  draws=np.repeat(ix[None,:],rep+1,axis=0)
  for b in np.unique(blocks0):
   u=ix[blocks0==b]
   draws[1:,u]=rng.choice(u,(rep,len(u)))
  clinical=g[['edad','mujer','educ','pmi','lesion']].to_numpy(float)
  group=pd.get_dummies(g.grupo,dtype=float).to_numpy()
  markers=g[['VGF','NPTX2']].to_numpy()
  # Las dos proteínas proceden de una única fila, toda tipificación previa se cancela al recalcularla en entrenamiento.
  bases={'media':np.empty((len(g),0)),'clinica':clinical,'grupo':group,'ambos':np.c_[clinical,group]}
  for base,X in bases.items():
   D={m:np.zeros(rep+1) for m in ['base','VGF','NPTX2','dos','promedio']}
   for tr,te in folds(blocks0,ix):
    assert set(tr).isdisjoint(te)
    I=draws[:,np.r_[tr,te]];nt=len(tr)
    def standard(a):
     h=a[:,:nt]
     return (a-h.mean(axis=1,keepdims=True))/np.maximum(h.std(axis=1,keepdims=True),1.e-10)
    Z=standard(markers[I]);s=standard(X[I])
    v=y[I];avg=v[:,:nt].mean(axis=1,keepdims=True);response=v-avg
    for name,F in [('base',s),('VGF',np.concatenate([s,Z[:,:,:1]],axis=2)),('NPTX2',np.concatenate([s,Z[:,:,1:]],axis=2)),('dos',np.concatenate([s,Z],axis=2)),('promedio',np.concatenate([s,standard(Z.mean(axis=2,keepdims=True))],axis=2))]:
     P=F[:,:nt]
     W=np.linalg.solve(P.transpose(0,2,1)@P+np.eye(P.shape[2]),P.transpose(0,2,1)@response[:,:nt,None])
     D[name]+=np.sum((response[:,nt:]-(F[:,nt:]@W)[:,:,0])**2,axis=1)
   for model,ref in [('VGF','base'),('NPTX2','base'),('dos','base'),('promedio','base'),('dos','VGF'),('dos','NPTX2')]:
    eff=100*(1-np.sqrt(D[model]/D[ref]))
    if gr!='baja' and model in ['VGF','NPTX2'] and base=='media':
     q=chk.query("fuente=='S3' and muestra==@gr and GeneName==@model").mejora.item()
     assert np.isclose(q,eff[0],atol=1.e-8)
    out.append([gr,base,ref,model,len(y),rep,np.sqrt(D[ref][0]/len(y)),np.sqrt(D[model][0]/len(y)),eff[0],*np.quantile(eff[1:],[.025,.5,.975]),(eff[1:]>0).mean()])
  print(gr,'listo',flush=True)
 a=pd.DataFrame(out,columns='grupo base referencia modelo n repeticiones rmse0 rmse mejora li mediana ls positivo'.split())
 save(a,'pareja_pred')
 print(a.query("grupo!='baja' and base in ['media','grupo'] and modelo=='dos'")[['grupo','base','referencia','mejora','li','ls']].round(2).to_string(index=False),flush=True)
def additional(d,z):
 lists=[];alt=['lewy','tdp','macro','micro']
 for tag,g in blocks(d.assign(**z)):
  for cat,h0 in [('todas',g),('completas',g.dropna(subset=alt))]:
   for mol in ['NPTX2','VGF']:
    otro='VGF' if mol=='NPTX2' else 'NPTX2'
    obj=[('principal',[]),('mutuo',[otro]),('rango',[]),('grupo',[]),('control',[otro,'sinapsis','graninas'])]
    if cat=='completas':obj +=[(k,[k]) for k in alt]+[('todas',alt),('mutuo_otras',alt+[otro])]
    for name,add in obj:
     h=h0.copy()
     if name=='rango':
      for k in [mol,'cog','edad','educ','pmi','lesion']:h[k]=h[k].rank(pct=True)
     C=conf(h,'grupo' if name=='grupo' else 'principal',add)
     lists.append([tag,cat,name,mol,'cog',*evalset(h[mol],h.cog,C,h.lote)])
    if tag=='todas':
     C=conf(h0,'principal',[mol])
     v=h0[mol]*zscore(h0.lesion.to_numpy())
     lists.append([tag,cat,'interaccion',mol,'cog',*evalset(v,h0.cog,C,h0.lote)])
   for nm,k in [('principal',[]),('sinapsis',['sinapsis']),('ambas',['sinapsis','graninas']),('grupo',[])]:
    C=conf(h0,'grupo' if nm=='grupo' else 'principal',k)
    lists.append([tag,cat,nm,'NPTX2','VGF',*evalset(h0.NPTX2,h0.VGF,C,h0.lote)])
 out=pd.DataFrame(lists,columns=['muestra','filas','ajuste','senal','respuesta']+fields+['p_lote']);out['q']=bh(out.p_hc3)
 save(out,'pareja_ajustes')
 print(out.query("muestra=='alta' and filas=='completas' and senal=='NPTX2' and respuesta=='cog'")[['ajuste','n','r','p_hc3']].round(3).to_string(index=False),flush=True)
if __name__=='__main__':
 d,z,raw=initial()
 additional(d,z['S3']);cv(d,z['S3'])
