from estadistica import *
from programas import *
from itertools import combinations
lambdas=np.array([.125,.5,2.,8.,1.e6])
def groups():
 Df=read(R/'partes_valores_ARN.tsv')
 s=Df[(Df.grupo=='RNA_pred')&(Df.tipo=='Sst')].set_index('id').loc[ids]
 gl=read(R/'valores_10Xv3_1.tsv').set_index('id').loc[ids]
 at=read(R/'valores_ATAC.tsv').set_index('id').loc[ids]
 pg=pd.read_parquet(DATA/'programas.parquet')
 pg=pg[(pg.region=='MTGsolo')&pg.fijado&pg.id.isin(ids)].pivot(index='id',columns=['tipo','programa'],values='valor').loc[ids]
 assert pg.shape==(47,48)
 ab=np.log(s.f);st=np.log(s.detection)
 allcounts=gl.to_numpy();panels=pg.to_numpy()
 q=P.loc[ids,Q].to_numpy()
 p0=P.loc[ids,BASE].to_numpy()
 inputs={'f_Sst':ab,'marcador':st,'fraccion_marcador':np.c_[ab,st],'tipos_18':allcounts,'ATAC_18':at.to_numpy(),'programas_48':panels,'control_calidad':q,'todas':np.c_[allcounts,at,st,panels]}
 adds={'marcador_extra':st,'ATAC_extra':at.to_numpy(),'programas_extra':panels,'tipos_extra':allcounts,'completa_extra':np.c_[allcounts,at,st,panels],'calidad_extra':q}
 return [(p0,inputs,'patologia'),(np.c_[p0,ab],adds,'patologia_Sst')],P.loc[ids,'casi'].to_numpy()
def weights(base,x):
 # Matriz de pesos de predicciones para todas las particiones exteriores e interiores.
 # Cada par distinto de filas omitidas define una regresión. Las etiquetas omitidas tienen peso cero.
 n=len(base);subset=np.arange(n)
 X=design(base);v=np.asarray(x,float).reshape(n,-1)
 assert np.isfinite(np.c_[X,v]).all()
 W=np.zeros((n,len(lambdas),n),float);Wi=np.zeros((n,len(lambdas),n,n),float)
 def fit(jj):
  sel=np.ones(n,bool);sel[jj]=False;tr=subset[sel]
  Z=X[sel];pinv=np.linalg.pinv(Z);projection=X[jj]@pinv
  mat=v[sel];m=mat.mean(0);sd=mat.std(0);sd[sd<1.e-6]=1
  mat=(mat-m)/sd/np.sqrt(mat.shape[1])
  core=mat-Z@(pinv@mat);xo=(v[jj]-m)/sd/np.sqrt(mat.shape[1])-projection@mat
  if core.shape[1]<=len(tr):
   u,s,h=np.linalg.svd(core,full_matrices=False)
  else:
   # Caso ancho
   ev,u=np.linalg.eigh(core@core.T)
   s=np.sqrt(np.maximum(ev,0));h=(u.T@core)/np.maximum(s[:,None],1.e-10)
  mult=s[None,:]/(s[None,:]**2+len(tr)*lambdas[:,None])
  ridge=(((xo@h.T)[:,None,:])*mult[None,:,:])@u.T
  return projection[:,None,:]+ridge,tr
 for j in subset:
  w,train=fit([j]);W[j][:,train]=w[0]
 for j,k in combinations(subset,2):
  w,train=fit([j,k]);Wi[j,:,k,:][:,train]=w[1];Wi[k,:,j,:][:,train]=w[0]
 assert np.allclose(W.sum(2),1.) and np.allclose(Wi.sum(-1)[:,0,:],1-np.eye(n))
 assert np.allclose(np.array([Wi[i,:,:,i] for i in subset]),0)
 return W,Wi
def predict(y,W,Wi):
 # Se elige lambda sin acceder a la respuesta exterior. Cuadrado del error interno como forma cuadrática.
 n=len(W);nu=len(lambdas)
 Qm=Wi.copy();ii=np.arange(n)
 Qm[:,:,ii,ii]-=1
 for j in ii:Qm[j,:,j,:]=0.
 err=np.swapaxes(Qm,2,3)@Qm
 probs=np.empty((n,y.shape[1]));sel=np.empty(n,int)
 for i in ii:
  tmp=err[i]@y
  sq=(tmp*y[None]).sum(1)
  choice=sq.argmin(0)
  preds=W[i]@y
  probs[i]=preds[choice,np.arange(len(choice))]
  sel[i]=choice[0]
 return probs,sel
def run():
 gr,y=groups();rng=np.random.default_rng(12819);out=[];preds=[];hyp=[]
 n=len(y);perms=5999
 for base,models,lab in gr:
  h,_=proj(base);res=h@y
  Y=np.c_[y,(y-res)[:,None]+rng.permuted(np.broadcast_to(res[:,None],(n,perms)),axis=0)]
  basepred=Y-(h@Y)/np.diag(h)[:,None]
  mse0=((Y-basepred)**2).mean(0)
  assert np.max(np.abs(basepred[:,0]-np.array([design(base)[j]@np.linalg.pinv(np.delete(design(base),j,axis=0))@np.delete(y,j) for j in range(n)])))<1.e-7
  all_delta=[]
  for key,mat in models.items():
   W,Wi=weights(base,mat)
   pred,sel=predict(Y,W,Wi)
   # Verificar que cambiar la etiqueta de una persona no mueve su propia predicción.
   test=np.tile(y[:,None],(1,n))+np.eye(n)*1.
   assert np.allclose(predict(test,W,Wi)[0].diagonal(),pred[:,0],atol=1.e-6)
   pred1=pred[:,0];error=(Y-pred)**2;mse=error.mean(0)
   delta=100*(1-np.sqrt(mse/mse0));all_delta.append(delta)
   p=np.mean(delta>=delta[0]-1.e-9)
   diff=(y-basepred[:,0])**2-(y-pred1)**2
   after=100*(1-np.sqrt((error[:,0].sum()-error[:,0])/(mse0[0]*n-(y-basepred[:,0])**2)))
   out.append([lab,key,np.sqrt(mse0[0]),np.sqrt(mse[0]),delta[0],np.corrcoef(pred1,y)[0,1],(diff>0).sum(),after.min(),after.max(),p])
   for i,who in enumerate(ids):preds.append((who,lab,key,y[i],basepred[i,0],pred1[i],lambdas[sel[i]]))
   print(lab,key,round(delta[0],3),round(p,4))
  mx=np.array(all_delta).max(axis=0)
  hyp.extend([np.mean(mx>=v[0]-1.e-9) for v in all_delta])
 tb=pd.DataFrame(out,columns=['base','modelo','rmse_base','rmse','mejora_pct','r_pred','mejor','min_quita','max_quita','p_perm'])
 tb['p_max']=hyp;tb['q']=bh(tb.p_perm)
 save(tb,'prediccion');save(pd.DataFrame(preds,columns=['id','base','modelo','real','pred_base','pred','lambda']),'prediccion_donantes')
if __name__=='__main__':run()
