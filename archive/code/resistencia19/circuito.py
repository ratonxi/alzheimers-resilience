from estadistica import *
# Adaptación del modelo lineal de cuatro poblaciones, no se usan lecturas fisiológicas humanas.
W0=np.array([[1.,-1.,-1.,0.],[1.,-1.,-.5,0.],[1.,0.,0.,-.25],[1.,0.,-.60,0.]])
def ensemble(n=6000):
 rng=np.random.default_rng(20261221)
 k=0;z=[];I=np.eye(4)
 for j in range(30):
  W=W0*np.exp(rng.uniform(np.log(.5),np.log(2.),size=(18000,4,4)))
  stable=np.linalg.eigvals(W-I).real.max(axis=1)<0
  W=W[stable];L=np.linalg.inv(I-W)
  valid=(L[:,0,0]>0)&(L[:,0,1]<0)&(L[:,0,2]<0)&(L[:,0,3]>0)
  z.append(W[valid]);k+=valid.sum()
  if k>=n:break
 return np.concatenate(z)[:n]
def calculate():
 W=ensemble();I=np.eye(4);L=np.linalg.inv(I-W);G0=L[:,0,0];hz=10
 Le=np.linalg.inv((1+2j*np.pi*.02*hz)*I-W)
 rows=[];trial=[];U=read(R/'partes_ARN.tsv')
 val=U[(U.grupo=='RNA_pred')&(U.tipo=='Sst')&(U.ajuste=='tau')&(U.medida=='detection')&(U.parte=='fraccion')].iloc[0].cambio
 for loss in [0.,.05,.10,.15,-val/100.,.20,.25,.30,.35,.40,.45,.50,.55,.60]:
  keep=1-loss
  base=W.copy();base[:,:,2]*=keep
  B=np.linalg.inv(I-base);G1=B[:,0,0]
  def summarize(label,M,factor):
   stable=np.linalg.eigvals(M-I).real.max(axis=1)<0
   current=np.linalg.inv(I-M)
   gain=current[:,0,0]
   feas=stable&(gain>0)&(factor>=0)&(factor<=2)
   close=feas&(np.abs(gain/G0-1)<=1.e-6)
   # Respuesta a las cuatro entradas y función de transferencia compleja a 10 Hz.
   diff=np.linalg.norm(current-L,axis=(1,2))/np.linalg.norm(L,axis=(1,2))
   G=np.linalg.inv((1+2j*np.pi*.02*hz)*I-M)
   diff10=np.linalg.norm(G-Le,axis=(1,2))/np.linalg.norm(Le,axis=(1,2))
   def quant(x,mask):
    return np.quantile(x[mask],[.1,.5,.9]) if mask.any() else np.full(3,np.nan)
   rows.append([loss,label,len(M),stable.mean(),feas.mean(),close.mean(),(close&(diff<=.05)&(diff10<=.05)).mean(),*quant(factor,feas),*quant(gain/G0,feas),*quant(diff,feas),*quant(diff10,feas)])
  summarize('sin_ajuste',base,np.ones(len(W)))
  restored=base.copy();restored[:,:,2]/=keep;assert np.allclose(restored,W)
  summarize('S_todas',restored,np.ones(len(W))/keep)
  for label,i,j in [('S_a_E',0,2),('P_a_E',0,1),('V_a_S',2,3),('E_a_E',0,0),('E_a_P',1,0),('E_a_S',2,0)]:
   # Rango 1 de Sherman-Morrison para igualar exactamente la ganancia de E en equilibrio.
   delta=(G0-G1)/(B[:,0,i]*B[:,j,0]+(G0-G1)*B[:,j,i])
   f=1+delta/base[:,i,j]
   mat=base.copy();mat[:,i,j]+=delta
   summarize(label,mat,f)
  for label,factor in [('menos_salida_V',.8),('mas_salida_V',1.2),('mas_entrada_V',1.2),('menos_entrada_V',.8),('mas_salida_P',1.2),('mas_salida_S',1.2)]:
   mat=base.copy()
   if 'salida' in label:mat[:,:,{'V':3,'P':1,'S':2}[label[-1]]]*=factor
   else:mat[:,3,0]*=factor
   summarize(label,mat,np.full(len(W),factor))
  trial.append([loss,1/keep])
 cols=['deficit','modelo','circuitos','estable','factible','igual_ganancia','igual_y_matriz5']+[m+'_'+q for m in ['factor','ganancia','dif_total','dif_10hz'] for q in ['p10','p50','p90']]
 df=pd.DataFrame(rows,columns=cols);save(df,'circuito')
 print(df[np.isclose(df.deficit,-val/100.)][['modelo','estable','factible','igual_ganancia','igual_y_matriz5','factor_p50','ganancia_p50','dif_total_p50','dif_10hz_p50']].round(4).to_string(index=False))
if __name__=='__main__':calculate()
