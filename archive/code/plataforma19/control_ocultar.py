from ocultar import *
# Equivalencia al permutar las respuestas con la permutación inversa.
b=Y[np.vstack([np.arange(n),np.argsort(idx,axis=1)])]
t=np.zeros((len(b),len(cols)))
outreg2=np.zeros_like(Y)
for i in range(n):
 ix=np.arange(n)!=i
 ri=R[ix]; m=ri.mean(axis=0);z=ri-m
 U,D,V=np.linalg.svd(z,full_matrices=False)
 weight=D[None,:]**2/(D[None,:]**2+len(cols)*grid[:,None])
 fit=(U[None,:,:]*weight[:,None,:])@U.T+1/len(ri)
 A=(np.eye(len(ri))-fit)/(1-np.diagonal(fit,axis1=-2,axis2=-1)[:,:,None])
 # El operador que predice a la persona externa sin verla en el ajuste.
 W=1/len(ri)+((R[i]-m)@V.T)[None,:]*(D[None,:]/(D[None,:]**2+len(cols)*grid[:,None]))@U.T
 yy=np.ascontiguousarray(b[:,ix,:].transpose(0,2,1)).reshape(-1,n-1)
 loss=np.stack([np.sum((yy@op.T)**2,axis=1) for op in A],axis=1)
 parm=loss.argmin(axis=1)
 pred0=(yy@W.T)[np.arange(len(yy)),parm].reshape(len(b),len(cols))
 outreg2[i]=pred0[0]
 t+=(pred0-b[:,i,:])**2
assert np.max(abs(outreg2-outreg))<1e-8
allgain=1-np.sqrt(t/n)/ref
assert np.allclose(allgain[0],1-rmse(outreg-Y)/ref)
globalmax=np.maximum(allgain[1:].max(axis=1),null.max(axis=1))
combined=pd.DataFrame({'tipo':cols,'delta_lineal':gain,'delta_cresta':allgain[0]})
combined['p36_lineal']=(1+(globalmax[:,None]>=gain).sum(axis=0))/10000
combined['p36_cresta']=(1+(globalmax[:,None]>=allgain[0]).sum(axis=0))/10000
combined['mae_media_cruda']=abs(mean(truth)-truth).mean(axis=0)*100
combined['mae_mediana_cruda']=abs(np.stack([np.median(np.delete(truth,j,axis=0),axis=0) for j in range(n)])-truth).mean(axis=0)*100
combined['mae_lineal']=abs(expit(outlin)-truth).mean(axis=0)*100
combined['mae_cresta']=abs(expit(outreg)-truth).mean(axis=0)*100
print(combined.sort_values('delta_cresta',ascending=False).head(6).round(5).to_string(index=False))
save(combined,'ocultacion_control')
print('máximo',np.percentile(globalmax,[5,50,95]))
