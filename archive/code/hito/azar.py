from datos import *
def comparar():
 p=tabla('parejas');ms=tabla('parejas_mount')
 lookup=a.set_index('id').casi.to_dict()
 u=np.array([[lookup[m],lookup[n]] for m,n in zip(p.id_a,p.id_b)])
 s=np.array([p.adnc.to_numpy(),p.adnc.to_numpy()]).T
 t=ms[['cdr_a','cdr_b']].to_numpy()
 b=np.array([ms.braak.to_numpy(),ms.braak.to_numpy()]).T
 rng=np.random.default_rng(20261212);res=[]
 for tag,val,strata in [('ACT',u,s),('MSBB',t,b)]:
  for mode in ['todos','estratos']:
   vec=val.ravel();zs=strata.ravel() if mode=='estratos' else np.zeros(len(vec))
   m=np.zeros((10000,len(vec)));m[0]=vec
   for k in np.unique(zs):
    yy=vec[zs==k]
    m[1:,zs==k]=rng.permuted(np.broadcast_to(yy,(9999,len(yy))),axis=1)
   dif=np.abs(m[:,::2]-m[:,1::2])
   for stat,meas in [('media',dif.mean(1)),('mediana',np.median(dif,1))]:
    res.append(dict(cohorte=tag,tipo=mode,pares=len(val),estimador=stat,observada=meas[0],aleatoria=meas[1:].mean(),li=np.quantile(meas[1:],.025),ls=np.quantile(meas[1:],.975),p_menor=np.mean(meas<=meas[0]+1e-10)))
 r=pd.DataFrame(res);write(r,'comparacion_azar');print(r.round(4).to_string(index=False))
if __name__=='__main__':comparar()
