"""Offset the event series as a population and match event counts without using locations."""
from c74_calibrar import *
def selected():
 z=private_read('calibracion').query("elegido and par=='13' and seleccion=='tres'")
 return dict(zip(z.animal,z.peso,strict=True))
def offset_series(ts,src,x,model0,offsets,po,keys):
 T=x['t'];ss=T[x['frame']];h=x['end']-x['start'];idx=x['com']
 assert (ts[-1]==idx).all()
 seq=np.r_[0.,offsets]
 outarr=np.zeros((len(seq),len(model0),len(po),len(keys)))
 nbin=np.bincount(idx,minlength=x['n'])
 weights=np.stack([(a/np.maximum(nbin,1))[idx]/max(1,a.sum())for a in po])
 preds=[predict(src,ts,w)for w in model0]
 # Identical offset and behavior for all components and models.
 for i,s in enumerate(seq):
  q=nearest(x['start']+np.mod(ss-x['start']+s,h),T)
  if i==0:assert (q==x['frame']).all()
  for j,(l,c,b,v,f)in enumerate(preds):
   g=ts[3][q];k=ts[2][q];a=l[idx,k];u=c[idx,k]
   m=a-b[idx,g]
   values3=np.stack([a,a-u,m,m-u+v[idx,g],a-f[idx,g]],axis=1)
   outarr[i,j]=weights@values3[:,keys]
 return outarr
def match_events(ts,pred,n,y,seed,B=199):
 v=values(pred,ts);j=ts[-1]
 rng=np.random.default_rng(seed)
 keep=np.argsort(j,kind='stable')
 a=np.r_[0,np.bincount(j,minlength=len(y)).cumsum()]
 pooled=np.zeros((B,3))
 for i in np.flatnonzero(y):
  h=v[keep[a[i]:a[i+1]],:3];z=n[i]
  assert 0<z<=len(h)
  if z==len(h):pooled+=h.mean(0)
  else:
   r=rng.random((B,len(h)))
   sel=np.argpartition(r,z-1,axis=1)[:,:z]
   pooled+=h[sel].mean(axis=1)
 return pooled/y.sum()
def run():
 picks=selected();r=[];t=[];B=299
 for meta,g,ids in groups():
  q,y,st=trial_set(g);b=[tabulate(x)for x in q];T=[trials(x)for x in q]
  i=meta['animal'];w=picks[i];weights=[w,1.]
  n=np.minimum(y[:,1],y[:,2]);s=st['tres']
  dist=[];v=[]
  for j in (1,2):
   p=predict(b[0],T[j],w)
   act=by_unit(values(p,T[j]),T[j],len(y))[s,:3].mean(axis=0)
   v.append(act);dist.append(match_events(T[j],p,n,s,45600+i*10+j))
  for k,key in enumerate(VAR[:3]):
   x0,x1=v[0][k],v[1][k];a,c=dist[0][:,k],dist[1][:,k]
   t.append(dict(**meta,medida=key,n=int(s.sum()),n2=y[s,1].sum(),n3=y[s,2].sum(),igualados=n[s].sum(),
           observado=x1-x0,muestreo=(c-a).mean(),diferencia=(c-a).mean()-(x1-x0),
           error_mc=np.std(c-a,ddof=1)/np.sqrt(len(a))))
  offsets=np.random.default_rng(539173+i).uniform(0,660,B)
  for m in (0,1):
   keys=['tres','cero','tres15']if m==0 else ['tres','tres15']
   a=offset_series(T[2],b[m],q[2],weights,offsets,[st[k]for k in keys],[0,1,2,3,4])
   for j,how in enumerate(['elegido','total']):
    for k,key in enumerate(keys):
     if not st[key].any():continue
     for tag,keep in [('todos',np.ones(B,bool)),('lejos',(offsets>=30)&(offsets<630))]:
      z=a[1:,j,k,:][keep];u=a[0,j,k,:]
      for col,h in enumerate(VAR[:5]):
       vals=z[:,col];raw=u[col];avg0=vals.mean()
       r.append(dict(**meta,par=str(m+1)+'3',muestra=key,ajuste=how,desfase=tag,medida=h,n=st[key].sum(),repeticiones=len(z),
            valor=raw,centro=avg0,diferencia=raw-avg0,cola=(1+(vals>=raw-1.e-12).sum())/(1+len(vals)),sd=vals.std(ddof=1)))
  print(i+1,flush=True)
 a,t=pd.DataFrame(r),pd.DataFrame(t)
 private(a,'desfases');private(t,'n_igual')
 summarize(a,t)
def summarize(a,t):
 out(present(t.rename(columns={'medida':'lectura'}),['lectura'],['observado','muestreo','diferencia','error_mc'],['n','n2','n3','igualados']),'calib_conteos')
 z=[]
 for iv,h in a.groupby(['par','muestra','ajuste','desfase','medida']):
  assert not h.animal.duplicated().any()
  x=dict(zip(['par','seleccion','ajuste','desfase','medida'],iv,strict=True))
  item=dict(**x,n=h.n.sum(),min_repeticiones=h.repeticiones.min(),promedio=h.valor.mean(),control=h.centro.mean(),cola_hasta05=sum(h.cola<=.05),
            **fit(h.diferencia,detail=x['ajuste']=='elegido'and x['desfase']=='todos'))
  z.append(item)
 z=pd.DataFrame(z)
 ix=(z.ajuste=='elegido')&(z.desfase=='todos')
 z.loc[ix,'holm']=holm(z.loc[ix,'p_signos'])
 out(z,'calib_desfases')
 print(z[ix&z.medida.isin(VAR[:3])][['par','seleccion','medida','n_animales','promedio','control','media','cola_hasta05','p_signos','holm']].round(6).to_string(index=False),flush=True)
if __name__=='__main__':run()
