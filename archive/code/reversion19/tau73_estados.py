"""Nonparametric bounds across rate distributions. The two inputs need not be paired.
Costs describe hypothetical piecewise-constant states. Bounds on this model are not confidence intervals."""
from tau73_cronologia import *
from scipy.optimize import linprog
from scipy.sparse import hstack,vstack,eye,kron,csr_matrix
@lru_cache(None)
def constraints(a,b):
 x=kron(eye(a),np.ones((1,b)),format='csr')
 y=kron(np.ones((1,a)),eye(b),format='csr')
 return vstack([x,y],format='csr')[:-1],np.r_[np.ones(a)/a,np.ones(b-1)/b]
def ot(c):
 nr,nm=c.shape;M,k=constraints(nr,nm)
 ans=[]
 for sign in [1,-1]:
  o=linprog(c.ravel()*sign,A_eq=M,b_eq=k,method='highs-ds',options={'dual_feasibility_tolerance':1.e-10,'primal_feasibility_tolerance':1.e-10})
  assert o.success and o.x.min()>=-1.e-10
  w=o.x.reshape(nr,nm)
  assert np.max(abs(w.sum(axis=0)-1/nm))<1.e-7 and np.max(abs(w.sum(axis=1)-1/nr))<1.e-7
  ans.append(sign*o.fun)
 return ans
def quantile_pairs(c):
 x=np.arange(len(c)+1)/len(c);y=np.arange(c.shape[1]+1)/c.shape[1]
 a=np.maximum(0,np.minimum(x[1:,None],y[None,1:])-np.maximum(x[:-1,None],y[None,:-1]))
 assert abs(a.sum()-1)<1.e-9
 return (a*c).sum(),(a[:,::-1]*c).sum()
def summary(x,y,tx,ty,rho,solve=False):
 a,b=np.sort(x)[:,None],np.sort(y)[None,:]
 px=-np.expm1(-a*(.01-rho)/(1-a*rho));py=-np.expm1(-b*(.01-rho)/(1-b*rho))
 nx=np.maximum(np.rint(tx*a)-1,0);ny=np.maximum(np.rint(ty*b)-1,0)
 assert (nx+ny).min()>0
 z=(px*nx+py*ny)/(nx+ny)
 p=-np.expm1(nx*np.log1p(-px)+ny*np.log1p(-py))
 ans={}
 for k,c0 in [('indice',z),('positivo',p)]:
  l,r=quantile_pairs(c0)
  wc={k+'_indep':c0.mean(),k+'_igual':l,k+'_inverso':r}
  if solve:
   low,high=ot(c0)
   assert min(wc.values())>=low-1.e-9 and max(wc.values())<=high+1.e-9,(wc,low,high)
   wc[k+'_min']=low;wc[k+'_max']=high
  ans.update(wc)
 return ans
def estimate(d,cc,burst):
 info=[];tails=[];control=[]
 for area in ('sup','ca1'):
  for stage in ['WT','antes','tras']:
   pts=cc[stage]
   obs=burst[area,stage][0]
   rest=d['reposo','RS',area,stage];mov=d['mov','RS',area,stage]
   idx=([0,1,3,4,5] if area=='sup'and stage in ('antes','tras')else list(range(6)))
   for j,(ix,x,y,w)in enumerate(zip(idx,rest,mov,obs,strict=True)):
    ra=10.**x;mb=10.**y;v=w*w
    a,t=next((r,s)for i,r,s in pts if i==ix)
    key=dict(area=area,etapa=stage,bloque=j+1,orden_tasas=ix+1)
    for k in [.01,.05,.1,.2,.4]:
     tails.append(dict(**key,umbral=k,n=len(v),superan=sum(v>k),fraccion=np.mean(v>k),bajo_techo=np.minimum(v,k).mean(),
              exceso=np.maximum(v-k,0).mean(),parte_alta=np.mean(v*(v>k)),media=v.mean()))
    for r in [0,.002,.005]:
     for label,tx,ty in [('medidos',a,t),('resto_reposo',600-t,t),('resto_mov',a,600-a)]:
      z=summary(ra,mb,tx,ty,r,r==.002)
      info.append(dict(**key,refrac_ms=r*1000,fases=label,n_rest=len(x),n_mov=len(y),n_obs=len(v),s_rest=tx,s_mov=ty,
                       indice=v.mean(),positivo=(v>0).mean(),**z))
     for state,g in [('reposo',ra),('mov',mb)]:
      bb=benchmark(g,600,r)
      for k,key0 in [('indice','indice'),('positivo','p_fija')]:
       val=np.sort(bb[key0]);n=len(v);m=len(val);u=min(n,m)
       lack=max(0,n-m)
       control.append(dict(**key,refrac_ms=r*1000,estado=state,medida=k,n_obs=n,n_tasa=m,est=val.mean(),
             observado=v.mean()if k=='indice'else (v>0).mean(),min_est=val[:u].sum()/n,max_est=(val[-u:].sum()+lack)/n))
 out(info,'elli_dos_estados');out(tails,'elli_colas_por_bloque');out(control,'elli_tasa_limites')
 return pd.DataFrame(info),pd.DataFrame(tails),pd.DataFrame(control)
def contrast(d,t,c):
 out0=[];limits=[];parts=[];fixed=[]
 for (area,r,phase),x in d.groupby(['area','refrac_ms','fases']):
  a,b,w=[x[x.etapa==g].sort_values('bloque')for g in ['antes','tras','WT']]
  for k in ['indice','positivo']:
   obs=b[k].to_numpy()-a[k].to_numpy()
   for h in ['indep','igual','inverso']:
    xx=a[k+'_'+h].to_numpy();yy=b[k+'_'+h].to_numpy()
    v=a[k].to_numpy()-xx;u=b[k].to_numpy()-yy
    out0.append(dict(area=area,refrac_ms=r,fases=phase,medida=k,modelo=h,est0=xx.mean(),est1=yy.mean(),
            delta_est=(yy-xx).mean(),delta_obs=obs.mean(),**paired(v,u)))
   if r==2:
    obs0,obs1=a[k].mean(),b[k].mean()
    z=dict(area=area,fases=phase,medida=k,inicial=obs0,final=obs1,ref=w[k].mean(),delta_obs=obs.mean())
    for name,q in [('pre',a),('post',b),('wt',w)]:
     z[name+'_min']=q[k+'_min'].mean();z[name+'_max']=q[k+'_max'].mean()
    z.update(delta_min=z['post_min']-z['pre_max'],delta_max=z['post_max']-z['pre_min'])
    limits.append(z)
 for (area,h),x in t.groupby(['area','umbral']):
  for k in ['fraccion','bajo_techo','exceso','parte_alta']:
   a,b=[x[x.etapa==g].sort_values('bloque')[k].to_numpy()for g in ['antes','tras']]
   total=[x[x.etapa==g].superan.sum()for g in ['antes','tras']]
   if np.all(abs(b-a)<1.e-12):
    parts.append(dict(area=area,umbral=h,medida=k,total0=total[0],total1=total[1],antes=a.mean(),tras=b.mean(),delta=0,suben=0,p_signos=1.))
   else:parts.append(dict(area=area,umbral=h,medida=k,total0=total[0],total1=total[1],**paired(a,b)))
 for (area,r,state,k),x in c.groupby(['area','refrac_ms','estado','medida']):
  a,b=[x[x.etapa==g].sort_values('bloque')for g in ['antes','tras']]
  z=dict(area=area,refrac_ms=r,estado=state,medida=k,delta_obs=b.observado.mean()-a.observado.mean(),
    delta_min=b.min_est.mean()-a.max_est.mean(),delta_max=b.max_est.mean()-a.min_est.mean())
  z.update(paired((a.observado-a.est).to_numpy(),(b.observado-b.est).to_numpy()))
  fixed.append(z)
 for k,o in [('dos_cambio',out0),('dos_limites',limits),('colas_cambio',parts),('tasa_cambio',fixed)]:out(o,'elli_'+k)
 print(pd.DataFrame(limits).query("medida=='indice'or fases=='medidos'").round(5).to_string(index=False),flush=True)
 print(pd.DataFrame(parts).query("medida=='bajo_techo'")[['area','umbral','antes','tras','delta','total0','total1','suben','p_signos']].round(5).to_string(index=False),flush=True)
def main2():
 d=freq(True);pairs=verify_locomotion(clocks(run_dur(d)))
 burst=read_burst()
 contrast(*estimate(d,pairs,burst))
if __name__=='__main__':main2()
