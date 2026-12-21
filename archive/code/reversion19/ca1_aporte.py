from ca1_precision import *
from scipy.optimize import linear_sum_assignment
import os
MEAS=['aporta_grados','aporta_mse','adicional_grados','adicional_mse']
def parts(z,first=False):
 t=z['t'];n=len(t)
 outer=[(t>=190,t<180)] if first else list(fold(t))
 for i,j in outer:
  idx=np.flatnonzero(i)
  assert len(idx)>100 and not (i&j).any()
  inner=[]
  for u in np.array_split(idx,4):
   k=i&((t<t[u[0]]-10)|(t>t[u[-1]]+10))
   assert k.sum()>=40 and not k[u].any() and not k[j].any()
   inner.append((np.flatnonzero(k),u))
  yield (idx,np.flatnonzero(j)),inner
def block(z,i,j):
 a=z['Z'][i];q=a-a.mean(0)
 e=z['Z'][j]-a.mean(0)
 t=np.column_stack([z['Y'],z['X']]);y=t[i]
 b=proj(a,y,6.)
 f=y-y.mean(0)-q@b
 m=y.mean(0)+e@b
 r=t[j]-m
 x=f[:,2:]
 scale=np.maximum(.10,np.sqrt((x*x).mean(0)))
 return (j,x/scale,f[:,:2],r[:,2:]/scale,r[:,:2],m[:,:2])
def prepare(z,first=False):
 return [(block(z,*t),[block(z,*v) for v in subs]) for t,subs in parts(z,first)]
def pred(h,idc):
 j,x,y,a,_,_=h
 if len(idc)==0:return np.zeros((len(j),2))
 beta=proj(x[:,idc],y,len(idc))
 return a[:,idc]@beta
def score(H,y,idc):
 Z=[];P=[];J=[]
 for a,subs in H:
  v=np.vstack([pred(h,idc) for h in subs]);r=np.vstack([h[4] for h in subs])
  scale=np.clip(np.sum(v*r)/max(1.e-14,np.sum(v*v)),0,1)
  J.extend(a[0]);Z.append(a[5]);P.append(pred(a,idc)*scale)
 return val(y[J],np.vstack(Z),np.vstack(P))
def initial(v,limit=180):
 valid=v['dentro'][v['fr']]
 t=v['t'][v['fr']]
 live=(t<limit)&valid
 hist=lambda m:np.bincount(v['ne'][m],minlength=v['n'])
 return hist(live),hist(valid)
def compare(h,y,sub,other,allv):
 u=score(h,y,sub)
 f=score(h,y,other)
 assert np.isclose(u['error0'],f['error0']) and np.isclose(u['error0'],allv['error0'])
 return dict(aporta_grados=u['grados'],aporta_mse=u['reduce'],adicional_grados=allv['grados']-f['grados'],
  adicional_mse=allv['reduce']-f['reduce'],base=f['error0'],sin=f['error'],con=allv['error'],solas=u['error'],
  cos=u['cos'],activa_grados=f['grados'],activa_mse=f['reduce'])
def match0(v,s,r,rate):
 x=np.column_stack([np.log1p(rate),np.log1p(v['snr']),v['ml_keep_probability']])
 assert np.isfinite(x).all()
 x=st(x)
 w=np.linalg.norm(x[s,None,:]-x[r][None,:,:],axis=2)
 i,j=linear_sum_assignment(w)
 assert len(i)==len(s)
 return r[j]
def splitd(v,seconds=180):
 start,rate=initial(v,seconds)
 s=np.flatnonzero(start==0);r=np.flatnonzero(start>0)
 return s,r,rate
def testrun():
 d=tabla();start=time.time();res=[];control=[]
 ref=tab('ca1_ventana_pares').query('par==13 & segundos==180').set_index('raton')
 prec=tab('ca1_precision').query("modo=='inicial' & par==13 & lectura=='actual'").set_index('raton')
 rng=np.random.default_rng(20261220)
 for ii,(animal,td) in enumerate(d.groupby('raton')):
  row=mkbase(td.iloc[0]);a=triplet(td)
  z=assemble(a,{})
  u=np.arange(a[0]['n'])
  s,r,rate=splitd(a[0])
  q=ref.loc[animal]
  assert len(s)==q.nuevas+q.ninguna and sum(initial(a[2])[0][s]>0)==q.nuevas
  assert sum((rate[s]>0)&(initial(a[2])[0][s]>0))==q.ocultas
  sel=match0(a[0],s,r,rate)
  for day,how,secs in [(2,'completo',[180,60,120,240,360,540]),(2,'inicio',[180]),(1,'completo',[180])]:
   t=z[day];h=prepare(t,first=(how=='inicio'));y=t['Y']
   base=score(h,y,u)
   if how=='completo' and day==2:
    assert all(abs(base[m]-prec.loc[animal,m])<1.e-7 for m in ['grados','error0','error','reduce','cos'])
    for k,j in [('previas',sel),('sin',s),('con',r),('total',u)]+[('azar'+str(l),rng.choice(r,len(s),replace=False)) for l in range(50)]:
     o=score(h,y,j)
     control.append(row|dict(grupo=k,n=len(j),tasa=rate[j].mean(),snr=a[0]['snr'][j].mean(),prob=a[0]['ml_keep_probability'][j].mean(),
       s3=initial(a[2])[1][j].mean(),grados=o['grados'],mse=o['reduce'],cos=o['cos']))
   for w in secs:
    ss,rr,y1=splitd(a[0],w)
    v=compare(h,y,ss,rr,base)
    res.append(row|dict(ventana=w,sesion=day+1,prueba=how,cel=len(u),sin_inicio=len(ss),sin_s1=int(sum(y1==0)),
      s3_activa=int(sum(initial(a[day],w)[0][ss]>0)),s3_activa_total=int(sum(initial(a[day])[1][ss]>0)),**v))
  print(animal,ii,round(time.time()-start,1),flush=True)
 g=pd.DataFrame(res);ctr=pd.DataFrame(control);save(g,'ca1_aporte');save(ctr,'ca1_aporte_control')
 def stats0(g):
  a=pd.DataFrame([{'medida':m,**prueba(g[m])} for m in MEAS])
  a['holm4']=holm(a.p_media)
  return a
 prim=g.query("ventana==180 & sesion==3 & prueba=='completo'")
 assert len(prim)==21 and prim.sin_inicio.sum()==392 and prim.s3_activa.sum()==236
 summary=[]
 for (w,day,how),ss in g.groupby(['ventana','sesion','prueba']):
  for cat,h in [('todos',ss),('WT',ss[ss.ad==0]),('5xFAD',ss[ss.ad==1])]:
   summary.append(stats0(h).assign(ventana=w,sesion=day,prueba=how,grupo=cat,etiquetas=h.sin_inicio.sum()))
 save(pd.concat(summary,ignore_index=True),'ca1_aporte_res')
 print(stats0(prim).round(6).to_string(index=False))
 agg=ctr.assign(tipo=ctr.grupo.str.replace(r'[0-9]+','',regex=True)).groupby(['raton','tipo'])[['grados','mse','cos','n','tasa','snr','prob','s3']].mean()
 print(agg.groupby('tipo').mean().round(5).to_string())
 rows=[]
 for col in ['grados','mse','cos']:
  w=agg[col].unstack()
  for k in ['sin','previas','con','azar']:
   rows.append(dict(medida=col,grupo=k,**prueba(w[k])))
   if k!='sin':rows.append(dict(medida=col,grupo='sin-'+k,**prueba(w['sin']-w[k])))
 save(rows,'ca1_aporte_referencia')
if __name__=='__main__':testrun()
