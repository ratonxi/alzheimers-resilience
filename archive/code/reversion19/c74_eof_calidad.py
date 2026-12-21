"""Trace measurements for rejected image candidates. No events are called here."""
from c74_residual import *
from c74_evaluar import hit,fit,trainset
from scipy.optimize import linear_sum_assignment
def unit(M):
 u=M-M.mean(0)
 return u/np.maximum(np.linalg.norm(u,axis=0),1.e-14)
def readings(x,z):
 a=x['accepted'];ids=np.arange(len(a));v=x['C'].astype(float);w=x['residual'].astype(float)
 aa=ids[a]
 r=unit(v).T@unit(v[:,aa]);g=cdist(x['xy'],x['xy'][a]);h=x['over'][:,a].astype(float)
 r[aa,np.arange(len(aa))]=-1.
 g[aa,np.arange(len(aa))]=np.inf;h[aa,np.arange(len(aa))]=0
 out0=dict(idx=ids,aceptada=a,x=x['xy'][:,0],y=x['xy'][:,1],area=x['stats'][:,0],concentracion=x['stats'][:,1],
      momento=x['stats'][:,2],solapa=h.max(1),alguna=(h>0).any(1),distancia=g.min(1),r_cerca=r[ids,g.argmin(1)],
      r_max=r.max(1),d_maxr=g[ids,r.argmax(1)],r_solapa=r[ids,h.argmax(1)],c_act=x['C_act'],completa=x['C_act']==19,
      cero=x['C_cambios']==0,c_cambios=x['C_cambios'],res_cambios=x['residual_cambios'])
 out0['r_solapa'][out0['solapa']==0]=np.nan
 for name in ('snr','noise_sn','r_value'):
  u=z[name].astype(float);out0[name]=np.where(np.isfinite(u),u,np.nan)
 for signal,l in [(v,'c'),(w,'res'),(v+w,'suma')]:
  u=np.quantile(signal,[.01,.99],axis=0)
  amp=u[1]-u[0];sd=np.std(signal,axis=0)
  diff=np.diff(signal,axis=0)
  noise=np.median(np.abs(diff-np.median(diff,axis=0)),axis=0)*1.4826/np.sqrt(2)
  out0[l+'_amp']=amp;out0[l+'_sd']=sd;out0[l+'_escala']=amp/np.median(amp[a])
  out0[l+'_ruido']=noise
 for k in ('c_sd','c_amp','suma_amp'):
  s=out0['res_sd']
  out0[k+'_rel']=out0[k]/np.where(s>0,s,np.nan)
 return pd.DataFrame(out0)
def match(df,sel,ref):
 y=df.loc[sel].copy();r=df.loc[ref].copy()
 assert min(len(y),len(r))>=0
 def feat(t):return np.stack([t.x/50,t.y/50,np.log(t.area)/.7,t.solapa/.2],axis=1)
 d=cdist(feat(y),feat(r))
 i,j=linear_sum_assignment(d)
 assert len(i)==len(y)and len(set(j))==len(j)
 return y.iloc[i].reset_index(drop=True),r.iloc[j].reset_index(drop=True),d[i,j]
def work(i,z,geo):
 df=readings(readall(i),z)
 groups=[];bal=[];l=[]
 cand=geo[geo.con_eventos&~geo.conocida&(geo.estado=='rechazada')&geo.pasa]
 ref=geo[geo.con_eventos&geo.conocida&geo.pasa&geo.coincide]
 comp=~df.aceptada&~df.idx.isin(cand.j)
 keys=df.columns.drop(['idx','aceptada','x','y'])
 for label,p in [('principal',(3,.85,0)),('estricto',(2,.90,.10))]:
  v=cand[hit(cand,p)]
  sel=df.idx.isin(v.j)
  assert len(v)==sum(sel)
  right=ref[hit(ref,p)]
  x,y,c=match(df,sel,comp)
  if len(c):
   sep=np.hypot(x.x-y.x,x.y-y.y)
   bal.append(dict(regla=label,n=len(x),media=c.mean(),maximo=c.max(),separacion=sep.mean(),
             log_area=np.mean(abs(np.log(x.area/y.area))),solape=np.mean(abs(x.solapa-y.solapa))))
  choices={'candidata':x,'emparejada':y,'otras':df.loc[comp],'aceptada':df.loc[df.aceptada],
        'identificada':df.loc[df.idx.isin(right.j)],'diferencia':x[keys].astype(float)-y[keys].astype(float)}
  for lab,t in choices.items():
   if len(t)==0:continue
   for k in keys:
    z0=t[k].to_numpy(dtype=float);q=z0[np.isfinite(z0)]
    groups.append(dict(regla=label,clase=lab,medida=k,n=len(t),estimables=len(q),total=q.sum(),
        media=q.mean()if len(q)else np.nan,mediana=np.median(q)if len(q)else np.nan,
        positivos=sum(q>0),p25=np.quantile(q,.25)if len(q)else np.nan,p75=np.quantile(q,.75)if len(q)else np.nan))
 return groups,bal
def run():
 v=private_read('enlace_geo')
 s=[];b=[]
 for m,g,ids in groups('EOF'):
  for step in (0,1):
   t=str(123+step*111);j=m['animal'];a=v[(v.animal==j)&(v.terna==t)]
   label=dict(animal=j,uso='calibrar'if j in trainset()else'probar',terna=t)
   cur,bb=work(ids[step+1],g[step+1],a)
   s.extend(dict(**label,**x)for x in cur);b.extend(dict(**label,**x)for x in bb)
  print('Correlatos',m['animal']+1,flush=True)
 a,b=pd.DataFrame(s),pd.DataFrame(b);private(a,'geo_rasgos');private(b,'geo_balance')
 out(b.groupby(['uso','regla','terna'],as_index=False).agg(n=('n','sum'),ratones=('animal','nunique'),coste=('media','mean'),
     maximo=('maximo','max'),separacion=('separacion','mean'),log_area=('log_area','mean'),solape=('solape','mean')),'geo_balance')
 aggregate(a)
def aggregate(a):
 r=[]
 for u in ['ambos','probar','calibrar']:
  sub=a if u=='ambos'else a[a.uso==u]
  for tp in ['ambas','123','234']:
   t=sub if tp=='ambas'else sub[sub.terna==tp]
   for (rule,c,k),q in t.groupby(['regla','clase','medida'],sort=False):
    info=dict(uso=u,terna=tp,regla=rule,clase=c,medida=k,n=q.n.sum(),estimables=q.estimables.sum(),
       total=q.total.sum(),positivos_comp=q.positivos.sum(),mediana_sesion=q.mediana.mean())
    h=q.groupby('animal').media.mean()
    r.append(dict(**info,**fit(h,tp=='ambas'and c in ('diferencia','candidata'))))
 x=pd.DataFrame(r)
 out(x,'geo_rasgos')
 k=x.query("uso=='ambos'and terna=='ambas'and regla=='principal'and clase in ('candidata','diferencia','identificada')and medida in ('completa','solapa','c_escala','c_sd_rel','r_max','snr','r_value')")[['clase','medida','n','total','media','mediana','li','ls','p_signos']]
 print(k.round(4).to_string(index=False),flush=True)
if __name__=='__main__':run()
