"""Compare spatial coverage and restrict prediction to common support in the 3 observations."""
from c74_giro import *
def exposure(x):
 zone,loc,rot=spatial(x,6)
 s=np.digitize(x['speed'],[2,5])*2+(x['r']>=.8)
 return np.bincount(s*36+zone,weights=x['dt'],minlength=216).reshape(6,36),s,zone
def common(q,e,mode):
 arrays=[y[0]for y in e]
 if mode=='libre':return [np.ones(len(x['t']))for x in q]
 if mode=='zona':
  a=np.stack([m.sum(0)for m in arrays])
  return [a.min(0)[z]/a[i,z]for i,(m,s,z)in enumerate(e)]
 assert mode=='estado'
 a=np.stack(arrays)
 return [a.min(0)[s,z]/m[s,z]for m,s,z in e]
def weighted(x,e,w):
 _,s,z=e;pos=x['frame'];j=x['com'];n=x['n']
 assert np.min(w)>=0 and w.max()<=1.+1.e-12
 pw=w[pos];wt=w*x['dt']
 occ=np.bincount(s*36+z,weights=wt,minlength=216).reshape(6,36)
 cw=occ/np.maximum(1.e-12,occ.sum(1,keepdims=True))
 raw=occ.sum(0)
 c=np.bincount(j*36+z[pos],weights=pw,minlength=n*36).reshape(n,36)
 counts=c.sum(1)
 d=np.bincount(j*6+s[pos],weights=pw,minlength=n*6).reshape(n,6)
 assert np.allclose(counts,d.sum(1))
 _,loc,rot=spatial(x,6)
 eff=counts**2/np.maximum(np.bincount(j,weights=pw*pw,minlength=n),1.e-12)
 return (raw/np.maximum(wt.sum(),1.e-12),c,loc,rot),cw,d,occ,eff
def subset(t,ok):
 u,cw,d,occ,eff=t
 return (u[0],u[1][ok],u[2],u[3]),cw,d[ok]
def predict_weights(train,test):
 q,w,h=train;t,cw,d=test
 a,n0=model(q)
 n=q[1].sum(1);m=t[1].sum(1)
 assert np.min(n)>0 and np.min(m)>0
 # Fractional effective counts may be <1. Use log of the unrounded counts; one is not a lower bound here.
 if n.min()>=1.:M=neighbors(n)
 else:M=neighbors(n/n.min())
 r=1+.1*(a/(a@t[0])[:,None]-1)
 log=np.log2(r);offset=np.log2(np.maximum(1.e-12,r@cw.T))
 rate=t[1]/m[:,None];state=d/m[:,None]
 b=np.sum(rate*log,axis=1);z=b-np.sum(state*offset,axis=1)
 other=np.sum(rate*(M@log),axis=1)-np.sum(state*(M@offset),axis=1)
 ans=np.stack((z-other,z,b),1).mean(0)
 ans[abs(ans)<1.e-12]=0.
 return ans
def run():
 a=[];b=[];info=[]
 for meta,g,ids in groups():
  q,y,st=trial_set(g);e=[exposure(x)for x in q]
  ma=np.stack([r[0]for r in e]);m=ma.sum(1);assert np.allclose(m.sum(1),660)
  times=np.diff([float(t['time'])for t in g])/3600
  z=dict(**meta,h12=times[0],h23=times[1],tres=st['tres'].sum(),comun=m.min(0).sum(),estados=ma.min(0).sum(),mismo1=sum(m.min(0)>=1.),
      visitadas_min=np.min((m>0).sum(1)),efectivas_min=np.min(660**2/(m**2).sum(1)))
  for i,s in enumerate(m):
   z['efectivas_'+str(i+1)]=660**2/(s@s)
   z['visitadas_'+str(i+1)]=sum(s>0)
  for tag,i,j in [('12',0,1),('13',0,2),('23',1,2)]:
   z['comun_'+tag]=np.minimum(m[i],m[j]).sum()
   z['estados_'+tag]=np.minimum(ma[i],ma[j]).sum()
  a.append(z)
  for label in ('libre','zona','estado'):
   weights=common(q,e,label)
   t=[weighted(x,h,w)for x,h,w in zip(q,e,weights,strict=True)]
   o=np.stack([r[3]for r in t])
   if label!='libre':
    assert np.allclose(o.sum(1),o[0].sum(0))
    if label=='estado':assert np.allclose(o,o[0])
   n=np.stack([r[0][1].sum(1)for r in t])
   eff=np.stack([r[4]for r in t])
   assert (n<=eff+1.e-5).all()and np.all(eff<=y.T+1.e-5)
   for low in (0,1,5):
    ok=st['tres']&(n.min(0)>1.e-9)&(n.min(0)>=low-1.e-10)
    r=dict(**meta,modo=label,piso=low,n=ok.sum(),total=st['tres'].sum(),tiempo=o[0].sum(),eventos_ef=eff[:,ok].sum(),peso=n[:,ok].sum())
    info.append(r)
    if sum(ok)<2 or o[0].sum()<=0:continue
    u={str(i+1):subset(z0,ok)for i,z0 in enumerate(t)}
    result={k:predict_weights(u[k[0]],u[k[1]])for k in PAIRS}
    for l,h in [('23','13'),('23','12'),('32','31'),('32','21'),('13','12'),('31','21')]:result[l+'-'+h]=result[l]-result[h]
    for key,v in result.items():
     b.append(dict(**r,par=key,ventaja=v[0],condicional=v[1],propio=v[2]))
  print('Soporte',meta['animal']+1,flush=True)
 a,b,i=map(pd.DataFrame,(a,b,info))
 for v,k in [(a,'cobertura'),(b,'cobertura_puntuacion'),(i,'cobertura_n')]:private(v,k)
 summarize(a,b,i)
def summarize(a,b,i):
 limits={'todos':a.animal,'dos':a.loc[a.visitadas_min>=2,'animal'],'cuatro':a.loc[a.mismo1>=4,'animal'],
       'cuatro180':a.loc[(a.mismo1>=4)&(a.comun>=180),'animal'],'cuatro_estado180':a.loc[(a.mismo1>=4)&(a.estados>=180),'animal']}
 overview=[]
 for k in a.columns.drop(['animal','tarea','grupo','cond','sex','edad','fecha']):
  y=a[k]
  overview.append(dict(medida=k,ratones=len(y),media=y.mean(),min=y.min(),mediana=y.median(),max=y.max()))
 out(overview,'cobertura')
 v=[];changes=[];qc=[]
 for name,w in limits.items():
  for (m,p),x in i[i.animal.isin(w)].groupby(['modo','piso']):
   qc.append(dict(filtro=name,modo=m,piso=p,ratones=len(x),ratones_utiles=sum(x.n>=2),n=x.n.sum(),n_all=x.total.sum(),
     eventos_ef=x.eventos_ef.sum(),peso=x.peso.sum(),t_medio=x.tiempo.mean(),t_min=x.tiempo.min(),t_max=x.tiempo.max()))
  t=b[b.animal.isin(w)]
  for (m,p,k),x in t.groupby(['modo','piso','par']):
   sel=(k in ('23-13','23-12','32-21')and name=='cuatro'and p==0)
   for label,y in [('conjunto',x),('sal',x[x.cond.eq('sal')]),('MK',x[x.cond.eq('MK')])]:
    for j in ('ventaja','condicional','propio'):
     h=y[j].to_numpy().copy();h[np.abs(h)<1.e-12]=0.
     v.append(dict(filtro=name,modo=m,piso=p,par=k,medida=j,condicion=label,n=y.n.sum(),**fit(h,sel and label=='conjunto'and j=='ventaja')))
   if sel:
    for s in contrast(x,'ventaja'):changes.append(dict(filtro=name,modo=m,piso=p,par=k,**s))
 z=pd.DataFrame(v);ix=z.p_signos.notna()
 z.loc[ix,'holm']=holm(z.loc[ix,'p_signos'])
 out(z,'cobertura_ventaja');out(qc,'cobertura_n')
 t=pd.DataFrame(changes);t['holm']=holm(t.p_intercambio);out(t,'cobertura_grupo')
 print(pd.DataFrame(overview).round(3).to_string(index=False),flush=True)
 print(z[ix][['modo','par','medida','n_animales','n','media','li','ls','positivos','p_signos','holm']].round(5).to_string(index=False),flush=True)
if __name__=='__main__':run()
