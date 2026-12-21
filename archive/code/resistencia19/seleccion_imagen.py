from marcador_tejido import *
def dataset():
 z,st,_=get()
 s=z['Sst']
 A=read(R/'partes_valores_ATAC.tsv').query("grupo=='ATAC_pred' and tipo=='Sst'").set_index('id')
 f=pd.DataFrame({name:features(t)['Sst'] for name,t in sources().items()})
 a=np.column_stack([f.loc[st.index],np.log(st.loc[st.index,'Sst'])])
 a_fit=learn(a,'dual')
 o=np.asarray([evaluate(learn(np.delete(a,i,axis=0),'dual'),a[i:i+1,:2])[0,0] for i in range(len(a))])
 d=metrics({},a[:,2],o,(a[:,2].sum()-a[:,2])/(len(a)-1))
 assert abs(d['mejora']-45.6588)<1.e-3
 def build(q):
  p=P.loc[q.index].copy()
  for k in ['n4','nt','den','meanumi']:p[k]=np.log(q[k])
  p['marcador']=np.log(q.detection);p['fraccion']=np.log(q.f)
  p['tau']=p.tau_MTG.rank(pct=True)
  p['dens']=np.log(st.Sst)
  p=p.join(f)
  assert np.isfinite(p[['tau','fraccion','marcador','ARN','ATAC']]).all().all()
  p['indice']=evaluate(a_fit,p[['ARN','ATAC']].to_numpy())[:,0]
  p.loc[p.index.isin(st.index),'indice']=np.nan
  return p
 p=build(s);q=build(A)
 assert len(p)==82 and len(q)==25 and p.dens.notna().sum()==24
 return p,q
def slopes(d,i):
 C=matrix(d,AGE)
 m=np.column_stack([C,d.tau])
 y=d[['marcador','fraccion']].to_numpy()
 x=m[i]
 assert np.linalg.matrix_rank(x).min()==m.shape[1]
 b=(pinv(x)@y[i])
 return .5*b[:,-1,:]
def contrast(p):
 a=p.dropna(subset=['dens']);b=p[p.dens.isna()]
 desc=[]
 for key in ['edad','mujer','braak','cerad','adnc','tau_MTG','tau','rin','pmi','ph','n4','nt','den','meanumi','fraccion','marcador']:
  v=a[key].dropna();w=b[key].dropna()
  desc.append([key,len(v),len(w),v.mean(),w.mean(),v.median(),w.median(),(v.mean()-w.mean())/np.sqrt((v.var()+w.var())/2)])
 d=pd.DataFrame(desc,columns='variable n_con_imagen n_sin_imagen media_con media_sin mediana_con mediana_sin d'.split())
 save(d,'contraste_muestra')
 print(d[['variable','n_con_imagen','n_sin_imagen','d']].round(3).to_string(index=False),flush=True)
 M=19999
 rng=np.random.default_rng(451)
 def draw(x):return slopes(x,rng.integers(0,len(x),size=(M,len(x))))
 diff=draw(a)-draw(b)
 out=[];obs=[]
 for i,var in enumerate(['marcador','fraccion']):
  v,w=(single(g,g.tau,AGE,var) for g in [a,b])
  effect=.5*(v['coef']-w['coef'])
  sd=.5*np.hypot(v['se']/v['sd_x'],w['se']/w['sd_x'])
  # HC3 de la regresión conjunta con interacciones con el grupo.
  G=np.asarray(p.dens.notna(),float);x=matrix(p,AGE)
  x=np.column_stack([x,G[:,None]*x,p.tau,G*p.tau])
  L=pinv(x);y=p[var].to_numpy()
  h=(L.T*x).sum(axis=1)
  check=.5*np.linalg.norm(L[-1]*(y-x@(L@y))/(1.-h))
  assert np.isclose(check,sd) and np.isclose(.5*(L@y)[-1],effect)
  pval=2*stats.t.sf(abs(effect/sd),len(p)-8)
  out.append([var,len(a),len(b),v['coef']*.5,w['coef']*.5,effect,sd,pval,*np.exp([effect,*np.quantile(diff[:,i],[.025,.975])])])
  obs.append(v['coef']*.5)
 c=pd.DataFrame(out,columns='variable n_con_imagen n_sin_imagen b_con b_sin diferencia se p cociente li ls'.split())
 c['p_holm']=holm(c.p.to_numpy())
 save(c,'contraste_interaccion')
 print(c.round(5).to_string(index=False),flush=True)
 sens=[]
 strat=p.assign(estrato=pd.qcut(p.tau,4,labels=False))
 def subset(pool,n):
  return pool[np.argpartition(rng.random((M,len(pool))),n-1,axis=1)[:,:n]]
 groups=[]
 for _,part in strat.groupby(['estrato','mujer']):
  k=part.dens.notna().sum()
  if k>0:groups.append(subset(p.index.get_indexer(part.index),k))
 for key,sel in [('libre',subset(np.arange(len(p)),24)),('estratos',np.concatenate(groups,axis=1))]:
  assert sel.shape==(M,24)
  assert np.all(np.diff(np.sort(sel,axis=1),axis=1)>0)
  v=slopes(p,sel)
  for i,name in enumerate(['marcador','fraccion']):
   sens.append([key,name,M,24,100*np.expm1(obs[i]),*np.quantile(100*np.expm1(v[:,i]),[.025,.5,.975]),(v[:,i]>=obs[i]).mean()])
 r=pd.DataFrame(sens,columns='grupo variable repeticiones n observado li mediana ls igual_superior'.split())
 save(r,'contraste_submuestras');print(r.round(4).to_string(index=False))
 return a,b
def regress(p,q,a,b):
 out=[]
 for label,g in [('con_imagen',a),('sin_imagen',b),('total',p),('multi',q)]:
  for mode in ['comun','propio'] if label in ['con_imagen','sin_imagen'] else ['comun']:
   x=g.copy()
   if mode=='propio':x['tau']=x.tau_MTG.rank(pct=True)
   for adjust,added in [('base',[]),('fraccion',['fraccion']),('ARN',['ARN']),('ATAC',['ATAC']),('dos',['ARN','ATAC']),('dens',['dens']),('indice',['indice'])]:
    if (adjust=='indice' and label!='sin_imagen') or (adjust=='dens' and label!='con_imagen'):continue
    for extra,co in [('simple',[]),('calidad',Q)]:
     for outcome in ['marcador','fraccion'] if adjust=='base' else ['marcador']:
      if mode=='propio' and (adjust!='base' or extra!='simple'):continue
      primary=adjust=='base' and extra=='simple' and mode=='comun'
      d=measure(x,outcome,AGE+co+added,19999 if primary else 2499)
      out.append(dict(muestra=label,rango=mode,medida=outcome,ajuste=adjust,controles=extra,**d))
 t=pd.DataFrame(out)
 t['q']=stats.false_discovery_control(t.p.to_numpy())
 for group,v in [('total',-50.39379748),('multi',-69.11835555)]:
  w=t.query("muestra==@group and medida=='marcador' and ajuste=='base' and controles=='simple'")
  assert np.isclose(w.cambio.item(),v)
 save(t,'contraste_ajustes')
 print(t.query("controles=='simple' and rango=='comun' and medida=='marcador'")[['muestra','ajuste','n','cambio','li','ls','p','q']].round(3).to_string(index=False),flush=True)
if __name__=='__main__':
 p,q=dataset();a,b=contrast(p);regress(p,q,a,b)
