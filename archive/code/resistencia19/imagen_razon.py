"""Concordancia con tejido del cociente entre Sst y Lamp5. Solo salen estimaciones agregadas."""
from capas_memoria import sources,tissue,INH,ids,P,layers,pd,np,DATA,save,stats,holm,base
from comun import read,R
from rosmap_sst import single
from lamp5_validar import features
B=19999
def tissue_measures(z):
 assert (z[['Sst','Lamp5']]>0).all().all()
 t=pd.DataFrame(index=z.index)
 t['razon']=np.log(z.Sst/z.Lamp5);t['Sst']=np.log(z.Sst/z.I);t['Lamp5']=np.log(z.Lamp5/z.I)
 t['dens_s']=np.log(z.Sst);t['dens_l']=np.log(z.Lamp5);t['otras']=np.log(z.I-z.Sst-z.Lamp5)
 assert np.allclose(t.razon,t.dens_s-t.dens_l)
 return t
def norm(x):
 y=x-x.mean(axis=-2,keepdims=True)
 return y/(y**2).sum(axis=-2,keepdims=True)**.5
def control(x,c):
 if c is None:return x
 return x-c@(np.linalg.pinv(c)@x)
def pairs(g,c,a,b,tag,B=B,seed=851):
 x=g.to_numpy(float);n=len(g);assert np.isfinite(x).all()
 if c is not None:
  assert c.index.equals(g.index)
  c=np.column_stack([np.ones(n),(c-c.mean())/c.std()])
  assert np.isfinite(c).all() and np.linalg.matrix_rank(c)==c.shape[1]
  assert n>c.shape[1]+4
 def evals(q):
  y=norm(control(x[q],None if c is None else c[q]))
  return (y[...,a]*y[...,b]).sum(axis=-2)
 idx=np.arange(n)
 r=evals(idx)
 y=control(x,c)
 rk=norm(stats.rankdata(y,axis=0))
 rho=(rk[:,a]*rk[:,b]).sum(axis=0)
 loo=evals(np.asarray([idx[idx!=k] for k in idx]))
 rng=np.random.default_rng(seed)
 boot=np.concatenate([evals(rng.integers(0,n,size=(min(500,B-k),n))) for k in range(0,B,500)])
 assert np.isfinite(boot).all()
 low,high=np.quantile(boot,[.025,.975],axis=0)
 rows=[];delta=[]
 for i,(l,m) in enumerate(zip(a,b)):
  assert abs(r[i]-stats.pearsonr(y[:,l],y[:,m]).statistic)<1e-10
  dof=n-2-(0 if c is None else c.shape[1]-1)
  p=2*stats.t.sf(abs(r[i])*np.sqrt(dof/(1-r[i]**2)),dof)
  rows.append(dict(**tag,lectura=g.columns[l],imagen=g.columns[m],n=n,r=r[i],li=low[i],ls=high[i],rho=rho[i],p=p,min_omite=loo[:,i].min(),max_omite=loo[:,i].max()))
 return rows,boot
def contrasts(g,c,tag):
 fields=['razon','Sst','Lamp5']
 def col(k):return list(g.columns).index(k)
 a=[col(u+'_'+k) for u in ['ARN','ATAC'] for k in fields];b=[col(k) for k in fields]*2
 rows,boot=pairs(g,c,a,b,tag)
 out=[]
 for i,j,var in [(0,1,'razon_Sst_ARN'),(3,4,'razon_Sst_ATAC'),(0,3,'ARN_ATAC'),(1,4,'Sst_ARN_ATAC'),(2,5,'Lamp5_ARN_ATAC')]:
  diff=boot[:,i]-boot[:,j];li,ls=np.quantile(diff,[.025,.975])
  out.append(dict(**tag,contraste=var,n=len(g),r_a=rows[i]['r'],r_b=rows[j]['r'],dif=rows[i]['r']-rows[j]['r'],li=li,ls=ls))
 return rows,out
def validation(st,gross,raw,den,gn):
 assays=pd.concat([z.add_prefix(f+'_') for f,z in gn.items()],axis=1).loc[st.index]
 t=tissue_measures(st)
 pp=P.loc[t.index].copy()
 pp['tau']=pp.tau_MTG.rank(pct=True)
 cfg=['edad','mujer','tau']
 traj=['memoria','casi']
 sub=pp.index.intersection(ids);other=pp.index.difference(ids)
 assert len(sub)==10 and len(other)==14
 results=[];diff=[];decomp=[];controls=[];weight=[];follow=[]
 for label,h in [('capas',t),('bruta',tissue_measures(gross))]:
  g=assays.join(h)
  for sample,idx,adj in [('todas',pp.index,None),('otras',other,None),('seguimiento',sub,None),('ajustado',pp.dropna(subset=cfg).index,cfg)]:
   e,f=contrasts(g.loc[idx],pp.loc[idx,adj] if adj else None,dict(medida=label,muestra=sample))
   results+=e;diff+=f
  for source in ['ARN','ATAC']:
   x=assays[source+'_razon']
   r0=x.corr(h.razon)
   u=x.cov(h.dens_s)/(x.std()*h.razon.std())
   v=-x.cov(h.dens_l)/(x.std()*h.razon.std())
   assert abs(r0-u-v)<1e-10
   decomp.append(dict(medida=label,fuente=source,n=len(x),r=r0,parte_sst=u,parte_lamp5=v,corr_dens=h.dens_s.corr(h.dens_l)))
   w=h.assign(x=x)
   for k in ['dens_s','dens_l','otras','Sst','Lamp5']:
    otherpart=['dens_l','otras'] if k=='dens_s' else ['dens_s','otras'] if k=='dens_l' else ['dens_s','dens_l'] if k=='otras' else ['Lamp5' if k=='Sst' else 'Sst']
    for model,co in [('simple',[]),('mutuo',otherpart)]:
     a=single(w,w[k],co,'x')
     controls.append(dict(medida=label,fuente=source,componente=k,modelo=model,**a))
  for src,y in [('imagen_'+label,h.razon),('imagen_sst_'+label,h.Sst),('imagen_lamp5_'+label,h.Lamp5)]+([(src,assays[src+'_razon']) for src in ['ARN','ATAC']] if label=='capas' else []):
   for trg in traj:
    x=pp.loc[sub,trg]
    vec=y.loc[sub]
    r=stats.spearmanr(x,vec).statistic
    obs=[stats.spearmanr(x.drop(j),vec.drop(j)).statistic for j in sub]
    follow.append(dict(fuente=src,variable=trg,n=len(x),rho=r,min_omite=min(obs),max_omite=max(obs)))
 # Comparar quitando una capa y renormalizando las áreas.
 area=read(R/'areas_exactas.tsv').groupby('layer').area.sum()
 for ll in ['ninguna']+layers:
  q=area.drop(ll) if ll!='ninguna' else area
  wt=q/q.sum()
  h=tissue_measures(den.mul(wt,axis=0,level=1).groupby(level='id').sum())
  assert len(h)==24
  if ll=='ninguna':assert np.allclose(t.razon,h.razon)
  for src in ['ARN','ATAC']:
   for v in ['razon','Sst','Lamp5']:
    vv=assays[src+'_'+v]
    weight.append([ll,src,v,len(t),h[v].corr(vv),h[v].corr(t[v]),np.median(abs(h[v]-t[v]))])
 z=pd.DataFrame(results)
 i=z.index[(z.medida=='capas')&(z.muestra=='todas')&(z.imagen=='razon')]
 assert len(i)==2
 z.loc[i,'p_holm']=holm(z.loc[i,'p'].to_numpy())
 save(z,'imagen_acuerdo');save(pd.DataFrame(diff),'imagen_delta')
 d=pd.DataFrame(controls);d['q']=stats.false_discovery_control(d.p.to_numpy())
 save(d,'imagen_partes');save(pd.DataFrame(decomp),'imagen_suma')
 save(pd.DataFrame(weight,columns='fuera fuente variable n r correlacion_total mediana_dif'.split()),'imagen_quitar')
 save(pd.DataFrame(follow),'imagen_diez')
 print(z.query("medida=='capas' and (imagen=='razon' or muestra=='todas')")[['muestra','lectura','n','r','li','ls','rho','p_holm']].round(4).to_string(index=False),flush=True)
def reliability(raw,st):
 # Todos los cortes dentro de las máscaras originales. Discrepancias entre secciones y concordancia por donante.
 a=read(R/'areas_exactas.tsv').set_index(['id','Section','layer']).area.sort_index()
 m=pd.read_parquet(DATA/'merfish.parquet',columns=['id','Section','layer','Subclass','good'])
 d=m.loc[m.good & m.Subclass.isin(INH)].copy()
 for col in ['layer','Section']:d[col]=d[col].astype(str)
 u=d.groupby(['id','Section','layer','Subclass'],observed=True).size().unstack(fill_value=0).reindex(a.index,fill_value=0)
 u['I']=u[INH].sum(axis=1)
 cols=['Sst','Lamp5','I']
 u=u[cols]
 assert np.allclose(u.groupby(level=0).sum().loc[raw.index],raw[cols])
 den=u.div(a,axis=0)*1e6
 w=a.groupby(level=2).sum()/a.sum()
 assert np.allclose(den.mul(a/a.groupby(level=[0,2]).transform('sum'),axis=0).mul(w,axis=0,level=2).groupby(level=[0]).sum().loc[st.index],st[cols])
 std=den.mul(w,axis=0,level=2).groupby(level=[0,1]).sum()
 gross=u.groupby(level=[0,1]).sum().div(a.groupby(level=[0,1]).sum(),axis=0)*1e6
 out=[]
 for label,g in [('bruta',gross),('capas',std)]:
  assert len(g)==48
  f=tissue_measures(g)
  keys=[v for v,x in f.groupby(level=0) if len(x)>=2]
  assert len(keys)==15
  groups=[f.loc[k].to_numpy() for k in keys]
  # Pares de cortes al azar, una observación por donante.
  n=4999;rng=np.random.default_rng(3286)
  i=[np.argpartition(rng.random((n,len(z))),1,axis=1)[:,:2] for z in groups]
  u1=np.stack([z[j[:,0]] for z,j in zip(groups,i)],axis=1)
  u2=np.stack([z[j[:,1]] for z,j in zip(groups,i)],axis=1)
  corr=(norm(u1)*norm(u2)).sum(axis=1)
  # ICC(1,1) por ANOVA de una vía, tamaño eficaz con número desigual de cortes.
  k=len(keys)
  means=np.stack([z.mean(axis=0) for z in groups])
  within=np.stack([((z-z.mean(axis=0))**2).sum(axis=0) for z in groups])
  size=np.array([len(z) for z in groups],float)[:,None]
  def icc(i):
   a=means[i];m=size[i];n=m.sum(axis=1);x=(a*m).sum(axis=1)/n
   between=((a-x[:,None])**2*m).sum(axis=1)/(k-1)
   noise=within[i].sum(axis=1)/(n-k)
   eff=(n-(m**2).sum(axis=1)/n)/(k-1)
   return (between-noise)/(between+(eff-1)*noise)
  obs=icc(np.arange(k)[None])[0]
  boot=icc(rng.integers(0,k,(B,k)))
  assert np.isfinite(boot).all() and np.isfinite(corr).all()
  for j,key in enumerate(f.columns):
   out.append([label,key,k,int(size.sum()),n,*np.quantile(corr[:,j],[.025,.5,.975]),obs[j],*np.quantile(boot[:,j],[.025,.975])])
 rel=pd.DataFrame(out,columns='medida variable n cortes repeticiones par_li par_med par_ls icc li ls'.split())
 save(rel,'imagen_repite')
 print(rel[rel.medida=='capas'].round(4).to_string(index=False),flush=True)
def depth(groups):
 fits={src:g.loc[ids] for src,g in groups.items()}
 x=P.loc[ids,base+['memoria','casi']].copy()
 C=np.column_stack([np.ones(len(x)),x[base]])
 F=np.eye(len(x))-C@np.linalg.pinv(C)
 rng=np.random.default_rng(5482)
 m=4999
 sizes=np.minimum(fits['ARN'].I.to_numpy(),fits['ATAC'].I.to_numpy())
 assert len(sizes)==47 and sizes.min()>=100
 data=[]
 for i,ns in [('por_persona',sizes),('fijo',np.full_like(sizes,sizes.min()))]:
  bank={}
  for src,g in fits.items():
   draws=[]
   for (_,z),t in zip(g.iterrows(),ns):
    a,b,c=int(z.Sst),int(z.Lamp5),int(z.I-z.Sst-z.Lamp5)
    y=rng.multivariate_hypergeometric([a,b,c],int(t),size=m)
    assert (y.sum(axis=1)==t).all()
    draws.append(np.log((y[:,0]+.5)/(y[:,1]+.5)))
   bank[src]=norm(F@np.asarray(draws))
  for var in ['memoria','casi']:
   y=norm(F@x[[var]].to_numpy())[:,0]
   a,b=[y@bank[k] for k in ['ARN','ATAC']]
   for src,r in [('ARN',a),('ATAC',b),('diferencia',a-b)]:
    data.append([i,src,var,len(x),m,ns.min(),np.median(ns),ns.max(),*np.quantile(r,[.025,.5,.975]),np.mean(r>0)])
 d=pd.DataFrame(data,columns='modo fuente variable n repeticiones minimo mediana maximo li central ls positivo'.split())
 save(d,'imagen_recuento')
 print(d[d.variable=='memoria'].round(4).to_string(index=False))
if __name__=='__main__':
 c,den,st,gross,raw,*_=tissue()
 groups=sources()
 validation(st,gross,raw,den,{k:features(z) for k,z in groups.items()})
 reliability(raw,st);depth(groups)
