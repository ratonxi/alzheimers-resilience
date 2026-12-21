from anatomia import tissue,layers,INH,EXC,ids,P,pd,np,DATA,save,stats
from rosmap_sst import single,holm
from regional_memoria import base
import itertools
ref=['L2/3 IT','L4 IT','L5 IT','L6 IT']
def layersfit(ct):
 # P(capa | clase excitadora) y razón Sst o I por excitadora en cada capa.
 x=ct[ref].to_numpy(dtype=float)
 p=x/x.sum(axis=0)
 return p.T@(ct[['Sst','I']].to_numpy()/ct.E.to_numpy()[:,None])
def anchored(g,c,lset,people,exclude_self=False):
 q=c.loc[c.index.get_level_values('id').isin(people)]
 data=q.groupby(level='layer').sum().loc[lset]
 A=layersfit(data)
 az=g[ref].to_numpy()@A
 if exclude_self:
  for i,key in enumerate(g.index):
   if key in people:az[i]=g.iloc[i][ref].to_numpy().astype(float)@layersfit(data-q.loc[key].loc[lset])
 return np.log(az[:,0]/az[:,1])
def check(c,lset,seed=401):
 rng=np.random.default_rng(seed)
 refc=c.groupby(level='layer').sum().loc[lset]
 vals=[]
 for key in c.index.get_level_values(0).unique():
  obs=c.loc[key].loc[lset];W=layersfit(refc-obs)
  wt=rng.dirichlet(np.ones(len(lset)),size=4999)
  combined=wt@obs.to_numpy();ix=obs.columns
  approx=(wt@obs[ref].to_numpy())@W
  base=obs.sum()
  a=base[ref].to_numpy(float)@W
  delta0=combined[:,ix.get_loc('Sst')]/combined[:,ix.get_loc('I')]-base.Sst/base.I
  delta1=approx[:,0]/approx[:,1]-a[0]/a[1]
  assert np.isfinite(np.c_[delta0,delta1]).all()
  vals.append([np.corrcoef(delta0,delta1)[0,1],(delta0*delta1>0).mean(),np.sqrt(np.mean(delta0**2))*100,np.sqrt(np.mean((delta0-delta1)**2))*100,stats.linregress(delta1,delta0).slope])
 return np.asarray(vals)
def sources():
 res={}
 for source,p in [('ARN','rna_final.parquet'),('ATAC','atac_orden.parquet')]:
  a=pd.read_parquet(DATA/p,columns=['id','multi','ok','sub'])
  x=a[(~a.multi)&a.ok&a['sub'].isin(INH+EXC)].copy()
  g=x.groupby(['id','sub'],observed=True).size().unstack(fill_value=0)
  g['I']=g[INH].sum(axis=1);g['E']=g[EXC].sum(axis=1);g['N']=g.I+g.E
  assert (g.loc[ids,'Sst']>0).all() and (g.loc[ids,ref]>0).all().all()
  res[source]=g
 return res
def ratio(g):
 return np.log(g.Sst.mask(g.Sst==0,.5)/g.I)
def main():
 c,den,st,gross,raw,allc,sup,qc=tissue()
 ct=c.groupby(level='layer').sum().loc[layers].copy()
 ct['fracSST']=ct.Sst/ct.I;ct['fracLamp5']=ct.Lamp5/ct.I
 save(ct.reset_index(),'capas_referencia')
 summaries=[]
 for tag,lset in [('sin_L1',layers[1:]),('todo',layers)]:
  sim=check(c,lset)
  for col,key in enumerate(['r','signo','rmse0','rmse','pendiente']):
   summaries.append([tag,key,len(raw),4999,*np.quantile(sim[:,col],[0,.25,.5,.75,1])])
 sim=pd.DataFrame(summaries,columns='modo variable n sorteos min q25 mediana q75 max'.split());save(sim,'capas_simulacion')
 print(sim.round(4).to_string(index=False),flush=True)
 comp=[];res=[];extra=[];diff=[]
 groups=sources()
 for source,g in groups.items():
  g=g.copy()
  g['x']=ratio(g)
  g['aprox']=anchored(g,c,layers[1:],raw.index,True)
  g['completo']=anchored(g,c,layers,raw.index,True)
  g['indep']=anchored(g,c,layers[1:],raw.index.difference(ids),True)
  for i,k in enumerate(ref[1:]):g['ref'+str(i)]=np.log(g[k]/g[ref[0]])
  g['mix']=np.log(g.I/g.N)
  g['xc']=g.x-g.aprox
  gs=g.loc[raw.index]
  for var,x,y in [('real',gs.x,ratio(raw)),('capas',gs.x,ratio(st)),('estandar',gs.x,np.log(st.Sst)),('aprox',gs.aprox,ratio(raw)),('corregido',gs.xc,ratio(st)),('diferencia',gs.aprox,ratio(raw)-ratio(st))]:
   r=stats.pearsonr(x,y);ci=r.confidence_interval()
   comp.append([source,var,len(gs),r.statistic,ci.low,ci.high,r.pvalue,stats.spearmanr(x,y).statistic])
  d=P.loc[ids,base+['memoria','casi','rin','pmi','ph','lewy','late','microinfartos','tau_MTG','ab_MTG']].join(g)
  assert len(d)==47
  d['lt']=np.log(d.tau_MTG+.01);d['la']=np.log(d.ab_MTG+.01)
  opt=['rin','pmi','ph','lewy','late','microinfartos','lt','la']
  print(source,'r con mezcla',d.x.corr(d.aprox),flush=True)
  for y in ['memoria','casi']:
   for tag,adj in [('partida',[]),('mezcla',['aprox']),('L1',['completo']),('otros_donantes',['indep']),('tres_razones',['ref0','ref1','ref2']),('mas_proporcion',['aprox','mix']),('todo',opt),('todo_mezcla',opt+['aprox']),('todo_razones',opt+['ref0','ref1','ref2'])]:
    dd=d.dropna(subset=adj)
    v=single(dd,dd.x,base+adj,y)
    res.append(dict(fuente=source,variable=y,ajuste=tag,r_aprox=dd.x.corr(dd.aprox),**v))
   for key in ['aprox','xc']:
    res.append(dict(fuente=source,variable=y,ajuste=key,r_aprox=d.x.corr(d.aprox),**single(d,d[key],base,y)))
   for k in INH+['sin_Lamp5','resto']:
    if k=='Sst':continue
    bot=d.I-d.Lamp5 if k=='sin_Lamp5' else d.I-d.Sst if k=='resto' else d[k]
    x=np.log((d.Sst+.5)/(bot+.5))
    v=single(d,x,base,y)
    extra.append(dict(fuente=source,variable=y,denominador=k,ceros=int((bot==0).sum()),**v))
  if source=='ARN':
   j=raw.index.intersection(ids)
   for label,x in [('crudo',ratio(raw)),('estandarizado',ratio(st)),('densidad',np.log(st.Sst)),('ARN',d.x),('ATAC',ratio(groups['ATAC']))]:
    for y in ['memoria','casi']:
     w=stats.spearmanr(x.loc[j],d.loc[j,y])
     rs=[]
     for ix in j:
      jj=j.drop(ix);rs.append(stats.spearmanr(x.loc[jj],d.loc[jj,y]).statistic)
     diff.append([label,y,len(j),w.statistic,min(rs),max(rs)])
 v=pd.DataFrame(comp,columns='fuente variable n r li ls p rho'.split())
 v['q']=stats.false_discovery_control(v.p.to_numpy())
 save(v,'capas_pareado');print(v.round(3).to_string(index=False))
 for table,key in [(res,'capas_memoria'),(extra,'capas_razones')]:
  z=pd.DataFrame(table)
  z['q']=stats.false_discovery_control(z.p.to_numpy())
  z['p_holm']=holm(z.p.to_numpy())
  save(z,key)
  cols=['ajuste' if key=='capas_memoria' else 'denominador','n','r','p','q','p_holm','mejora']
  print(z.query("variable=='memoria' and fuente=='ARN'")[cols].round(5).to_string(index=False),flush=True)
 d=pd.DataFrame(diff,columns='fuente variable n rho omite_min omite_max'.split());save(d,'capas_diez')
 print(d.round(4).to_string(index=False))
if __name__=='__main__':main()
