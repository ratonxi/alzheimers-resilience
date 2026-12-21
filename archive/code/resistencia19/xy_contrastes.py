from seleccion_imagen import *
from xy_geometria import totals_xy
def data_xy():
 u=pd.read_parquet(DATA/'xy_asignacion.parquet')
 ar=pd.read_parquet(DATA/'xy_superficie.parquet')
 return list(totals_xy(u,ar))
def main():
 p,q=dataset()
 x=sources()
 gn={k:features(z) for k,z in x.items()}
 f=pd.concat([z.add_prefix(k+'_') for k,z in gn.items()],axis=1)
 rows=[];effects=[];follow=[];counts=[];contrast=[]
 quart=pd.qcut(p.tau_MTG,4,labels=False)
 for a in range(4):
  item=quart[quart==a].index
  counts.append([a+1,len(item),p.loc[item,'dens'].notna().sum()])
 models=data_xy()
 for subset,name,g,s in models:
  tage=dict(cortes=subset,etiqueta=name)
  if subset=='exacta' and name=='actual':
   for j in range(4):counts[j].append(len(g.index.intersection(quart[quart==j].index)))
  t=p.loc[g.index].copy()
  if s is not None:t['dens']=np.log(s.Sst)
  t['imagen']=np.log(g.Sst/g.N)
  if subset=='antigua':assert np.allclose(t.dens,p.loc[t.index,'dens'])
  for style in ['comun','propio']:
   h=t.copy()
   if style=='propio':h['tau']=h.tau_MTG.rank(pct=True)
   checks=[('imagen','base',[]),('marcador','base',[]),('fraccion','base',[]),('marcador','imagen',['imagen'])]
   if s is not None:checks+=[('dens','base',[]),('marcador','dens',['dens']),('fraccion','dens',['dens'])]
   for outcome,tag,adj in checks:
    v=measure(h,outcome,AGE+adj,19999 if outcome in ['dens','marcador'] and tag in ['dens','base'] else 4999)
    effects.append(dict(**tage,rango=style,medida=outcome,ajuste=tag,**v))
  for mask,k in [('bruta',g)]+([('capas',s)] if s is not None else []):
   z=tissue_measures(k)
   tag=dict(**tage,imagen_tipo=mask)
   d=f.loc[z.index].join(z)
   q1,q2=contrasts(d,None,tag)
   rows+=q1
   contrast+=q2
   j=ids.intersection(z.index)
   for sig in ['razon','Sst','Lamp5']+(['dens_s','dens_l'] if mask=='capas' else []):
    for y in ['memoria','casi']:
     w=z.loc[j,sig];v=P.loc[j,y]
     r=stats.spearmanr(w,v).statistic
     val=[stats.spearmanr(w.drop(i),v.drop(i)).statistic for i in j]
     follow.append(dict(**tag,senal=sig,variable=y,n=len(j),rho=r,min_omite=min(val),max_omite=max(val)))
   if mask=='capas':
    for k in ['ARN','ATAC']:
     for sig,kind in [('Sst','dens_s'),('Lamp5','dens_l')]:
      q1,_=pairs(d,None,[list(d.columns).index(k+'_'+sig)],[list(d.columns).index(kind)],tag)
      rows+=q1
 c=pd.DataFrame(counts,columns='cuartil total original extendida'.split())
 c['n_sin_imagen']=c.total-c.extendida
 save(c,'xy_cuartiles')
 v=pd.DataFrame(rows);e=pd.DataFrame(effects);h=pd.DataFrame(follow)
 assert np.isclose(e.query("cortes=='antigua' and rango=='propio' and medida=='marcador' and ajuste=='dens'").cambio.item(),-1.2264,atol=.001)
 assert np.isclose(v.query("cortes=='antigua' and imagen_tipo=='capas' and lectura=='ARN_Sst' and imagen=='Sst'").r.item(),.80016468)
 for t in (e,v):t['q']=stats.false_discovery_control(t.p.to_numpy())
 save(v,'xy_acuerdo');save(e,'xy_tau');save(h,'xy_memoria');save(pd.DataFrame(contrast),'xy_delta')
 print(c.to_string(index=False),flush=True)
 print(e.query("cortes!='anot' and ((medida=='marcador' and ajuste in ['base','dens']) or medida=='dens')")[['cortes','etiqueta','rango','medida','ajuste','n','cambio','li','ls','p']].round(4).to_string(index=False))
 print(v.query("imagen_tipo=='capas' and lectura.str.startswith('ARN')",engine='python')[['cortes','etiqueta','lectura','imagen','n','r','li','ls']].round(4).to_string(index=False))
 print(h.query("imagen_tipo=='capas' and variable=='memoria' and senal in ['razon','dens_s']")[['cortes','etiqueta','senal','n','rho','min_omite','max_omite']].round(4).to_string(index=False))
if __name__=='__main__':main()
