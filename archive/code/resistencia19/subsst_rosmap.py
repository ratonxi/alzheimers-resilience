from rosmap_sst import *
from itertools import combinations
def fit():
 t,tx,pubcorr,assoc,cm=source()
 rows=[];co=[];ceros=[]
 for name,m in t.items():
  g=m.dropna(subset=B+[Y]).copy()
  g['conjunto']=np.log(g.SST4)
  def add(parent,k,sign,denom,signal='fraccion',g=g):
   rate=g[k]/g[denom]
   assert rate.between(0,1).all()
   var='conjunto' if parent=='SST4' else 'conjunto_pv'
   g=g.copy()
   g['conjunto_pv']=np.log(g.PV4)
   for label,terms,who in [('lesiones',B,g),('mutuo',B+[var],g),('calidad',B+[var]+Q[name],g.dropna(subset=Q[name]))]:
    rows.append(dict(fuente=name,grupo=parent,subtipo=k,referencia=sign,modelo=label,medida=signal,ceros=(rate.loc[who.index]==0).sum(),**single(who,np.sqrt(rate.loc[who.index]),terms)))
   if name=='nucleos':
    who=g[g.niareagansc.isin([1.,2.])]
    rows.append(dict(fuente=name,grupo=parent,subtipo=k,referencia=sign,modelo='nia',medida=signal,ceros=(rate.loc[who.index]==0).sum(),**single(who,np.sqrt(rate.loc[who.index]),B+[var])))
  for panel,keys in [('SST4',SST),('PV4',PV)]:
   for k in keys:
    add(panel,k,panel,panel)
    ceros.append([name,panel,k,len(g),(g[k]==0).sum(),g[k].median(),(g[k]/g[panel]).median()])
   for x,y in combinations(keys,2):
    sub=g[(g[x]+g[y])>0].copy()
    sub['ambas']=sub[x]+sub[y]
    add(panel,x,y,'ambas','pares',sub)
 for panel,keys in [('SST4',SST),('PV4',PV)]:
  for k in keys:
   a=t['nucleos'].loc[tx.index]
   u=a[k]/a[panel];v=tx[k]/tx[panel]
   r=stats.pearsonr(u,v);s=r.confidence_interval()
   co.append([panel,k,len(u),r.statistic,s.low,s.high,stats.spearmanr(u,v).statistic])
 u=pd.DataFrame(rows)
 u['q_global']=stats.false_discovery_control(u.p.to_numpy())
 u['q_panel']=u.groupby(['fuente','modelo','medida','grupo']).p.transform(lambda x:stats.false_discovery_control(x.to_numpy()))
 out(u,'interna')
 def cross(u,columns):
  v=u.pivot(index=columns,columns='fuente',values=['n','r','p','q_panel','mejora'])
  v.columns=['_'.join(r) for r in v.columns]
  v=v.reset_index()
  v['p_ambas']=np.where(v.r_nucleos*v.r_inferida>0,np.maximum(v.p_nucleos,v.p_inferida),1.)
  v['q_ambas']=stats.false_discovery_control(v.p_ambas.to_numpy())
  v['q_panel']=v.groupby(['modelo','medida','grupo']).p_ambas.transform(lambda x:stats.false_discovery_control(x.to_numpy()))
  return v
 v=cross(u[u.modelo!='nia'],['grupo','subtipo','referencia','modelo','medida'])
 out(v,'interna_dos')
 out(pd.DataFrame(ceros,columns='fuente grupo subtipo n ceros mediana fraccion'.split()),'interna_soporte')
 c=pd.DataFrame(co,columns='grupo subtipo n r li ls rho'.split())
 out(c,'interna_acuerdo')
 print(c.round(4).to_string(index=False))
 print(v.query("grupo=='SST4' and medida=='fraccion'")[['subtipo','modelo','r_nucleos','r_inferida','p_nucleos','p_inferida','p_ambas','q_ambas','q_panel']].round(5).to_string(index=False))
 print(v.nsmallest(4,'p_ambas')[['grupo','subtipo','referencia','modelo','r_nucleos','r_inferida','p_nucleos','p_inferida','q_ambas']].round(5).to_string(index=False))
if __name__=='__main__':fit()
