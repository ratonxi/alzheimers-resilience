"""Heterogeneity test with common per-image permutations inside strata (not independent shuffling by neuron)."""
from d73_cuenta import *
from d73_rafagas_otra import response,score
def conditions(u,d):
 # Construct the coefficient vector that maps image outcomes to the within-unit slope.
 t=u.copy()
 keys=['unidad','eventos','carga','prueba','clase']
 a=t.groupby(keys)
 x=(t.r10-a.r10.transform('mean')).to_numpy()
 t['xc']=x;t['xx']=x*x
 stats0=t.groupby('unidad').xx.sum()
 cells=stats0[stats0>1.e-10].index
 if len(cells)<1:return
 v=np.zeros((len(cells),len(d)))
 z=cells.get_indexer(t.unidad);r=z>=0
 v[z[r],t.ix.to_numpy()[r]]=x[r]
 den=np.sum(v*v,axis=1)
 slope=v/den[:,None]
 assert np.max(abs(slope.sum(1)))<1.e-10
 assert np.allclose(den,stats0.loc[cells].to_numpy())
 direct=score(t,extra=['clase'])
 assert direct['unidades']==len(cells)
 assert abs(np.average(slope@d.acierto.to_numpy(float),weights=den)-direct['b'])<1.e-9
 return slope,den,cells
def permute(d,count,seed):
 y=d.acierto.to_numpy(float)
 g=groups_key(d)
 rng=np.random.default_rng(seed)
 obs=np.broadcast_to(y,(count+1,len(y))).copy()
 for v in np.unique(g):
  ix=np.flatnonzero(g==v)
  obs[1:,ix]=y[ix][np.argsort(rng.random((count,len(ix))),axis=1)]
  assert np.all(obs[:,ix].sum(1)==y[ix].sum())
 return obs
def main():
 b=4999;rows=[];results={};signs=[];census=[]
 for n in ('001187','000004'):
  seen={}
  for i,h,q in ids(n):
   for j,x in enumerate(trains(q)):seen.setdefault(key(x),[]).append(i)
  shared={j for k in seen.values()if len(k)>1 for j in k}
  for i,h,q in ids(n):
   d=delayed4(q)if n=='000004'else delayed(n,q)
   p=permute(d,b,731100+int(n)*1000+i)
   x,u=response(q,d,.2,1.)
   if x is None:continue
   for region in REG:
    for label in ('todas','estricta'):
     if label=='estricta'and (i in shared or n=='000004' and not groups(n,q)):continue
     t=x[x.region.eq(region)]
     if label=='estricta':t=t[t.excluir.eq(0)]
     if len(t)==0:continue
     w=conditions(t,d)
     if w is None:continue
     M,den,cells=w;z=p@M.T
     for threshold in (0.,1.):
      use=den>=threshold
      if sum(use)<2:continue
      s=z[:,use]
      nullvar=s.var(0,ddof=1)
      active=nullvar>1.e-12
      if sum(active)<2:continue
      s=s[:,active]
      event=den[use][active]
      normalized=(s-s.mean(0))/s.std(0,ddof=1)
      info=dict(datos=n,region=region,grupo=label,umbral=threshold)
      coef=s[0]
      census.append(dict(**info,ses=i,per=h,unidades=len(coef),positivas=int((coef>1.e-10).sum()),negativas=int((coef< -1.e-10).sum()),denominador=event.sum()))
      for desc,values in [('dispersion',s.std(1,ddof=1)),('normalizada',normalized.std(1,ddof=1)),('media_abs',abs(s).mean(1)),('diferencia',np.ptp(s,axis=1))]:
       z0=(n,region,label,threshold,desc)
       results.setdefault(z0,{}).setdefault(h,[]).append(values)
  print('Calculado',n,len(results),flush=True)
 f=pd.DataFrame(census)
 for z,p in sorted(results.items()):
  a=np.stack([np.mean(lst,axis=0)for lst in p.values()])
  v=a.mean(0)
  meta=dict(zip(('datos','region','grupo','umbral','estimador'),z,strict=True))
  g=f[(f.datos==z[0])&(f.region==z[1])&(f.grupo==z[2])&(f.umbral==z[3])]
  assert len(g)==sum(len(lst)for lst in p.values())
  if len(a)<3:continue
  # The first statistic is the originally observed ordering, the other 4999 are random permutations.
  lo,hi=np.quantile(v[1:],[.025,.975])
  null=v[1:].mean()
  b0=est(a[:,0]-a[:,1:].mean(1))
  rows.append(dict(**meta,personas=len(a),sesiones=len(g),unidades=g.unidades.sum(),positivas=g.positivas.sum(),negativas=g.negativas.sum(),
     real=v[0],media_nula=null,menor_nula=lo,mayor_nula=hi,delta=v[0]-null,li=b0['li'],ls=b0['ls'],
     p_superior=np.mean(v>=v[0]-1.e-12),p_inferior=np.mean(v<=v[0]+1.e-12)))
 w=pd.DataFrame(rows)
 w['p_doble']=np.minimum(1,2*np.minimum(w.p_superior,w.p_inferior))
 w['holm']=w.groupby(['datos']).p_doble.transform(adjust)
 save(w,'heterogeneidad')
 print(w.query('grupo=="todas" and umbral==0 and estimador=="dispersion"').round(5).to_string(index=False))
if __name__=='__main__':main()
