from membrana_cultivos import *
def verify():
 scores=tab('mem_cultivos_pesos');data=cultures()
 tab1=tab('mem_cotas')
 figs=[]
 for src,mm in scores[scores.modelo.eq('equilibrado')].groupby('fuente',sort=False):
  g=mm.set_index('gen').peso
  a=data['todos'][g.index].values.T
  s=span(a,g.values,eps=.0035,max_iter=48000)
  q=tab1[(tab1.fuente==src)&(tab1.modelo=='equilibrado')&tab1.ajuste.eq('todos')&tab1.ref.eq('uniprot')].iloc[0]
  assert s['cota']<=q.cota+1.e-7 and s['alcance']<=s['cota']+1.e-7
  d=culture0()[g.index]
  pars=[]
  # Cada omitida es una media distinta de cuatro, tres, dos o una preparación.
  for j in range(len(d)):
   t=mean0(d.drop(d.index[j])).T.to_numpy()
   low,high=innerbounds(t,g.values)
   pars.append(high[0]-low[0])
  r=dict(fuente=src,**s,rep_min=min(pars),rep_med=np.median(pars),rep_max=max(pars))
  print(src,round(s['alcance'],5),round(s['cota'],5),s['it'],round(max(pars),4),flush=True)
  figs.append(r)
  save(figs,'mem_cotas_finas')
if __name__=='__main__':verify()
