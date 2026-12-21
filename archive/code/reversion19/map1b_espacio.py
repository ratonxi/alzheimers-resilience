from xenium_tablas import *
from razon_composicion import REFS,FR,CHI,UW,raw,signals
from dos_mapas import map_data
from mpc_proteina import protein_fit
from boston_concordancia import traits
from mpc_local import estimates
from sea_long import meta_l
PAIR={'P46821':'MAP1B','P13521':'SCG2','O15240':'VGF'}
def exact_change(z):
 z=np.asarray(z)
 good=z[z!=0]
 n=len(good);up=(z>0).sum();e=stats.ttest_1samp(z,0);ci=e.confidence_interval()
 return dict(n=len(z),positivos=up,nulos=len(z)-n,p=stats.binomtest(up,n,.5).pvalue,b=z.mean(),sd=z.std(ddof=1),se=z.std(ddof=1)/np.sqrt(len(z)),porc=100.*np.expm1(np.log(2)*z.mean()),li=100.*np.expm1(np.log(2)*ci.low),ls=100.*np.expm1(np.log(2)*ci.high),pt=e.pvalue,pw=stats.wilcoxon(z).pvalue,media=100*(np.mean(np.exp2(z))-1),mediana=100*np.expm1(np.log(2)*np.median(z)),omit_min=(z.sum()-z.max())/(len(z)-1),omit_max=(z.sum()-z.min())/(len(z)-1))
def spatial():
 ann,frames=map_data()
 ix=ann.set_index('ac')
 assert set(PAIR).issubset(ix.index)
 panels={'bruto':[]}
 for k in ['Neuro','Pre','Mito','Astro','Post']:
  r=[s for s in REFS[k] if s in ix.index and s not in PAIR]
  if len(r)>=2:panels[k]=r
 panels['todos_neurona']=[s for s in ix.index if ix.at[s,'celula']=='Neuron' and s not in PAIR]
 rows=[];contr=[];per={}
 for year,labels,mid,diff in frames:
  differences=pd.DataFrame((2*diff).T,columns=ann.ac)
  groups=[('AD_MCI',np.ones(len(labels),bool)),('AD',labels),('MCI',~labels)] if year==2026 else [('LOAD',labels)]
  for dx,h in groups:
   t=differences.loc[h].copy()
   for ref,u in panels.items():
    center=t[u].mean(axis=1) if u else 0
    z=t.sub(center,axis=0)
    z=z.drop(columns=u)
    rank=z.mean().rank(ascending=False,method='min')
    for s,k in PAIR.items():
     focus=ref=='Neuro' and dx in ['AD_MCI','LOAD'] and k=='MAP1B'
     rows.append(dict(anio=year,grupo=dx,gen=k,ac=s,panel=ref,nref=len(u),principal=focus,orden=rank[s],total=len(rank),**exact_change(z[s])))
    if dx in ['AD_MCI','LOAD']:
     per[year,ref]=z
 v=pd.DataFrame(rows)
 v.loc[v.principal,'holm2']=holm(v.loc[v.principal,'p'])
 v['holm']=holm(v.p)
 save(v,'map1b_placa')
 save([dict(panel=c,n=len(w),ac=' '.join(w)) for c,w in panels.items()],'map1b_placa_ref')
 print(report(v[(v.gen=='MAP1B')&v.grupo.isin(['AD_MCI','LOAD'])],'grupo panel nref n positivos porc li ls p pt pw holm2 orden total',6))
def wald():
 x=combined()
 for key,s in [('placa_soma',1),('soma',0)]:
  h=sheet(6,s).set_index('gene')
  z=h.logFC/((h['ci.hi']-h['ci.lo'])/(2*stats.norm.ppf(.975)))
  pw=2*stats.norm.sf(abs(z))
  x[key+'_pW']=pd.Series(pw,index=h.index)
  if s==0:assert np.allclose(pw,h.p_wald,atol=.0002)
  x[key+'_pmax']=x[[key+'_pW',key+'_p']].max(axis=1)
  x[key+'_lo']=h['ci.lo'];x[key+'_hi']=h['ci.hi']
 # Evidence of spatial opposition within a common plaque-tau context. Soma models are conditional.
 x['longitud']=meta_l().length
 v=x.dropna(subset=['placa_soma','soma','placa_neurita']).copy()
 v['opuesto']=v.placa_soma*v.placa_neurita<0
 v['triple']=v.opuesto&(v.soma*v.placa_neurita>0)
 for tag,required in [('doble',['placa_soma_pmax','placa_neurita_p']),('tres',['placa_soma_pmax','placa_neurita_p','soma_pmax'])]:
  valid=v.opuesto if tag=='doble' else v.triple
  v[tag]=np.where(valid,v[required].max(axis=1),1.)
  v[tag+'_holm']=holm(v[tag]);v[tag+'_q']=bh(v[tag])
  v[tag+'_orden']=v[tag].rank(method='min')
 v['pctl_largo']=v.longitud.rank(pct=True)
 v['pctl_senal']=v.L23_media.rank(pct=True)
 v=v.reset_index().sort_values('doble')
 save(v,'map1b_soma')
 print(report(v[v.gen.isin(PAIR.values())],'gen longitud pctl_largo pctl_senal soma placa_soma placa_neurita doble_holm tres_holm',8))
 print((v.tres_holm<.05).sum(),len(v))
def protein():
 rows=[]
 for k in CHI+UW+['BA37-BA6']+FR:
  d,t,src=raw(k);lot=k not in UW
  u,_=signals(t)
  d=d.copy()
  keep=[s for s in REFS['Neuro'] if s not in PAIR and s in t and t[s].notna().all()]
  d['neuro']=t[keep].mean(axis=1);d['mito']=u.c_Mito
  for s,g in PAIR.items():
   if s not in t:continue
   d[g]=t[s]
   d['relativo']=d[g]-d.neuro
   for x in (['tau354','libre'] if k not in FR else ['libre']):
    base=(['libre','APP17solo'] if x=='tau354' else ['APP17solo','tau354']) if k not in FR else ['appAB']
    if not lot:base=base+['edad','mujer']
    for model,w in [('base',[]),('neurona',['neuro']),('sinapsis',['PRE']),('mitocondria',['mito']),('relativo',[])]:
     cc=base+w
     p=protein_fit(d,cc,x,'relativo' if model=='relativo' else g,lot)
     if p:
      focus=k in ['SMTG','BA37','BA37-BA6'] and g=='MAP1B' and x=='tau354' and model=='base'
      rows.append(dict(region=k,exposicion=x,gen=g,ajuste=model,nref=len(keep),principal=focus,**p))
 v=pd.DataFrame(rows);assert v.principal.sum()==3
 v.loc[v.principal,'holm3']=holm(v.loc[v.principal,'p'])
 v['holm']=holm(v.p);v['q']=bh(v.p)
 save(v,'map1b_proteina')
 print(report(v[v.principal],'region exposicion n r p r_rangos cambio holm3'))
def nucleus():
 rows=[]
 for cls in ['L23-IT','L4-IT','L5-IT','L6-IT']:
  for j in ['B','S']:
   d,X,m,c=traits(cls,j)
   for g in list(PAIR.values())+['NRN1','CAMK2A','ITPKA','DRD1']:
    if g not in m:continue
    for x in (['lesion','tau_bio','siembra','braak'] if j=='B' else ['lesion','braak']):
     p=estimates(d.join(X[[g]]),x,g,c)
     if p:rows.append(dict(centro=j,clase=cls,gen=g,lesion=x,mediana=m[g],**p))
 v=pd.DataFrame(rows);v['holm']=holm(v.p);v['q']=bh(v.p)
 save(v,'map1b_nucleo')
 print(report(v.query('gen=="MAP1B" and lesion=="lesion"'),'centro clase n mediana r r_rangos p q'))
if __name__=='__main__':wald();spatial();protein();nucleus()
