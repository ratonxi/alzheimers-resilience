"""Control del reparto de 1.111.850 núcleos del depósito de Lin y col.
No presupone qué agrupación se usó en análisis no disponibles."""
from boston_analizar import *
from itertools import combinations
from math import comb
ADDS=['ITG/PFC L4 RMST','V2/1 L4 LINC02055']
EXC_REFERENCE=['L2/3 IT','L4 IT','L5 IT','L6 IT','L5/6 NP','L6 IT Car3','L6 CT','L6b','L5 ET']
def verificar():
 with h5py.File(H,'r') as f:t=obs(f)
 check_meta(t)
 n=pd.read_parquet(BOSTON/'n.parquet')
 v=n.sum(axis=0).to_dict()
 assert t.celltype.value_counts().to_dict()==v
 inh=t.celltype.isin(INH).sum();ex=len(t)-inh
 assert 449016-inh==ex-662834==sum(v[i] for i in ADDS)==37696
 rows=[];dist={0:(1,0)}
 # two independent paths, enumeration by subset size and dynamic counts
 sums={(0,0):1}
 for element in v.values():
  tmp=sums.copy()
  for (p,a),m in sums.items():tmp[p+1,a+element]=tmp.get((p+1,a+element),0)+m
  sums=tmp
 for k in range(21):
  matches=[z for z in combinations(v,k) if sum(v[i] for i in z)==449016]
  assert sums.get((k,449016),0)==len(matches)
  if k==10:assert len(matches)==1 and set(matches[0])==set(INH+ADDS)
  rows.append(dict(tamano=k,combinaciones=comb(20,k),coincidencias=len(matches),subconjuntos=' | '.join(', '.join(h) for h in matches)))
 save(rows,'boston_inhibidoras')
 print('coincidencias',sum(a['coincidencias'] for a in rows))
 print([a['subconjuntos'] for a in rows if a['coincidencias']])
 rows=[];regions=[]
 for reg in ['ITG','PFC','EC','V1','V2','todas']:
  u=n if reg=='todas' else n.xs(reg,level=1)
  s=u.sum(axis=1);i=u[INH].sum(axis=1);ad=u[ADDS].sum(axis=1)
  regions.append(dict(area=reg,n=len(s),total=s.sum(),i8=i.sum(),i10=i.sum()+ad.sum(),fraccion8=i.sum()/s.sum(),fraccion10=(i.sum()+ad.sum())/s.sum(),cambio_pp=100.*ad.sum()/s.sum(),n_adicional=ad.sum(),cambio_mediano_pp=100.*(ad/s).median(),cambio_p90_pp=100.*(ad/s).quantile(.90)))
  if reg=='todas':continue
  p=clinical().xs(reg,level=1)
  p['i8']=i/s;p['i10']=(i+ad)/s;p['diferencia']=ad/s
  p['L23_e8']=u[T0]/(s-i);p['L23_e10']=u[T0]/(s-i-ad)
  for x in ['AT180','tau_bio','siembra','braak','placas']:
   if p[x].count()<10:continue
   for y in ['i8','i10','diferencia','L23_e8','L23_e10']:
    for cc in [[],['edad','mujer'],['edad','mujer','rin']]:
     if p[y].std()<1.e-10:continue
     v0=estimates(p,x,y,cc)
     if v0:rows.append(dict(region=reg,lesion=x,medida=y,ajuste=','.join(cc) or 'sin',**v0))
 save(rows,'boston_consecuencias');save(regions,'boston_fraccion')
 print(report(pd.DataFrame(regions),'area total i8 i10 n_adicional fraccion8 fraccion10 cambio_pp'))
 rows=[]
 for cell,y in t.groupby('celltype',observed=True):
  j=y['seattle_predicted.id']
  rows.append(dict(clase=cell,n=len(y),inhibidora=cell in INH,extra=cell in ADDS,excit_ref=j.isin(EXC_REFERENCE).mean(),inhib_ref=j.isin(INH+['Sst Chodl']).mean(),etiqueta_ref=j.value_counts().idxmax(),acuerdo_max=j.value_counts(normalize=True).max(),confianza=y['seattle_prediction.score.max'].median()))
 save(rows,'boston_referencia')
 print(report(pd.DataFrame(rows).query('extra or clase=="LAMP5"')))
def markers_check():
 q,x,g,dx=parts()
 # two independent marker pairs. UMI denominator is the full library, not just selected markers.
 mg='GAD1 GAD2 SLC32A1 SLC17A7 CAMK2A SLC17A6 SLC17A8 SATB2'.split()
 assert set(mg).issubset(g)
 r=pd.DataFrame(x[:,g.get_indexer(mg)],index=q.index,columns=mg)
 z=np.log2(r.div(q.suma_X,axis=0)*1.e6+.5)
 rows=[]
 for cell,v in z.groupby(level=2):
  u=v.loc[q.loc[v.index,'n'].ge(50)]
  diff=u[['SLC17A7','CAMK2A']].mean(axis=1)-u[['GAD1','GAD2']].mean(axis=1)
  rows.append(dict(clase=cell,etiqueta='I' if cell in INH else 'E',n=len(u),personas=u.index.get_level_values(0).nunique(),positivos=(diff>0).sum(),p25=diff.quantile(.25),mediana=diff.median(),p75=diff.quantile(.75),**u.median().to_dict()))
 save(rows,'boston_marcadores')
 print(report(pd.DataFrame(rows),'clase etiqueta n personas positivos mediana'))
if __name__=='__main__':verificar();markers_check()
