from espacio import *
from base import read,save,totals,P,S,mtg,odds,boot_rho
from scipy.stats import qmc
import json
R=Parcial(s)
with h5py.File(R,'r') as f:
 obs=f['obs']
 fields=['Donor ID','Class','Subclass','Layer annotation','Section','Specimen Barcode']
 X=pd.DataFrame({k:readcol(obs,k) for k in fields})
 xy=f['obsm/X_spatial_raw'][:]
 assert np.isfinite(xy).all()
 genes=f['var/_index'].asstr()[:].tolist()
 Path('res/panel_espacial.txt').write_text('\n'.join(genes),encoding='utf8')
 g=f['uns/layer_polygons']
 pol={k:json.loads(g[k][()])['geometries'] for k in g.keys()}
 sel={k:json.loads(f['uns/selection_polygons'][k][()])['geometries'][0]['coordinates'] for k in g.keys()}
R.audit()
print('geometrías',len(pol),set(tuple(p['type'] for p in raw) for raw in pol.values()),flush=True)
def inside(pt,path):
 x=pt[:,0];y=pt[:,1]
 z=np.zeros(len(x),bool)
 ar=0.
 for j in range(len(path)):
  x0,y0=path[j-1];x1,y1=path[j]
  ar+=x0*y1-x1*y0
  if y1==y0:continue
  idx=np.flatnonzero((y1>y)!=(y0>y))
  z[idx]^=(x[idx]<(x1-x0)*(y[idx]-y0)/(y1-y0)+x0)
 return z,abs(ar)*.5
layers=['L1','L2/3','L4','L5','L6']
lab=X['Layer annotation'].astype(str).map({v:i for i,v in enumerate(layers)}).fillna(-1).to_numpy(int)
assert X.groupby('Section',observed=True)['Donor ID'].nunique().max()==1
sub=X.Subclass.to_numpy()
nr=X.Class.str.startswith('Neuronal:').to_numpy()
res=[]
for sec,ix in X.groupby('Section',observed=True).indices.items():
 dn=X['Donor ID'].iloc[ix[0]]
 keys=[k for k in pol if k.startswith(dn+'.')]
 tt=xy[ix][:,[1,0]]*np.array([-1.,1.]);gt=lab[ix]
 if not (gt>=0).any():continue
 for key in keys:
  raw=pol[key]
  m=np.full(len(ix),-1)
  area=[];ov=0
  for j,pp in enumerate(raw):
   if pp['type']!='Polygon':continue
   hit,ar=inside(tt,pp['coordinates'])
   ov+=((m>=0)&hit).sum()
   m[hit]=j
   area.append(ar)
  sampled,ap=inside(tt,sel[key])
  m[~sampled]=-1
  correct=((m>=0)&(m==gt)).sum()
  distinct=(m>=0).sum()+(gt>=0).sum()
  score=2*correct/distinct if distinct else 0
  res.append([dn,sec,key,len(raw),len(area),len(ix),(gt>=0).sum(),(m>=0).sum(),ov,correct,score,sum(area),*(area+[np.nan]*5)[:5],((gt>=0)&(sub[ix]=='Sst')).sum(),((gt>=0)&nr[ix]).sum()])
res=pd.DataFrame(res,columns=['Donor ID','Section','poligono','ngeo','npol','n','anotadas','dentro','solapadas','aciertos','f1','area',*layers,'Sst','neuronal'])
best=res.sort_values('f1',ascending=False).drop_duplicates('Section')
print(best[['npol','anotadas','dentro','solapadas','f1','area']].describe(),flush=True)
print('f1 umbrales',[(v,(best.f1>v).sum(),best[best.f1>v]['Donor ID'].nunique()) for v in [.5,.8,.9,.95,.98,.99,.995,.999]],'duplicados',best.poligono.duplicated().sum())
save(best,'geometria')
valid=res[(res.f1==1)&(res.npol==5)]
valid=valid[~valid.Section.duplicated(keep=False)&~valid.poligono.duplicated(keep=False)].copy()
assert len(valid)>0
def measure(key,seq):
 pts=np.asarray(sel[key]);lo=pts.min(axis=0);width=np.ptp(pts,axis=0)
 grid=seq*width+lo
 mask,_=inside(grid,sel[key]);points=grid[mask]
 hit=np.zeros(len(points),bool)
 for shape in pol[key]:
  hit|=inside(points,shape['coordinates'])[0]
 return hit.sum()*width.prod()/len(grid)
for m in [17,19,21]:
 for j in [0,1]:
  seq=qmc.Sobol(d=2,scramble=True,seed=220+j).random_base2(m=m)
  valid['area'+str(j)]=[measure(k,seq) for k in valid.poligono]
 dev=abs(valid.area0/valid.area1-1).max()
 if dev<.01:break
assert dev<.01
valid['area_util']=(valid.area0+valid.area1)*.5
valid['potencia_dos']=m
save(valid,'secciones_comprobadas')
t=valid.groupby('Donor ID')[['area_util','Sst','neuronal']].sum()
t=t.join(P.reset_index().set_index('Donor ID')[['id']]).set_index('id')
print('comprobacion áreas',len(valid),len(t),len(t.index.intersection(S)),m,dev,valid.anotadas.sum())
sc=valid.groupby('Donor ID').size()
print('cortes por persona',sc.value_counts().to_dict())
cells=read('res/cortes_capa.tsv')
cells=cells[cells.Section.isin(valid.Section)&cells['Layer annotation'].isin(layers)]
assert cells.n.sum()==valid.anotadas.sum()
c=totals(cells.merge(P.reset_index()[['id','Donor ID']],on='Donor ID')).loc[t.index]
assert t.neuronal.eq(c.N).all() and t.Sst.eq(c.Sst).all()
dep=[]
from scipy.stats import spearmanr
for typ in ['Sst','Pvalb','Vip']:
 for group,index in [('todos',t.index),('elegibles',t.index.intersection(S))]:
  for what,v in [('tipo_por_area',c[typ]/t.area_util),('resto_por_area',(c.N-c[typ])/t.area_util),('neuronas_por_area',c.N/t.area_util),('tipo_entre_neuronas',odds(c,typ))]:
   a=odds(mtg,typ).loc[index];b=v.loc[index];rs=boot_rho(a,b)
   leave=[spearmanr(a.drop(r),b.drop(r)).statistic for r in index]
   dep.append([typ,group,what,len(index),*rs,min(leave),max(leave)])
o=pd.DataFrame(dep,columns=['tipo','grupo','medida','n','rho','inf','sup','min_sin_uno','max_sin_uno'])
save(o,'denominador')
print(o[o.tipo=='Sst'].round(3).to_string(index=False))
