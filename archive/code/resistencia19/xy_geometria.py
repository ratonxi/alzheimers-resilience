from comun import *
from tejido import layers,Polygon,sh
import json
from scipy.stats import qmc
from anatomia import NEUR,INH
def coordinates():
 t=pd.read_parquet(DATA/'merfish.parquet',columns=['id','Section','layer','x','y','Subclass','good'])
 t['anot']=t.layer.isin(layers)
 key=['Section','x','y']
 dup=t.duplicated(key,keep=False)
 assert (dup.sum()==469474) and not t.loc[dup,'good'].any()
 same=t.loc[dup].groupby(key,observed=True).anot.agg(['sum','size'])
 assert same['sum'].max()==1 and same['sum'].sum()==38012 and same['size'].eq(2).all()
 lab=t.Subclass.astype(str)
 other=lab.copy()
 ii=t.index[dup].to_numpy()
 idx=pd.MultiIndex.from_frame(t.loc[ii,key])
 p1,p2=(ii[~idx.duplicated(keep=k)] for k in ['first','last'])
 p2=pd.Series(p2,index=pd.MultiIndex.from_frame(t.loc[p2,key])).reindex(pd.MultiIndex.from_frame(t.loc[p1,key])).to_numpy()
 assert np.array_equal(t.loc[p1,key].values,t.loc[p2,key].values)
 other.iloc[p1]=lab.iloc[p2].to_numpy();other.iloc[p2]=lab.iloc[p1].to_numpy()
 assert int((lab.iloc[p1].to_numpy()==lab.iloc[p2].to_numpy()).sum())==210375
 t['otra']=other
 q=t.loc[~t.duplicated(key)|t.anot].copy()
 q=q.sort_values('anot',ascending=False,kind='stable').drop_duplicates(key)
 assert len(q)==len(t)-len(same) and q.anot.sum()==t.anot.sum()==341595
 assert q.anot.sum()==q.layer.isin(layers).sum()
 q['doble']=dup.loc[q.index];q['actual']=q.Subclass.astype(str)
 q['estrato']=q.layer.astype(str).map({k:i for i,k in enumerate(layers)}).fillna(-1).astype(int)
 return q.reset_index(drop=True)
def shapes():
 with h5py.File(DATA/files['MER']) as f:
  pol={k:json.loads(t[()])['geometries'] for k,t in f['uns/layer_polygons'].items()}
  sel={k:json.loads(t[()])['geometries'][0]['coordinates'] for k,t in f['uns/selection_polygons'].items()}
 def region(k):
  whole=sh.make_valid(Polygon(sel[k]))
  v=[sh.make_valid(Polygon(p['coordinates'])).intersection(whole) for p in pol[k]]
  z=[r.difference(sh.union_all(v[j+1:])) if j<4 else r for j,r in enumerate(v)]
  assert np.isclose(sum(g.area for g in z),sh.union_all(v).area)
  for g in z:sh.prepare(g)
  return z
 return {k:region(k) for k,l in pol.items() if len(l)==5 and all(o['type']=='Polygon' for o in l)}
def scan(t):
 g=shapes()
 rows=[]
 for sec,w in t.groupby('Section',observed=True):
  assert w.id.nunique()==1
  dn=P.at[w.id.iat[0],'Donor ID']
  known=w.estrato.to_numpy()
  a=w.x.to_numpy();b=w.y.to_numpy()
  for k,ops in g.items():
   if not k.startswith(dn+'.'):continue
   calls=np.full(len(known),-1)
   for j,part in enumerate(ops):calls[sh.contains_xy(part,a,b)]=j
   correct=np.sum((known==calls)&(known>=0))
   rows.append([sec,k,len(w),int(w.anot.sum()),int((calls>=0).sum()),int(correct),int((known!=calls).sum())])
 df=pd.DataFrame(rows,columns='Section key total obs est aciertos error'.split())
 exact=df[df.error==0]
 u=exact[~exact.Section.duplicated(keep=False)&~exact.key.duplicated(keep=False)].set_index('Section')
 prior=read(OTH/'secciones_comprobadas.tsv').set_index('Section')
 assert len(prior)==48 and set(prior.index)<=set(u.index)
 assert all(u.loc[prior.index,'key']==prior.poligono)
 t['exacta']=t.Section.isin(u.index)
 t['antigua']=t.Section.isin(prior.index)
 assert (t.good==(t.anot&t.antigua)).all()
 print('Exactas',len(u),'antes',len(prior),'personas',t[t.exacta].id.nunique(),'células',u.obs.sum(),flush=True)
 out=[];qc=[]
 ref=read(R/'areas_exactas.tsv').set_index(['Section','layer'])
 for sec,item in u.iterrows():
  parts=g[item.key]
  geom=sh.union_all(parts)
  if sec not in prior.index:
   sh.prepare(geom)
   x0,y0,x1,y1=geom.bounds
   def estimate(num):
    seq=qmc.Sobol(2,seed=num,scramble=True).random_base2(19)
    return (x1-x0)*(y1-y0)*sh.contains_xy(geom,x0+seq[:,0]*(x1-x0),y0+seq[:,1]*(y1-y0)).mean()
   rel=max(abs(estimate(j)/geom.area-1) for j in [17,419])
   assert rel<.01
   qc.append(rel)
  for nm,part in zip(layers,parts):
   if sec in prior.index:assert np.isclose(part.area,ref.at[(sec,nm),'area'])
   assert part.area>0
   out.append([sec,nm,part.area])
 print('error max nuevo',max(qc,default=0),flush=True)
 ar=pd.DataFrame(out,columns=['Section','layer','area'])
 ar['id']=ar.Section.map(t.groupby('Section',observed=True).id.first())
 assert not ar.id.isna().any()
 tab=[]
 for section,x in [('original',t[t.antigua]),('nuevas',t[t.exacta&~t.antigua]),('sin_mascara',t[~t.exacta]),('total',t)]:
  y=x[x.anot];w=y[y.doble]
  tab.append([section,x.id.nunique(),x.Section.nunique(),len(x),len(y),int(x.doble.sum()),len(w),int(w.actual.eq(w.otra).sum()),int(y.actual.eq('Sst').sum()),int(y.otra.eq('Sst').sum()),int(y.actual.eq('Lamp5').sum()),int(y.otra.eq('Lamp5').sum()),max(qc,default=0) if section=='nuevas' else np.nan])
 res=pd.DataFrame(tab,columns='estado personas cortes posiciones con_capa pares pares_capa acuerdo_capa Sst_a Sst_b Lamp5_a Lamp5_b error_area'.split())
 save(res,'xy_cobertura');print(res.round(5).to_string(index=False),flush=True)
 return t[t.anot].copy(),ar
def totals_xy(ann,ar):
 keys=['id','layer']
 for subset in ['antigua','exacta','anot']:
  u=ann[ann[subset]]
  for col in ['actual','otra']:
   if col=='otra' and subset=='antigua':continue
   z=u.groupby(keys+[col],observed=True).size().unstack(fill_value=0)
   z['I']=z[INH].sum(axis=1);z['N']=z[NEUR].sum(axis=1)
   g=z.groupby(level=0).sum()
   if subset=='anot':
    yield subset,col,g,None
   else:
    s=ar[ar.Section.isin(u.Section.unique())]
    a=s.groupby(keys,observed=True).area.sum()
    w=a.groupby(level=1).sum()/a.sum()
    d=z.div(a,axis=0)*1e6
    m=d.mul(w,axis=0,level=1).groupby(level=0).sum()
    assert len(m)==u.id.nunique() and m.Sst.min()>0 and m.Lamp5.min()>0
    yield subset,col,g,m
if __name__=='__main__':
 t=coordinates();u,ar=scan(t)
 u[['id','Section','layer','actual','otra','antigua','exacta','anot']].to_parquet(DATA/'xy_asignacion.parquet',index=False)
 ar.to_parquet(DATA/'xy_superficie.parquet',index=False)
 for k,c,g,m in totals_xy(u,ar):print(k,c,len(g),int(g.Sst.sum()),int(g.Lamp5.sum()),flush=True)
