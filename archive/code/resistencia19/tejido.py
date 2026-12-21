from comun import *
from programas import *
import json,shapely as sh
from shapely.geometry import Polygon
layers=['L1','L2/3','L4','L5','L6']
def readslide():
 with h5py.File(DATA/files['MER']) as f:
  obs=f['obs']
  ff=['Donor ID','Class','Subclass','Supertype','Layer annotation','Section','Number of spots','Supertype confidence','Normalized depth from pia','Merscope']
  X=pd.DataFrame({k:readcol(obs,k) for k in ff}).rename(columns={'Layer annotation':'layer','Number of spots':'spots','Supertype confidence':'conf','Normalized depth from pia':'depth'})
  X['id']=X['Donor ID'].map(P.reset_index().set_index('Donor ID')['id']).astype(str)
  xy=f['obsm/X_spatial_raw'][:]
  X['x']=-xy[:,1];X['y']=xy[:,0]
  assert np.isfinite(xy).all()
  genes=f['var/_index'].asstr()[:].tolist()
  g=f['uns/layer_polygons']
  pol={k:json.loads(g[k][()])['geometries'] for k in g.keys()}
  sel={k:json.loads(f['uns/selection_polygons'][k][()])['geometries'][0]['coordinates'] for k in g.keys()}
  print('etiquetas',X.groupby('Subclass',observed=True).size().to_dict(),X.conf.describe())
  print('campos',X[['spots','depth','x','y']].describe().round(3))
  print('supertipos',X.loc[X.Subclass=='Sst','Supertype'].value_counts().head(18).to_dict())
  print('cortes',X.Section.nunique(),X.id.nunique(),X.Merscope.value_counts().to_dict())
  valid=read(OTH/'secciones_comprobadas.tsv')
  coords=X[['x','y']].to_numpy()
  mask=[];geoms=[];named=X.layer.astype(str).map({v:j for j,v in enumerate(layers)}).fillna(-1).to_numpy(int)
  idx=X.groupby('Section',observed=True).indices
  X['good']=False;X['edge']=np.nan
  for _,row in valid.iterrows():
   key=row.poligono
   ii=idx[row.Section]
   points=coords[ii]
   whole=sh.make_valid(Polygon(sel[key]))
   parts=[sh.make_valid(Polygon(u['coordinates'])).intersection(whole) for u in pol[key]]
   geom=sh.union_all(parts)
   labels=np.full(len(ii),-1)
   for j,part in enumerate(parts):
    sh.prepare(part)
    labels[sh.contains_xy(part,*points.T)]=j
   miss=(labels!=named[ii]).sum()
   assert miss==0,(row.Section,miss)
   yy=ii[labels>=0];X.loc[yy,'good']=True
   # Borde de la unión. El tejido restante tiene área medible aunque los polígonos de las capas se solapen.
   X.loc[yy,'edge']=sh.distance(sh.points(coords[yy]),geom.boundary)
   for j,part in enumerate(parts):
    if j<4:part=part.difference(sh.union_all(parts[j+1:]))
    mask.append((row.Section,X.id.iat[ii[0]],layers[j],part.area,(labels==j).sum(),geom.area,row.area_util))
   geoms.append((row.Section,sh.to_wkb(geom,hex=True)))
  z=pd.DataFrame(mask,columns=['Section','id','layer','area','cells','total','sobol'])
  assert X.good.sum()==valid.anotadas.sum()==z.cells.sum() and (abs(z.total/z.sobol-1)<.01).all()
  assert np.allclose(z.groupby('Section').area.sum(),z.groupby('Section').total.first())
  print('error área max',np.max(abs(z.total/z.sobol-1)),z.groupby('layer').area.min().to_dict())
  print('n',X.good.sum(),'conf',X.loc[X.good].conf.describe().to_dict(),'por capa',z.groupby('layer').cells.sum().to_dict())
  save(z,'areas_exactas')
  X.to_parquet(DATA/'merfish.parquet',index=False)
  print('OK')
if __name__=='__main__':readslide()
