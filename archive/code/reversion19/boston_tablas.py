"""Tabla de patología y composición del artículo doi:10.1016/j.celrep.2025.115758.
Mantiene los identificadores públicos solo en cachés locales.
"""
from boston_datos import BOSTON
from base import *
from python_calamine import CalamineWorkbook
from functools import lru_cache
import h5py
H=BOSTON/'manuscript.h5ad'
OBS='Sample DonorID Region celltype seattle_predicted.id seattle_prediction.score.max total_counts n_genes_by_counts pct_counts_mt dbl.dens contamination exonic_ratio'.split()
INH=['LAMP5','LAMP5 LHX6','PAX6','VIP','PVALB','Chandelier','SST','SNCG']
T0='L2/3 IT'
def clinical():
 w=CalamineWorkbook.from_path(str(C/'1322211_Table_S1.xlsx'))
 a,b=[w.get_sheet_by_index(k).to_python() for k in range(2)]
 dx=pd.DataFrame(a[1:],columns=a[0]).set_index('Donor ID')
 fx=pd.DataFrame(b[1:],columns=b[0]).rename(columns={'Donor_ID':'DonorID','Brain_Region':'Region'})
 assert len(dx)==30 and len(fx)==125 and dx.index.is_unique and set(dx.index)==set(fx.DonorID)
 assert all(float(v).is_integer() for v in dx.index)
 dx.index=dx.index.astype(int).astype(str);fx['DonorID']=fx.DonorID.astype(int).astype(str)
 d=fx.join(dx,on='DonorID',validate='m:1').set_index(['DonorID','Region'])
 assert d.index.is_unique
 g=pd.DataFrame(index=d.index)
 g['edad']=d.Age.replace({'90+':90}).astype(float)
 g['mujer']=d.Sex.map({'F':1,'M':0})
 g['braak']=d.Braak.map({0.:0,'I':1,'II':2,'III':3,'IV':4,'V':5,'VI':6})
 assert not g.isna().any().any()
 for field,k in [('PMI','pmi'),('RIN','rin'),('Total_Tau_ng_mg','totalTau'),('pT231_Total_Tau_A.U.','ratio'),('Hek_Seeding_IFN','siembra0'),('AT180_Percent_Positive_Tissue_Area_mm2','crudo'),('3D6_Percent_Positive_Tissue_Area_mm2','amil0'),('Neuronal_Cell_Number','ncel'),('Median_UMI_Counts_per_Nucleus','umimed'),('Fraction_Reads_in_Nuclei_pct','reads_in')]:
  g[k]=pd.to_numeric(d[field],errors='coerce')
 g['AT180']=np.log1p(100*g.crudo)
 g['placas']=np.log1p(100*g.amil0)
 for k,x in [('tau_bio','ratio'),('siembra','siembra0'),('lnTau','totalTau'),('nlog','ncel')]:
  g[k]=np.log(g[x].where(g[x]>0))
 assert len(g.xs('ITG',level=1)[['AT180','placas']].dropna())==24
 return g.sort_index()
def hcol(g,k):
 p=g[k]
 if isinstance(p,h5py.Group):
  cat=p['categories']
  vals=cat.asstr()[:] if cat.dtype.kind in 'SUO' else cat[:]
  return pd.Categorical.from_codes(p['codes'][:],categories=vals)
 else:return p.asstr()[:] if p.dtype.kind in 'SUO' else p[:]
def obs(f,cols=OBS):
 o=f['obs']
 t=pd.DataFrame({k:hcol(o,k) for k in cols if k in o})
 for v in ['Sample','DonorID','Region','celltype','seattle_predicted.id']:
  if v in t:t[v]=t[v].astype('category')
 t['Region']=t['Region'].cat.rename_categories({'BA20':'ITG','BA46':'PFC'})
 names={'Lamp5':'LAMP5','Lamp5 Lhx6':'LAMP5 LHX6','Vip':'VIP','Pvalb':'PVALB','Sst':'SST','Sncg':'SNCG','Pax6':'PAX6'}
 for k in ['celltype','seattle_predicted.id']:
  if k in t:t[k]=t[k].cat.rename_categories(names)
 return t
def info():
 with h5py.File(H,'r') as f:
  print(list(f),list(f['obs']),list(f['var']),flush=True)
  for k in ['X','raw/X','layers/counts']:
   if k in f:
    s=f[k];print(k,dict(s.attrs))
    if isinstance(s,h5py.Group):
     for n,v in s.items():print(n,v.shape,v.dtype,v.chunks,v.compression)
  t=obs(f)
  print(t.shape,t.nunique().to_dict(),t.isna().sum().to_dict())
  for k in ['celltype','Region','seattle_predicted.id']:
   if k in t:print(t[k].value_counts().to_dict())
def check_meta(t):
 c=clinical()
 assert not t[['DonorID','Region','Sample','celltype']].isna().any().any()
 mapping=t[['DonorID','Region','Sample']].drop_duplicates()
 print('muestras, donantes, d-r, d-r en tabla',mapping.Sample.nunique(),mapping.DonorID.nunique(),len(mapping),len(c))
 assert mapping.Sample.is_unique and not mapping.duplicated(['DonorID','Region']).any()
 for k in ['DonorID','Region']:mapping[k]=mapping[k].astype('str')
 assert len(c.index.symmetric_difference(mapping.set_index(['DonorID','Region']).index))==0
 assert set(INH).issubset(set(t.celltype)) and T0 in set(t.celltype)
 assert t.shape[0]==1111850 and t.celltype.nunique()==20
 print('inhibidoras por etiqueta vs. texto',t.celltype.isin(INH).sum(),449016)
 assert t.celltype.isin(INH).sum()==411320
def overview():
 b=clinical().reset_index()
 rows=[]
 for k,v in b.groupby('Region'):
  for x in ['edad','mujer','braak','rin','pmi','crudo','amil0','ratio','siembra0','ncel','totalTau','AT180','placas','tau_bio','siembra']:
   q=v[x].dropna()
   rows.append(dict(region=k,variable=x,n=len(v),medidos=len(q),ceros=q.eq(0.).sum(),media=q.mean(),sd=q.std(),q25=q.quantile(.25),mediana=q.median(),q75=q.quantile(.75)))
 save(rows,'boston_muestra')
 print(report(pd.DataFrame(rows).query('region=="ITG"'),'variable medidos ceros q25 mediana q75'))
def calibration():
 with h5py.File(H,'r') as f:t=obs(f)
 check_meta(t)
 n=t.groupby(['DonorID','Region','celltype'],observed=True).size().unstack('celltype',fill_value=0)
 n.index=pd.MultiIndex.from_tuples(n.index.tolist(),names=['DonorID','Region'])
 assert n.values.sum()==len(t)
 n.columns=n.columns.astype('str')
 n.to_parquet(BOSTON/'n.parquet')
 rows=[]
 for k,g in n.groupby(level=1):
  for typ in g:
   h=g[typ]
   rows.append(dict(region=k,clase=typ,donantes=len(g),ntotal=h.sum(),presentes=h.gt(0.).sum(),n50=h.ge(50).sum(),n100=h.ge(100).sum(),p25=h.quantile(.25),p50=h.median(),p75=h.quantile(.75)))
 save(rows,'boston_clases')
 d=clinical()
 d['todas']=n[T0]/n.sum(axis=1)
 d['excitadoras']=n[T0]/n.drop(columns=INH).sum(axis=1)
 out=[]
 for k,v in d.groupby(level=1):
  for y in ['todas','excitadoras']:
   for x in ['ratio','tau_bio','crudo','AT180','amil0','placas','siembra','braak']:
    for cc in [[],['edad','mujer'],['edad','mujer','placas']]:
     if x in ['placas','amil0'] and 'placas'in cc:continue
     u=v[[x,y]+cc].dropna()
     if len(u)<12 or u[x].std()<1.e-10:continue
     result=regress(u,x,y,cc)
     out.append(dict(region=k,subtipo=T0,sobre=y,lesion=x,ajuste=','.join(cc) or 'sin',rho=stats.spearmanr(u[x],u[y]).statistic,**result))
 save(out,'boston_control')
 itg=pd.DataFrame(out).query('region=="ITG" and sobre=="todas"')
 print(report(itg,'lesion ajuste n rho r p p_ols'))
if __name__=='__main__':overview();info();calibration()
