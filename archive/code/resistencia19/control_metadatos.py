"""Buscar solo coincidencias explícitas con el documento público de correcciones de SEA-AD."""
from pathlib import Path
from collections import Counter
import sys,hashlib,io
from recursos import D,DATA
sys.path.insert(0,str(DATA/"vendor"))
doc='https://cdn.prod.website-files.com/689cfbd308fa7373b604d290/6a45788da3f3b0699e8e4bba_sea-ad_sage_change_log_063026.pdf'
sha='3d6a9fbee1548dad08182cce9199931d5bc8729435b2617f99f89e389062f291'
def extraer(path=None):
 from pypdf import PdfReader
 local=D/"fuentes_aux"/"registro_allen.pdf"
 if path is None and local.exists():path=local
 if path is None:
  from urllib.request import urlopen
  with urlopen(doc,timeout=40) as f:raw=f.read(1024*1024)
 else:raw=Path(path).read_bytes()
 assert hashlib.sha256(raw).hexdigest()==sha
 s=PdfReader(io.BytesIO(raw)).pages[0].extract_text()
 rows=[z for t in s.splitlines() if len(z:=t.split())==8 and z[4] in ['F','M'] and z[5] in ['F','M']]
 assert len(rows)==42 and len(set(t[0] for t in rows))==42
 return rows
def audit(rows):
 from comun import L,P,DATA,files,readcol,h5py,pd,np,save
 import pyarrow.csv as pc
 meta=pd.DataFrame(rows,columns='clave cambio nuevo anterior sexo sexo_previo region region_previa'.split()).set_index('clave')
 corrected=set(meta.index);info=[];coverage=set()
 def compare(name,d):
  d=d.drop_duplicates().reset_index(drop=True)
  totals=[]
  for key in ['sample_name','sample_id','library_prep']:
   if key not in d:continue
   z=d[d[key].astype(str).isin(corrected)].copy()
   if z.empty:continue
   z['clave']=z[key].astype(str)
   totals.append(z)
  if not totals:
   info.append([name,'Todas',len(d),0,0,0,0,0])
   return
  u=pd.concat(totals,ignore_index=True).drop_duplicates()
  assert u.groupby('clave')['Donor ID'].nunique().max()==1
  u=u.drop_duplicates('clave').set_index('clave')
  v=meta.loc[u.index]
  sex=u['Sex'].astype(str).str.upper().str[0]
  assert sex.isin(['F','M']).all(),name
  for area,part in u.groupby('Brain Region',observed=True):
   if len(part)==0:continue
   m=v.loc[part.index]
   ok_person=(part['Donor ID'].astype(str)==m.nuevo)
   ok_location=part['Brain Region'].astype(str)==m.region
   ok_sex=sex.loc[part.index]==m.sexo
   old=(part['Donor ID'].astype(str)==m.anterior)&(part['Brain Region'].astype(str)==m.region_previa)&(sex.loc[part.index]==m.sexo_previo)
   info.append([name,area,len(d),len(part),ok_person.sum(),ok_sex.sum(),ok_location.sum(),old.sum()])
   coverage.update(part.index)
 tab=L[['sample_name','library_prep','Donor ID','Brain Region','id']].drop_duplicates()
 tab['Sex']=tab.id.map(P.mujer).map({0:'M',1:'F'})
 compare('Indice_10_regiones',tab)
 keys=['sample_name','sample_id','library_prep','Donor ID','Brain Region','Sex']
 for label,filename in [('csv_ARN_MTG',files['rna_csv']),('csv_ATAC_MTG',files['atac_csv'])]:
  f=pc.open_csv(DATA/filename,read_options=pc.ReadOptions(block_size=8*2**20),convert_options=pc.ConvertOptions(include_columns=keys))
  df=pd.concat([b.to_pandas().drop_duplicates() for b in f],ignore_index=True).drop_duplicates()
  compare(label,df)
 for filename in sorted(DATA.glob('SEAAD_*.h5ad')):
  if 'MERFISH' in filename.name:continue
  with h5py.File(filename) as f:
   obs=f['obs']
   d=pd.DataFrame({k:readcol(obs,k) for k in keys if k in obs}).drop_duplicates()
   compare(filename.name.split('.')[0],d)
 n=len(coverage)
 info.append(['Total_claves_distintas','Todas',42,n,0,0,0,0])
 result=pd.DataFrame(info,columns='fuente area combinaciones_origen referencias_encontradas donante_corregido sexo_corregido area_corregida version_anterior'.split())
 result.loc[result.fuente.eq('Total_claves_distintas'),['donante_corregido','sexo_corregido','area_corregida','version_anterior']]=np.nan
 save(result,'metadatos_comprobados')
 print(result.to_string(index=False),flush=True)
if __name__=='__main__':
 audit(extraer(sys.argv[1] if len(sys.argv)>1 else None))
