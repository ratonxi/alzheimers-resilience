from sea_datos import *
import openpyxl
from perfil_sst import HIGH
from collections import Counter
@lru_cache(None)
def book():
 url='https://static-content.springer.com/esm/art%3A10.1038%2Fs41593-024-01774-5/MediaObjects/41593_2024_1774_MOESM3_ESM.xlsx'
 return CalamineWorkbook.from_path(str(public(url.split('/')[-1],url)))
def gd(i):
 v=book().get_sheet_by_name('ST'+str(i)).to_python()
 return pd.DataFrame(v[1:],columns=v[0])
def st4():
 src=book().get_sheet_by_name('ST4').to_python()[0][0].split()[-1]
 path=public('SEA2024_ST4.xlsx',src)
 b=openpyxl.load_workbook(path,read_only=True,data_only=True)
 tables=[]
 for nm in ['MTG_RNAseq Neu CPS','MTG_ATACseq Neu CPS','MTG_RNAseq_No_SA_Donors Neu CPS']:
  it=b[nm].iter_rows(values_only=True)
  z=pd.DataFrame(list(it)[1:],columns=['num','factor','ref','tipo','b','sd','proba'])
  print(nm,z.factor.value_counts().to_dict(),flush=True)
  f=z[z.factor.str.contains('CPS|pseudo|progression',case=False,na=False)].copy()
  t=f.groupby(['factor','tipo']).agg(n=('ref','nunique'),inclusion=('proba','mean'),b=('b','mean')).reset_index()
  t['fuente']=nm
  t['publicado']=t.inclusion.gt(.8)&t.b.lt(0)
  t['panel']=t.tipo.isin(HIGH)
  tables.append(t)
  print(t.loc[t.tipo.str.startswith('Sst_')&t.publicado,'tipo'].tolist(),flush=True)
 if any(len(t) for t in tables):save(pd.concat(tables),'gabitto_st4')
 return tables
if __name__=='__main__':st4()
