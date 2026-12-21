from mapa_columnas import *
def rb(j):
 f=PDIR/f'castanho_{j}.parquet'
 if not f.exists():
  with zipfile.ZipFile(RB) as book:
   a=pd.DataFrame(rows(book,j,shared(book))).fillna('')
   a.to_parquet(f,index=False)
 return pd.read_parquet(f)
PDIR=XDIR
if __name__=='__main__':
 for j in [1,12,15,18,19,20,21,2]:
  f=rb(j)
  print(j,f.shape,flush=True)
  if j==1:print(f.iloc[14:].to_string(index=False))
  if j in [12,19]:print(f.to_string(index=False))
  if j in [18,20,21]:
   print(f.iloc[:6].to_string(index=False))
   print(f.loc[f.A.str.contains('SST')|f.B.str.contains('SST')].head(6).to_string(index=False))
