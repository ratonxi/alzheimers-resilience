from vgf_mirar import *
import re
def sheet(j):
 f=DATA/f'granin{j}.parquet'
 if not f.exists():
  t=book(j,2)
  t.to_parquet(f,index=False)
 return pd.read_parquet(f)
def inspect_raw():
 for j,start in [(13,9),(10,7)]:
  m=sheet(j)
  print(j,m.shape)
  for i in range(start):
   x=m.iloc[i].astype(str)
   print(i,[k[:36] for k in x[x.ne('')].iloc[:1]],int(x.ne('').sum()),x.nunique(),[k[:25] for k in x.value_counts().index[:4]] if x.nunique()<35 else '')
  h=m.iloc[start]
  print([(k,v[:58]) for k,v in h.items() if not re.match(r'(v[0-9]|TMT)',v)][:40])
  print('primeras',[(i,x[:35]) for i,x in m.iloc[start+1].items() if i not in ['A','B','C','D','E','F']][:9])
  print('sst',int(m.A.str.startswith('P61278_').sum()),'vgf',int(m.A.str.startswith('O15240').sum()))
if __name__=='__main__':inspect_raw()
