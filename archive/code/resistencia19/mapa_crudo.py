from mapa_columnas import *
import re
def run():
 with zipfile.ZipFile(NBB) as f:
  sh=shared(f)
  print('shared',len(sh))
  orig=XDIR/'cadenas.parquet'
  pd.DataFrame({'value':sh}).to_parquet(orig,index=False)
  for j in [1,5,12,14,16,17,19,20,21,22,23,24]:
   df=pd.DataFrame(rows(f,j,sh)).fillna('')
   print(j,df.shape,df.iloc[2].tolist()[:17])
   df.to_parquet(XDIR/f'nbb{j}.parquet',index=False)
   if j in [12,16,17,21,22]:print(df.iloc[1].tolist()[:17])
  r=list(islice(rows(f,13,sh),10))
  columns=list(r[0].keys());r0=[r[0][i] for i in columns];pd.DataFrame({'id':columns,'name':r0}).to_csv(XDIR/'nombres.csv',index=False)
  print('columnas',r0,flush=True)
  print('filas',[(len(y),list(y.values())[:10],list(y.values())[-4:]) for y in r[1:4]])
  with f.open('xl/worksheets/sheet13.xml') as h:
   b=h.read(1000000);t=b.split(b'</row>')[1];print(t[:550],t[-176:],t.count(b'<v>'),t.count(b'<c '));print('v',list(set(re.findall(rb'<v>(.*?)</v>',t)))[:20])
   print('longitudes',pd.Series([x.count(b'<v>') for x in b.split(b'</row>')]).value_counts().to_dict())
if __name__=='__main__':run()
