from pathlib import Path
import pandas as pd,numpy as np,sys
w=Path(__file__).resolve().parent
raw=Path(sys.argv[1]) if len(sys.argv)>1 else w
def getmem():
 d=pd.read_excel(raw/'donors.xlsx').set_index('Donor ID').sort_index()
 m=pd.read_excel(raw/'cog.xlsx')
 z=pd.read_csv(w/'entrada/seattle.csv')
 assert (d['Age at Death'].to_numpy()==z.edad.to_numpy()).all()
 o=[]
 for donor,y in m[m.study=='ACT'].groupby('Donor ID'):
  i=d.index.get_loc(donor)
  assert z.act.iloc[i]==1
  for row in y.itertuples():
   o.append([z.id.iloc[i],row.age_vis-y.age_vis.min(),row.MEM_E])
 a=pd.DataFrame(o,columns=['id','anos','memoria_visita'])
 assert len(a)==551
 a.to_csv(w/'entrada/visitas.csv',index=False)
if __name__=='__main__':getmem()
