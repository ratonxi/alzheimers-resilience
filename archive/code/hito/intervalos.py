from pathlib import Path
import pandas as pd,numpy as np,sys
from preparar import geo_meta,raw,write,d
def msbb():
 b=geo_meta('GSE84422_96.gz')
 fields=['age','Sex','clinical dementia rating','braak neurofibrillary tangle score','average neuritic plaque density','sum of neurofibrillary tangles density in multiple brain regions','sum of cerad rating scores in multiple brain regions']
 v=b.groupby('subject id')[fields].nunique()
 assert v.max().max()==1
 b=b.drop_duplicates('subject id').sort_values('subject id').set_index('subject id')
 donors=geo_meta('GSE84422_96.gz')
 mtg=donors[donors['brain region']=='Middle Temporal Gyrus']['subject id'].tolist()
 m=b[fields].copy();m.columns=['edad','sexo','cdr','braak','placas','ovillos','cerad_suma']
 m['mujer']=(m.pop('sexo')=='female').astype(int)
 m=m.apply(pd.to_numeric)
 m['mtg']=m.index.isin(mtg).astype(int);m['id']=['B%03d'%(j+1) for j in range(len(m))]
 assert m.mtg.sum()==58 and len(m)==107
 write(m,'msbb_clinica')
 f=pd.read_excel(raw/'donors.xlsx').set_index('Donor ID').sort_index()
 y=pd.read_csv(d/'seattle.csv')
 assert (f['Age at Death'].to_numpy()==y.edad.to_numpy()).all()
 a=pd.DataFrame({'id':y.id,'meses':f['Interval from last CASI in months'].to_numpy(),'total_micro':f['Total Microinfarcts (not observed grossly)'].to_numpy()})
 assert np.allclose(np.log1p(a.total_micro),y.microinfartos)
 print(a.iloc[[17,33]].to_string(index=False))
 write(a,'intervalos')
if __name__=='__main__':msbb()
