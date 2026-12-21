from pathlib import Path
import numpy as np,pandas as pd
B=Path('../datos16/integrado')
s=pd.read_csv(B/'personas.tsv',sep='\t')
p=pd.read_csv(B/'expresion_panel.tsv.gz',sep='\t').iloc[:,:10]
print(p.columns.tolist(),p.shape)
t=s[(s.act==1)&(s.adnc>=2)].copy()
x=t.merge(p[(p['Brain Region']=='MTG')&(p.Subclass=='L2/3 IT')],on='id',suffixes=['','_capt'])
print(x[['edad','mujer','estudios','casi','adnc','braak','cerad','thal','tau_MTG','ab_MTG','pmi','rin','neun','late','lewy','microinfartos','nucleos_capt','suma_X']].agg(['count','min','median','max']).T)
print(pd.crosstab(x.protocolos,x.adnc))
print(x.groupby('protocolos')[['casi','suma_X','nucleos_capt','rin']].median())
print('missing',x.columns[x.isna().any()].tolist())
print(p[(p['Brain Region']=='MTG')&p.id.isin(t.id)].groupby(['Subclass'])['nucleos'].agg(['count','min','median',lambda a:(a>=20).sum()]).to_string())
print(p.loc[(p['Brain Region']=='MTG')&(p.Subclass=='L2/3 IT')].iloc[0].to_dict())
print(pd.read_csv(B/'genes.tsv',sep='\t').nunique().to_dict())
print(pd.read_csv(B/'indice_bibliotecas.tsv.gz',sep='\t',nrows=1).columns.tolist())
