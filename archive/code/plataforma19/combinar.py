from base import *
from itertools import product
D=O
labels=['MTG','DFC','MEC','HIP','AnG','ITG','STG','V1C','FI','LEC','MERFISH','area']
G=read(O/'secciones_comprobadas.tsv')
di=P.reset_index().set_index('Donor ID').id
T['MERFISH']=totals(C)
T['area']=pd.DataFrame({'N':G.groupby('Donor ID').neuronal.sum()}).rename(index=di.to_dict())
mask=[]
for key in labels:
 v=T[key].N.reindex(S)
 mask.append(np.array([v.notna().values,v.ge(1000).values if key not in ['MERFISH','area'] else v.notna().values]))
mask=np.stack(mask)
stats0=np.stack([np.ones(len(S)),P.loc[S,'lewy'],P.loc[S,'late']>=2,P.loc[S,'microinfartos']>0,P.loc[S,'adnc'].eq(3)]).astype(int).T
rows=[]
for num in range(2**len(labels)):
 keep=np.logical_and.reduce(mask[np.array([(num>>i)&1 for i in range(len(labels))],bool)],axis=0)
 row=[num,*list(keep[0]@stats0),*list(keep[1]@stats0)]
 rows.append(row)
columns=['n','lewy','late','micro','adnc3']
z=pd.DataFrame(rows,columns=['codigo',*columns,*[k+'_1000' for k in columns]])
save(z,'combinaciones')
save(pd.DataFrame({'fuente':labels,'codigo':[2**i for i in range(len(labels))]}),'claves')
print(z.iloc[[0,1,2,8,1023,1024,2048,4095]].to_string(index=False))
assert all(z.loc[2**labels.index(r),'n']==len(S.intersection(T[r].index)) for r in labels)
assert (z.n>=z.n_1000).all() and (z.lewy<=z.n).all()
for j in range(len(labels)):
 withj=z.iloc[z.codigo|2**j]
 assert np.all(withj.n.to_numpy()<=z.n.to_numpy())
 assert np.all(withj.n_1000.to_numpy()<=z.n_1000.to_numpy())
# Observaciones pareadas para el gráfico de ordenación, sin identificadores, sin información clínica.
u=T['MERFISH']
rr=[]
for h in ['Sst','Pvalb','Vip']:
 a1=odds(mtg,h)[u.index].rank()
 b1=odds(u,h).rank()
 rr.extend([(h,k,int(a1[k]),int(b1[k])) for k in b1.index])
r=pd.DataFrame(rr,columns=['tipo','id','orden_nucleos','orden_corte']).sort_values(['tipo','orden_nucleos'])
save(r.drop(columns='id'),'ordenacion')
