from espacio import Parcial, h5py, readcol,s,pd,np,Path
d=Path('res'); d.mkdir(exist_ok=True)
R=Parcial(s)
with h5py.File(R,'r') as f:
 obs=f['obs']
 fields=['Donor ID','Class','Subclass','Layer annotation','Section']
 X=pd.DataFrame({k:readcol(obs,k) for k in fields})
 print(len(X),X.isna().sum().to_dict(),X.nunique().to_dict())
 print(X['Layer annotation'].value_counts(dropna=False))
 print(f['uns/title'][()])
 for k in ['uns/layer_polygons','uns/selection_polygons']:
  z=f[k];print(k,z)
  for j in list(z.keys())[:1] if hasattr(z,'keys') else []:
   p=z[j]
   print(j,p,list(p.keys())[:5] if hasattr(p,'keys') else p.shape)
 genes=f['var/_index'].asstr()[:].tolist()
 print('genes',len(genes),[g for g in genes if g in ['SST','SLC25A27','MRPS15','IRGQ','RELN','GAD1','GAD2','PVALB','VIP','SLC17A7']])
print('maxDonorXsection',X.groupby('Section',observed=True)['Donor ID'].nunique().max())
assert X.groupby('Subclass',observed=True).Class.nunique().max()==1
Y=X.groupby(fields,observed=True,dropna=False).size().rename('n').reset_index()
assert Y.n.sum()==len(X)
Y.to_csv(d/'cortes_capa.tsv',sep='\t',index=False)
R.audit()
P=pd.read_csv('../datos16/integrado/personas.tsv',sep='\t')
p=P[P['Donor ID'].isin(X['Donor ID'])]
print('Cruzados',len(p),'ACT',p.casi.count(),'elegibles',len(p[p.casi.notna()&(p.adnc>=2)]),'ADNC',p.adnc.value_counts().to_dict())
print('controles fuera',X.loc[~X['Donor ID'].isin(P['Donor ID']),'Donor ID'].nunique())
