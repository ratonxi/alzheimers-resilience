from mapa_crudo import *
from scipy.spatial import cKDTree
def nbb(j):return pd.read_parquet(XDIR/f'nbb{j}.parquet').sort_index(axis=1)
def lesions(j):
 df=nbb(j).iloc[2:].copy()
 df.columns=['i','sample','type','status','load','label','perimeter','area','raw','x0','x1','y0','y1'] if j==21 else ['i','label','perimeter','area','raw','x0','x1','y0','y1','sample']
 for k in ['x0','x1','y0','y1','area','perimeter']:df[k]=pd.to_numeric(df[k])
 df['x']=(df.x0+df.x1)/2;df['y']=(df.y0+df.y1)/2
 return df
def aggs():
 a=nbb(23).iloc[1:].copy()
 a.columns=a.iloc[0];a=a.iloc[1:].set_index('gene').astype(float)
 return a
def assess():
 c=pd.read_parquet(XDIR/'celdas.parquet')
 print(c.shape,c.cell_class.value_counts().to_dict(),flush=True)
 g=nbb(12).iloc[2:15,:8].set_index('A')
 print(g.D.to_dict())
 print('dups',c.duplicated(['sample','cell_num']).sum(),'pares',c.duplicated(['sample','cell_X','cell_Y']).sum())
 print('primeras',c.groupby('sample').size().to_dict())
 print('clases',pd.crosstab(c['sample'],c.cell_class).to_string())
 print('límite',c.tail(3).iloc[:,:8].to_string(index=False))
 assert c['individual'].eq(c['sample'].map(g.B)).all()
 direct=aggs();print('agregados',direct.shape,direct.sum().round(2).to_dict())
 genes=c.columns[8:]
 print('panel',len(genes),set(direct.index)-set(genes),set(genes)-set(direct.index))
 signal=c.groupby('sample')[genes].sum().astype(np.int64)
 z=[]
 for name,m in signal.iterrows():
  x=m[direct.index];y=direct[name]
  co=np.corrcoef(x,y)[0,1];rho=x.corr(y,method='spearman')
  z.append([name,len(c[c['sample']==name]),m.sum(),int(g.loc[name,'D']),m.SST,m.GAD1,m.GAD2,m.PVALB,co,rho,(y[x>0]/x[x>0]).quantile(.25),(y[x>0]/x[x>0]).quantile(.75)])
 tab=pd.DataFrame(z,columns=['muestra','n','mol','braak','SST','GAD1','GAD2','PVALB','r_tabla23','rho','factor25','factor75'])
 save(tab,'nl_integridad');print(tab.round(4).to_string(index=False))
 geo=[]
 for name,num in [('placas',21),('ovillos',22)]:
  p=lesions(num)
  print(name,p['sample'].value_counts().to_dict(),p.label.value_counts().to_dict())
  for label,a in p.groupby('sample'):
   b=c[c['sample']==label]
   if len(b)==0:continue
   x=b[['cell_X','cell_Y']].to_numpy();v=a[['x','y']].to_numpy();idx=cKDTree(x)
   d=idx.query(v)[0]
   geo.append([name,label,len(v),*np.round(x.max(axis=0),1),*np.round(v.max(axis=0),1),*np.quantile(d,[.5,.9,.99]),(d<100).mean(),(d<250).mean()])
 z=pd.DataFrame(geo,columns=['lesion','muestra','puntos','x_cel','y_cel','x_les','y_les','med','p90','p99','a100','a250']);save(z,'nl_coordenadas')
 print(z.round(3).to_string(index=False))
if __name__=='__main__':assess()
