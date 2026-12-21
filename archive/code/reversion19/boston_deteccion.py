from boston_analizar import *
from scipy.special import gammaln
def rare(n,y,j):
 v=np.zeros(len(n))
 ok=(n>=j)&(y>0);v[ok]=1.
 i=ok&(n-y>=j);p=n[i];k=y[i]
 v[i]=-np.expm1(gammaln(p-k+1)-gammaln(p+1)+gammaln(p-j+1)-gammaln(p-k-j+1))
 v[n<j]=np.nan
 return v
def main():
 t=pd.read_parquet(BOSTON/'probes.parquet')
 t=t[t.Region.eq('ITG')].copy()
 t['DonorID']=t.DonorID.astype('str')
 label=t.celltype.eq('LAMP5');ref=t['seattle_predicted.id'].eq('LAMP5')
 hi=t['seattle_prediction.score.max']>=.9
 t['deteccion']=t.MPC2.gt(0.).astype(float)
 t['E2000']=rare(t.suma_X.to_numpy(dtype=float),t.MPC2.to_numpy(dtype=float),2000)
 t['E4000']=rare(t.suma_X.to_numpy(dtype=float),t.MPC2.to_numpy(dtype=float),4000)
 bins=[0,3000,5000,8000,14000,np.inf]
 t['bin']=pd.cut(t.suma_X,bins,labels=False)
 out=[];desc=[]
 for tag,group in [('original',label),('acuerdo',label&ref),('firme',label&ref&hi),('referencia',ref),('referencia_firme',ref&hi),('inhibidora',label&(t.GAD1+t.GAD2>0))]:
  u=t[group].copy()
  q=u.groupby('DonorID').agg(n=('MPC2','size'),suma_X=('suma_X','sum'),cuentas=('MPC2','sum'),detecta=('deteccion','mean'),rar2000=('E2000','mean'),rar4000=('E4000','mean'),n2=('E2000','count'),n4=('E4000','count'))
  q['MPC2']=np.log2(.5+1.e6*q.cuentas/q.suma_X);q['prof']=np.log(q.suma_X/q.n)
  if tag=='original':
   x=tab('boston_principal').iloc[0]
   d,m=markers()
   assert np.allclose(q.MPC2,d.MPC2.reindex(q.index)) and (q.n==d.n.reindex(q.index)).all()
  d=q[q.n>=50].join(clinical().xs('ITG',level=1))
  cnt=u.groupby(['DonorID','bin']).size().unstack(fill_value=0)
  detect=u.groupby(['DonorID','bin']).deteccion.mean().unstack()
  categories=cnt.sum(axis=0)/cnt.values.sum()
  d['fija']=(detect*categories).sum(1,skipna=False).where(cnt.min(axis=1)>=5)
  desc.append(dict(grupo=tag,nucleos=len(u),personas=len(q),minimo=len(d),fraccion=float(u.deteccion.mean()),media_persona=d.detecta.mean(),mediana_persona=d.detecta.median(),mediana_estandar=d.fija.median(),mediana_2000=d.rar2000.median(),mediana_4000=d.rar4000.median()))
  for var in ['MPC2','detecta','fija','rar2000','rar4000']:
   w=d.copy()
   if var.startswith('rar'):w=w[w[var.replace('rar','n')[:2]]>=50]
   for tag2,cc in [('base',C0),('sin_prof',C0[:-1])]:
    r=estimates(w,'AT180',var,cc)
    if r:out.append(dict(grupo=tag,ajuste=tag2,medida=var,**r))
    if tag=='original' and tag2=='base' and var=='MPC2':assert np.allclose([r[k] for k in ['n','r','p','b']],x[['n','r','p','b']].values.astype(float))
 v=pd.DataFrame(out);v['holm']=holm(v.p)
 save(v,'boston_deteccion');save(desc,'boston_deteccion_poblacion')
 print(report(pd.DataFrame(desc),'grupo nucleos personas fraccion mediana_persona mediana_2000'))
 print(report(v.query('grupo in ["original","firme"] and ajuste=="base"'),'grupo medida n r p r_rangos holm'))
if __name__=='__main__':main()
