from tiempo import visits
from estadistica import *
def loo(z,y):
 h,_=proj(z)
 assert np.min(np.diag(h))>1.e-6
 return y-(h@y)/np.diag(h)
def one(t,outcome,what):
 s=t.dropna(subset=['R','A','fraccion','neu',outcome])
 y=s[outcome].to_numpy();rng=np.random.default_rng(7633)
 index=rng.integers(len(s),size=(4999,len(s)))
 x=s[['fraccion']].to_numpy();ref=loo(x,y)
 rows=[]
 for name,xx in [('media',[]),('NeuN',['neu']),('ARN',['fraccion']),('ATAC',['A']),('ARN_NeuN',['proxy']),('ATAC_NeuN',['proxyA']),('dos_libres',['fraccion','neu']),('tres_libres',['fraccion','neu','A'])]:
  Z=s[xx].to_numpy()
  p=loo(Z,y);r=np.corrcoef(y,p)[0,1] if xx else np.nan
  err=(p-y)**2
  dif=(ref-y)**2-err
  # El intervalo descriptivo de diferencias apareadas de errores no vuelve a entrenar en cada pliegue.
  low,high=np.quantile(dif[index].mean(axis=1),[.025,.975])
  rows.append([what,outcome,name,len(s),r,np.sqrt(err.mean()),np.abs(p-y).mean(),100*(1-np.sqrt(err.mean()/np.mean((ref-y)**2))),(dif>0).sum(),low,high])
 return rows
if __name__=='__main__':
 t=visits()
 a=[]
 for nm,sel in [('todos',t.index),('central',t.index[t.neun.between(t.neun.quantile(.05),t.neun.quantile(.95))])]:
  for outcome in ['espacio','espacio_f']:a.extend(one(t.loc[sel],outcome,nm))
 z=pd.DataFrame(a,columns=['muestra','tejido','modelo','n','r_fuera','rmse','mae','pct_rmse','mejor','li_d_mse','ls_d_mse'])
 save(z,'proxy')
 print(z[(z.tejido=='espacio')&z.modelo.isin(['ARN','ATAC','ARN_NeuN','ATAC_NeuN','dos_libres'])].round(5).to_string(index=False))
 r=read(R/'tiempo.tsv');print(r[(r.grupo=='modalidad')&r.x.isin(['fraccion','proxy','proxyA','neu'])][['x','y','n','r','li','ls','p_perm']].round(4).to_string(index=False))
