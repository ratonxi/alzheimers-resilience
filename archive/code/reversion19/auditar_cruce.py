from auditar_tamano import *
from scipy.special import fdtrc
def recon_f(f,p,d1=3):
 f=np.asarray(f,float);p=np.asarray(p,float)
 ok=np.isfinite(f+p)&(p>0)&(p<1)
 low=np.ones(len(p),dtype=int);high=np.full(len(p),1000,dtype=int)
 # For F close to zero and numerator df > 2, this function need not be monotone. Verify every inverse.
 for q in range(12):
  m=(low+high)//2
  left=fdtrc(d1,m,f)>p
  high=np.where(left,high,m);low=np.where(left,m,low)
 t=abs(fdtrc(d1,high,f)-p)<abs(fdtrc(d1,low,f)-p)
 df=np.where(t,high,low)
 for i in np.flatnonzero(ok&(abs(fdtrc(d1,df,f)-p)>1.e-10*p)):
  z=np.arange(1,660);df[i]=z[abs(fdtrc(d1,z,f[i])-p[i]).argmin()]
 dev=abs(fdtrc(d1,df,f)-p)
 return np.where(ok&(dev<1.e-10*p),df+d1+1,np.nan),dev
def by_table(w):
 names,labs,r,p,n=cols(w,10)
 nx,_=estimate(r,p,1)
 u=pd.DataFrame({'S10':nx,'id_p':names})
 details=[];checks=[]
 s5=tab('larga_rasgos').query('tabla==5').copy()
 s5['rasgo']=s5.rasgo.str.strip('†‡')
 for i,j,d1 in [(1,5,3),(4,8,3),(7,10,3),(11,5,1),(11,9,1)]:
  mat=w.get_sheet_by_index(i).to_python()
  t=pd.DataFrame(mat[6 if i==11 else 5:])
  f=t[j].apply(pd.to_numeric,errors='coerce');P=t[j+1].apply(pd.to_numeric,errors='coerce')
  x,dev=recon_f(f,P,d1)
  name='S'+str(i)+('_'+str(j) if i==11 else '')
  ok=np.isfinite(x)
  if i!=4:
   left=t.set_index(1)
   g=pd.DataFrame({name:x,'id_p':t[1]})
   u=u.merge(g,on='id_p',how='left',validate='one_to_one')
  else:
   v=pd.DataFrame({'rasgo':t[1].astype(str).str.strip('†‡'),'S4':x})
   s5=s5.merge(v,how='left',on='rasgo',validate='one_to_one')
  checks.append(dict(tabla=name,df1=d1,filas=len(t),coincidencias=sum(ok),min=np.nanmin(x),max=np.nanmax(x),
                     frecuente=stats.mode(x[ok]).mode,filas_moda=stats.mode(x[ok]).count,error_max=dev[ok].max()))
 for key in ['S1','S7','S11_5','S11_9']:
  a=u[key];b=u.S10
  print(key,'valid',a.count(),'r',b.corr(a),'(a-b)',(a-b).value_counts().iloc[:8].to_dict(),(a-b).min(),(a-b).max(),flush=True)
 print(s5.groupby(['n','n_compatible','S4']).size().to_string())
 print(report(pd.DataFrame(checks)))
 print('exceptions 1/7',u.S1.lt(u.S10).sum(),u.S1.gt(u.S10+38).sum(),u.S7.gt(u.S10).sum(),u.S7.lt(u.S10-20).sum())
 save(checks,'larga_ANOVA');save(s5[['rasgo','n','n_compatible','S4']],'larga_ANOVA4')
 save(u.groupby(['S1','S7','S10'],dropna=False).size().reset_index(name='n_prot'),'larga_ANOVA10')
if __name__=='__main__':by_table(booknum())
