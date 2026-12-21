from validar import *
def detail():
 a=sample();v=result('personas_validacion')
 rows=[];coef=[];gr=[]
 for group,z in [('pet',a),('prueba',v)]:
  d=z[z.grupo==1].copy()
  c0=[i for i in base if i not in ['mem2','amiloide']]
  for code in ['his','nom','pal','mem']:
   for kind in (['tardio'] if code=='mem' else ['tardio','inmediato','condicional','control_orden']):
    prv=code+'2';dep=code+'3';variable='auc'
    cov=c0+[prv]
    if kind=='inmediato':
     dep='inm_'+dep;cov=c0+['inm_'+prv]
    if kind=='condicional':cov+=['inm_'+prv,'inm_'+dep]
    if kind=='control_orden':variable='limpia'
    x=d[[variable,dep]+cov].dropna()
    C=des(x,cov)
    r,p=partial(x[dep],x[variable],C)
    lo,hi=ci(r,len(x)-np.linalg.matrix_rank(C)-1)
    rho=partial(x[dep].rank(),x[variable].rank(),des(x[cov].rank(),cov))[0]
    rows.append(dict(serie=group,prueba=code,tipo=kind,n=len(x),r=r,p=p,lo=lo,hi=hi,rho=rho))
  for k in ['edad','intervalo','mem2','mem3','amiloide','fd','hip','auc','his2','his3','frecuencia']:
   gr.append(dict(serie=group,variable=k,n=d[k].count(),media=d[k].mean(),mediana=d[k].median(),min=d[k].min(),max=d[k].max()))
 df=pd.DataFrame(rows)
 # Familia descriptiva de tres recuerdos demorados en cada grupo.
 for g in ['pet','prueba']:
  ix=(df.serie==g)&(df.prueba!='mem')&(df.tipo=='tardio')
  df.loc[ix,'holm_tres']=adjust(df.loc[ix,'p'])
 write(df,'detalle_memoria');write(gr,'perfil_grupos')
 print(df[(df.tipo=='tardio')|(df.prueba=='his')].round(4).to_string(index=False))
 # Descomponer el error sin recalibrar el modelo transportado.
 for key,d in result('nuevas_predicciones').groupby('test'):
  error=d.y-d.pred0;update=d.pred1-d.pred0
  cost=np.mean(update**2);benefit=2*np.mean(error*update)
  assert np.allclose(benefit-cost,np.mean(error**2)-np.mean((d.y-d.pred1)**2))
  coef.append(dict(test=key,coste=cost,beneficio=benefit,diferencia=benefit-cost,corr=error.corr(update),mejora_mediana=np.median(abs(error)-abs(error-update))))
 write(coef,'errores')
if __name__=='__main__':detail()
