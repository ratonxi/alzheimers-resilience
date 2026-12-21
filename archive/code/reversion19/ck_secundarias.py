from ck_cotas import *
def conditional_by_sex(mat):
 assert mat.shape==(2,14)
 # Orden de columnas comprobado en el suplemento. Sumar las dos distribuciones por sexo sin guardar su producto.
 w=pattern(7)
 a=w@mat[:,:7].ravel()
 b=w@mat[:,7:].ravel()
 obs=abs(2*(a[-1]+b[-1])-mat.sum())
 s=np.sort(b)
 l=(mat.sum()-obs)/2
 h=(mat.sum()+obs)/2
 nlo=np.searchsorted(s,l-a+1.e-9,side='right').sum()
 nhi=(len(b)-np.searchsorted(s,h-a-1.e-9,side='left')).sum()
 tot=len(a)**2
 assert obs>0 and nhi==nlo
 return dict(p_condicional=(nhi+nlo)/tot,num_asignaciones=tot,extremos=nhi+nlo)
def aux(src,out):
 w=books(src)[1];h=read0(w,12,'Fig.7')
 g=read0(w,8,'Fig.5');s=read0(w,9,'Supp Fig.6')
 m=[];pt=[]
 for lab,j in [('PSD95_hipocampo',132),('PSD95_corteza',136)]:
  a=h.iloc[2:22,j:j+2].to_numpy(float).T
  assert a.shape==(2,20)
  u=np.sort(a,axis=1).reshape(2,4,5).mean(axis=2)
  p=welch(*a)
  se=np.linalg.norm(u.std(axis=1,ddof=1))/2.
  d=p['b']
  b=stats.t.ppf(.975,3)*se
  pt.append(dict(medida=lab,m0=p['media0'],m1=p['media1'],efecto=d,p_cortes=stats.ttest_ind(*a).pvalue,p_suelo=2./70,ratones=4,cortes=20,li_conservadora=d-b,ls_conservadora=d+b,limite_t=2*stats.t.sf(abs(d)/se,3),p_tramos=exact(*natural(a))['p_exacta']))
 for row,age in [(2,12),(10,18)]:
  a=g.iloc[row:row+5,109:137].to_numpy(float).reshape(5,2,14)
  b=s.iloc[row:row+5,170:198].to_numpy(float).reshape(5,4,7)[:,[0,2,1,3],:].reshape(5,2,14)
  assert (a==b).all()
  for k,v in [('inicio',a[0]),('final',a[4]),('cambio',a[4]-a[0]),('pendiente',np.einsum('t,tjk->jk',np.arange(-2,3)/10.,a))]:
   m.append(dict(edad=age,senal=k,**welch(*v),**conditional_by_sex(v)))
 t=pd.DataFrame(m);t['holm8']=holm(t.p_condicional)
 save(t,out,'motor');save(pd.DataFrame(pt),out,'psd95')
 if __name__=='__main__':print(t[['edad','senal','b','p_condicional','holm8']].round(5));print(pd.DataFrame(pt).round(4).to_string(index=False))
if __name__=='__main__':aux(Path('fuentes'),Path('res'))
