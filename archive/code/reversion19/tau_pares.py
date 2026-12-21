from tau_global import *
from math import factorial
# All regressions are fitted to the same participants in both areas.
def wedge(x,y):
 b=x@y/(x@x)
 r=(x@y)/(np.linalg.norm(x)*np.linalg.norm(y))
 return np.array([b,r])
def resid(z,c):
 return z-c@np.linalg.lstsq(c,z,rcond=None)[0] if c.shape[1] else z.copy()
def stat_array(A,B,names):
 def Z(f):return [names.index(k) for k in f]
 def partial(v,kn,out,cc):
  T=resid(v[:,[kn,out]],v[:,cc])
  return wedge(*T.T)
 results={}
 for model,key,ab in [('comun','tau354','APP17solo'),('dos','tau354','APPdentro'),
                  ('relativo','Tx','ABx'),('nucleo','tau_cor','ab_rel'),
                  ('resto','tau_neg','ab_rel'),('extremo','Tc','ABx')]:
  k,j=Z([key,ab])
  for out in ['R_PRE','NRN1','A_PRE','R_AMPA','PRE']:
   y=Z(['NRN1' if out=='A_PRE' else out])[0];more=Z(['PRE']) if out=='A_PRE' else []
   for tag,a,b in [('BA37',A,B),('BA6',B,A),('gradiente',A-B,None)]:
    basic=partial(a,k,y,[j]+more)
    alt=partial(a,j,y,[k]+more)
    m=(model,out,tag)
    results[(*m,'tau')]=basic
    results[(*m,'APP')]=alt
    # r comparisons, dimensionless. Slopes for different predictors have different units, not compared.
    results[(*m,'tau_menos_APP')]=np.array([np.nan,basic[1]-alt[1]])
    if b is not None and model in ['comun','relativo','dos']:
     local=np.c_[a,b];p=a.shape[1]
     both=[j,j+p]+more+[l+p for l in more]
     same=partial(local,k,y,[k+p]+both)
     cross=partial(local,k+p,y,[k]+both)
     results[(*m,'propia')]=same
     results[(*m,'ajena')]=cross
     results[(*m,'propia_menos_ajena')]=same-cross
   for mode in ['tau','APP','tau_menos_APP']:
    results[(model,out,'interaccion',mode)]=results[(model,out,'BA37',mode)]-results[(model,out,'BA6',mode)]
   if model in ['comun','relativo','dos']:
    results[(model,out,'promedio','propia_menos_ajena')]=(results[(model,out,'BA37','propia_menos_ajena')]+results[(model,out,'BA6','propia_menos_ajena')])/2.
 # Negative control for location of tau fragments. Compare partial correlations.
 for out in ['R_PRE','NRN1','A_PRE','R_AMPA','PRE']:
  for tag in ['BA37','BA6','gradiente','interaccion']:
   results[('tramos',out,tag,'nucleo_menos_resto')]=np.array([np.nan,results[('nucleo',out,tag,'tau')][1]-results[('resto',out,tag,'tau')][1]])
 return results
KEYS=['R_PRE','NRN1','PRE','R_AMPA','tau354','APPdentro','APP17solo','Tx','ABx','tau_cor','ab_rel','tau_neg','Tc']
def jack(a,b):
 z=a[KEYS].to_numpy(dtype=float);w=b[KEYS].to_numpy(dtype=float)
 assert np.isfinite(z+w).all() and (a.index==b.index).all()
 def test(ix):
  x=covars(a.iloc[ix],['lote','libre'])
  v=resid(np.column_stack([z[ix],w[ix]]),x)
  return stat_array(v[:,:z.shape[1]],v[:,z.shape[1]:],KEYS)
 raw=test(np.arange(len(z)))
 rep=[test(np.flatnonzero((a.lote!=k).values)) for k in a.lote.unique()]
 n=len(rep)
 out=[]
 for key,vals in raw.items():
  m,signal,reg,q=key
  for i,name in enumerate(['pendiente','r']):
   theta=vals[i]
   if not np.isfinite(theta):continue
   v=np.array([r[key][i] for r in rep])
   se=np.sqrt(((v-v.mean())**2).sum()*(n-1)/n)
   e=se*stats.t.ppf(.975,n-1)
   p=2*stats.t.sf(abs(theta/se),n-1)
   main=(m=='comun' and signal=='R_PRE' and (
      (reg=='interaccion' and q in ['tau','APP'] and name=='pendiente') or
      (reg in ['BA37','BA6','gradiente'] and name=='r' and q=='tau_menos_APP') or
      (reg=='gradiente' and name=='pendiente' and q=='tau') or
      (reg=='promedio' and name=='pendiente' and q=='propia_menos_ajena')))
   out.append(dict(modelo=m,objetivo=signal,area=reg,termino=q,estadistico=name,n=len(a),lotes=n,
      valor=theta,se=se,li=theta-e,ls=theta+e,p=p,omite_min=v.min(),omite_max=v.max(),mismo=(theta*v>0).sum(),principal=int(main)))
 u=pd.DataFrame(out)
 t=u.principal.eq(1)
 assert t.sum()==7
 u.loc[t,'holm_7']=holm(u.loc[t,'p'])
 return u
def check_jack(u,a,b,h):
 for area,g in [('BA37',a),('BA6',b),('gradiente',h)]:
  for name,k,l in [('comun','tau354','APP17solo'),('relativo','Tx','ABx'),('dos','tau354','APPdentro')]:
   for w,f,m in [('tau',k,l),('APP',l,k)]:
    r=fit_block(g,['libre',m],['R_PRE'],key=f)[0]
    v=u[u.area.eq(area)&u.modelo.eq(name)&u.objetivo.eq('R_PRE')&u.termino.eq(w)]
    assert np.allclose(v.valor,[r['b'],r['r']])
def main():
 a,b,h=map(mix,pairs(common('Chicago')))
 u=jack(a,b);check_jack(u,a,b,h)
 save(u,'tau_pares');save(u[u.principal==1],'tau_contrastes')
 print(report(u[u.principal==1],'area termino estadistico valor li ls p holm_7 omite_min omite_max',4))
 print(report(u[u.modelo.eq('comun')&u.objetivo.eq('R_PRE')&u.estadistico.eq('r')],'area termino valor li ls p omite_min omite_max',4))
if __name__=='__main__':main()
